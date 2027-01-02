/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements. See the NOTICE file
distributed with this work for additional information
regarding copyright ownership. The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License. You may obtain a copy of the License at
  http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied. See the License for the
specific language governing permissions and limitations
under the License.
*/
#pragma once

// Forward ghost exchange of flat per-atom vectors kept on the device (QEq: one exchange per CG iteration), with the
// message layout of exanb::flat_buffer_ghost_exchange<true>: local images copied by a kernel, remote rows packed and
// unpacked by kernels. MPI never sees managed memory: with GPU-aware MPI, Cray MPICH fails on it between two ranks of a node
// (hsa_agent_get_info error 4100). It gets the device buffers if gpu_aware_mpi is true, else a copy in host memory. build() once per operator call, forward() as often as needed.

#include <exanb/mpi/ghosts_comm_scheme.h>
#include <exaStamp/reactive/reactive_launch.h>
#include <onika/memory/allocator.h>
#include <onika/cuda/cuda.h>
#include <onika/log.h>

#include <mpi.h>
#include <cstdint>
#include <limits>
#include <vector>

namespace exaStamp
{
  namespace reactive
  {
    // dst[ didx[t] * ncol + c ] = src[ sidx[t] * ncol + c ]; a null index array means identity (contiguous buffer)
    struct FlatRowCopyFunctor
    {
      const int* sidx = nullptr; const int* didx = nullptr;
      const double* src = nullptr; double* dst = nullptr; int ncol = 1;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t t ) const
      {
        const size_t s = sidx != nullptr ? size_t( sidx[t] ) : t;
        const size_t d = didx != nullptr ? size_t( didx[t] ) : t;
        for(int c=0;c<ncol;c++) dst[ d * ncol + c ] = src[ s * ncol + c ];
      }
    };

    struct FlatGhostExchanger
    {
      // per partner: slot ranges in the concatenated index arrays (local partner kept apart)
      std::vector<size_t> m_send_base, m_send_count, m_recv_base, m_recv_count;
      onika::memory::CudaMMVector<int> m_send_idx, m_recv_idx;     // remote partners, in message order
      onika::memory::CudaMMVector<int> m_self_src, m_self_dst;     // periodic images within this process
      DeviceArray<double> m_send_buf, m_recv_buf;                  // kernels: data(), MPI: host()
      size_t m_nsend = 0, m_nrecv = 0, m_nself = 0;
      int m_rank = 0, m_nprocs = 1;
      bool m_valid = false;

      inline void build( MPI_Comm comm, const exanb::GhostCommunicationScheme& scheme, const size_t* poff )
      {
        MPI_Comm_rank( comm, &m_rank );
        MPI_Comm_size( comm, &m_nprocs );
        const size_t np = scheme.m_partner.size();
        m_send_base.assign( np, 0 ); m_send_count.assign( np, 0 ); m_recv_base.assign( np, 0 ); m_recv_count.assign( np, 0 );
        m_nsend = m_nrecv = m_nself = 0;
        for(size_t p=0;p<np;p++)
        {
          const auto& ps = scheme.m_partner[p];
          if( int(p) == m_rank ) { m_nself = ps.m_particles_to_send; continue; }
          m_send_base[p] = m_nsend; m_send_count[p] = ps.m_particles_to_send; m_nsend += ps.m_particles_to_send;
          m_recv_base[p] = m_nrecv; m_recv_count[p] = ps.m_particles_to_receive; m_nrecv += ps.m_particles_to_receive;
        }
        if( m_nsend > 0 && m_send_idx.size() < m_nsend ) m_send_idx.resize( m_nsend );
        if( m_nrecv > 0 && m_recv_idx.size() < m_nrecv ) m_recv_idx.resize( m_nrecv );
        if( m_nself > 0 && m_self_src.size() < m_nself ) { m_self_src.resize( m_nself ); m_self_dst.resize( m_nself ); }
        for(size_t p=0;p<np;p++)
        {
          const auto& ps = scheme.m_partner[p];
          const bool self = ( int(p) == m_rank );
          int* sidx = self ? m_self_src.data() : m_send_idx.data() + m_send_base[p];
          int* ridx = self ? m_self_dst.data() : m_recv_idx.data() + m_recv_base[p];
          for(size_t k=0;k<ps.m_sends.size();k++)
          {
            const auto& s = ps.m_sends[k];
            const size_t base = poff[ s.m_cell_i ];
            for(size_t j=0;j<s.m_particle_i.size();j++) sidx[ s.m_send_buffer_offset + j ] = int( base + s.m_particle_i[j] );
          }
          for(size_t k=0;k<ps.m_receives.size();k++)
          {
            const auto info = exanb::ghost_cell_receive_info( ps.m_receives[k] );
            const size_t base = poff[ info.m_cell_i ];
            for(size_t j=0;j<info.m_n_particles;j++) ridx[ ps.m_receive_offset[k] + j ] = int( base + j );
          }
          if( self && ps.m_particles_to_send != ps.m_particles_to_receive )
            exanb::fatal_error() << "FlatGhostExchanger: local periodic images: " << ps.m_particles_to_send << " sent, " << ps.m_particles_to_receive << " received" << std::endl;
        }
        m_valid = true;
      }

      // owner rows of v (ncol doubles per atom) to their ghost images
      template<class LaunchT>
      inline void forward( MPI_Comm comm, double* v, int ncol, const LaunchT& pec, bool gpu_aware_mpi = false, int tag = 4401 )
      {
        if( ! m_valid ) exanb::fatal_error() << "FlatGhostExchanger: forward before build" << std::endl;
        std::vector<MPI_Request> reqs;
        const bool direct = gpu_aware_mpi && pec.gpu();
        if( m_nrecv > 0 )
        {
          m_recv_buf.resize( m_nrecv * ncol , pec.gpu() );
          for(size_t p=0;p<m_recv_count.size();p++) if( m_recv_count[p] > 0 )
          {
            reqs.push_back( MPI_REQUEST_NULL );
            MPI_Irecv( ( direct ? m_recv_buf.data() : m_recv_buf.host() ) + m_recv_base[p] * ncol, count( m_recv_count[p] * ncol ), MPI_DOUBLE, int(p), tag, comm, &reqs.back() );
          }
        }
        if( m_nsend > 0 )
        {
          m_send_buf.resize( m_nsend * ncol , pec.gpu() );
          pec.flat( m_nsend , FlatRowCopyFunctor{ m_send_idx.data(), nullptr, v, m_send_buf.data(), ncol } , "flat_ghost_pack" );
          if( ! direct ) m_send_buf.to_host( m_nsend * ncol );
          for(size_t p=0;p<m_send_count.size();p++) if( m_send_count[p] > 0 )
          {
            reqs.push_back( MPI_REQUEST_NULL );
            MPI_Isend( ( direct ? m_send_buf.data() : m_send_buf.host() ) + m_send_base[p] * ncol, count( m_send_count[p] * ncol ), MPI_DOUBLE, int(p), tag, comm, &reqs.back() );
          }
        }
        if( m_nself > 0 ) pec.flat( m_nself , FlatRowCopyFunctor{ m_self_src.data(), m_self_dst.data(), v, v, ncol } , "flat_ghost_self" );
        if( ! reqs.empty() ) MPI_Waitall( int( reqs.size() ), reqs.data(), MPI_STATUSES_IGNORE );
        if( m_nrecv > 0 )
        {
          if( ! direct ) m_recv_buf.to_device( m_nrecv * ncol );
          pec.flat( m_nrecv , FlatRowCopyFunctor{ nullptr, m_recv_idx.data(), m_recv_buf.data(), v, ncol } , "flat_ghost_unpack" );
        }
      }

      static inline int count( size_t n )
      {
        if( n > size_t( std::numeric_limits<int>::max() ) ) exanb::fatal_error() << "FlatGhostExchanger: message too large" << std::endl;
        return int( n );
      }
    };
  }
}

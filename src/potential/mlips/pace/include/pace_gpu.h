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

// GPU kernels of PACE with the radial functions and the spherical harmonics in registers (single-element models of a
// compiled shape LM >= lmax, NR >= nradmax, NB >= nradbase; tables: pace_gpu_tables.h). Same model and same formulas as
// the shared ACE kernels (exaStamp/mlip_utils/ace/ace_kernels.h), only the summation
// order differs (round-off):
//   basis  (block of 64 central atoms x one angular degree L, a thread per atom): the atom's neighbours in CSR order, sums
//          of R_nL Y_Lm (m = 0 .. L) in registers, written to A [source][atom]; L = 0 also sums the rank-1 sources g_k and
//          the core repulsion. No shared memory, no atomics.
//   readout (pace_gpu_readout.h; PACE_GPU_READOUT=tree: the tree walk of the shared engine)
//   forces (a block of 64 threads per central atom, a thread per neighbour): dE/dA of the atom in shared memory (dense
//          order), the bond evaluated by pace_bond_force; force on the neighbour by atomics, on the central atom and its
//          virial by a block reduction.
// The arithmetic of a bond and the tables it needs are in pace_gpu_bond.h. Register use decides the speed of the force
// kernel: at most 128 vector registers for 4 waves per SIMD, and no scratch memory.

#include <exaStamp/mlip_utils/ace/ace_kernels.h>
#include "pace_gpu_tables.h"

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_error.h>
#include <onika/parallel/block_parallel_for.h>
#include <onika/parallel/parallel_for.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>

// compiled shapes (LM, NR, NB)
// the first that fits the model is used: smallest first
#define PACE_GPU_SHAPES(X) X(4,4,4) X(6,5,16)

namespace exaStamp
{
  namespace pace_gpu
  {
    using mlip_utils::BondsView;
    using mlip_utils::OutputsView;
    using mlip_ace::AceView;
    using mlip_ace::AceBond;
    using mlip_ace::ace_onika::ChunkView;

    static constexpr int kPaceWave = kPaceRow;   // 64 threads per block, all kernels

    struct PaceGpuView
    {
      const int* qmap = nullptr;
      const int* q1map = nullptr;
      const int* wmap = nullptr;
      const double* wnorm = nullptr;
      const double* norm = nullptr;
      const double* rtab = nullptr;
    };

    // 0, opaque to the optimiser: offsets the shared tables at each neighbour so that their loads stay in the loop (hoisted,
    // the hundreds of loop-invariant weights would take the registers)
    ONIKA_HOST_DEVICE_FUNC inline int pace_opaque_zero()
    {
#     if defined(__HIP_DEVICE_COMPILE__)
      int z;
      asm volatile( "v_mov_b32 %0, 0" : "=v"(z) );
      return z;
#     else
      return 0;
#     endif
    }

    template<int LM, int NR, int NB>
    struct PaceBasisFunctor
    {
      AceView t;
      BondsView bv;
      ChunkView ch;
      PaceGpuView fv;
      int c0 = 0;
      int nc = 0;
      static constexpr int NLH = ( LM + 1 ) * ( LM + 2 ) / 2;

      template<int L>
      ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void run( size_t ab ) const
      {
        const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const AceBond& b = t.bonds[0];
        using Row = PaceRow<LM,NR,NB>;
        if( L > b.lb ) return;
        const double rc2 = b.rc * b.rc;
        const size_t a_end = std::min( size_t(nc) , ( ab + 1 ) * kPaceWave );
        for(size_t a=ab*kPaceWave+tid;a<a_end;a+=B)
        {
          const int i = ch.order[c0+a];
          const int64_t b0 = bv.offset[i];
          const int jnum = int( bv.end( i ) - b0 );
          double ar[NR][L+1], ai[NR][L+1], a1[NB];
#         pragma unroll
          for(int n=0;n<NR;n++)
#           pragma unroll
            for(int m=0;m<=L;m++) { ar[n][m] = 0.0; ai[n][m] = 0.0; }
#         pragma unroll
          for(int k=0;k<NB;k++) a1[k] = 0.0;
          double hc = 0.0;
          for(int jj=0;jj<jnum;jj++)
          {
            const int j = bv.j[b0+jj];
            if( bv.type[j] < 0 ) continue;
            const double* d = bv.rij + 3 * ( b0 + jj );
            const double dx = d[0], dy = d[1], dz = d[2];
            const double r2 = dx*dx + dy*dy + dz*dz;
            if( !( r2 < rc2 && r2 > 0.0 ) ) continue;
            const double r = sqrt( r2 ), inv_r = 1.0 / r;
            const double ux = dx * inv_r, uy = dy * inv_r, uz = dz * inv_r;
            double x;
            const double* row = fv.rtab + size_t( pace_interval( r , b.scale , b.nint , x ) ) * Row::SIZE;
            if constexpr ( L == 0 )
            {
#             pragma unroll
              for(int k=0;k<NB;k++) a1[k] += pace_cubic( row + Row::BASE + 4 * k , x );
              if( b.hspl >= 0 ) hc += pace_cubic( row + Row::CORE , x );
            }
            pace_bond_basis<LM,NR,NB,L>( row , x , ux , uy , uz , ar , ai );
          }
          const int nrad = b.nrad;
#         pragma unroll
          for(int n=0;n<NR;n++)
#           pragma unroll
            for(int m=0;m<=L;m++)
            {
              const int q = n < nrad ? fv.qmap[ n * NLH + mlip_utils::lmh(L,m) ] : -1;
              if( q >= 0 ) { const double c = fv.norm[ mlip_utils::lmh(L,m) ]; ch.Are[ch.ia(q,a)] = c * ar[n][m]; ch.Aim[ch.ia(q,a)] = c * ai[n][m]; }
            }
          if constexpr ( L == 0 )
          {
#           pragma unroll
            for(int k=0;k<NB;k++) { const int q = fv.q1map[k]; if( q >= 0 ) { ch.Are[ch.ia(q,a)] = a1[k]; ch.Aim[ch.ia(q,a)] = 0.0; } }
            if( t.has_core ) ch.Hc[a] = hc;
          }
        }
      }

      template<int L>
      ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void dispatch( int g, size_t ab ) const
      {
        if( g == L ) run<L>( ab );
        else if constexpr ( L < LM ) dispatch<L+1>( g, ab );
      }

      ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void operator () ( size_t blk ) const
      {
        const int g = int( blk % ( LM + 1 ) );
        dispatch<0>( g, blk / ( LM + 1 ) );
      }
    };

    // Vir: accumulate the per-atom virial (out.virial_atom must be set)
    template<int LM, int NR, int NB, bool Vir>
    struct PaceForcesFunctor
    {
      AceView t;
      BondsView bv;
      ChunkView ch;
      OutputsView out;
      PaceGpuView fv;
      int c0 = 0;
      static constexpr int NLH = ( LM + 1 ) * ( LM + 2 ) / 2;
      static constexpr int NW = NB + 2 * NR * NLH;

      ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void operator () ( size_t a ) const
      {
        const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int i = ch.order[c0+a];
        const int64_t b0 = bv.offset[i];
        const int jnum = int( bv.end( i ) - b0 );
        const AceBond& b = t.bonds[0];
        // shared: dense dE/dA of the atom times the norms; reused for the final reduction
        static constexpr int NSH = ( NW > 9 * kPaceWave ) ? NW : 9 * kPaceWave;
        ONIKA_CU_BLOCK_SHARED double shm[NSH];
        double* red = shm;
        for(int p=tid;p<NW;p+=B)
        {
          const int q = fv.wmap[p];
          double w = 0.0;
          if( q >= 0 ) w = ( p >= NB && ( ( p - NB ) & 1 ) ) ? ch.Wim[ch.ia(q,a)] : ch.Wre[ch.ia(q,a)];
          shm[p] = w * fv.wnorm[p];
        }
        ONIKA_CU_BLOCK_SYNC();
        const double rc2 = b.rc * b.rc;
        const double hd = t.has_core ? ch.Hd[a] : 0.0;
        double fi[3] = { 0.0, 0.0, 0.0 }, vi[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
        for(int jj=tid;jj<jnum;jj+=B)
        {
          const int j = bv.j[b0+jj];
          if( bv.type[j] < 0 ) continue;
          const double* d = bv.rij + 3 * ( b0 + jj );
          const double dx = d[0], dy = d[1], dz = d[2], r2 = dx*dx + dy*dy + dz*dz;
          if( r2 >= rc2 || r2 == 0.0 ) continue;
          const double r = sqrt( r2 ), inv_r = 1.0 / r, ux = dx * inv_r, uy = dy * inv_r, uz = dz * inv_r;
          double x, fv3[3];
          const double* row = fv.rtab + size_t( pace_interval( r , b.scale , b.nint , x ) ) * PaceRow<LM,NR,NB>::SIZE;
          pace_bond_force<LM,NR,NB>( row , x , b.scale , shm + pace_opaque_zero() , hd , ux , uy , uz , inv_r , fv3 );
          const double fx = fv3[0], fy = fv3[1], fz = fv3[2];    // dE_i / d r_ij
          ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + 0 ] , -fx );
          ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + 1 ] , -fy );
          ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + 2 ] , -fz );
          fi[0] += fx; fi[1] += fy; fi[2] += fz;
          if constexpr ( Vir )
          {
            vi[0] -= dx * fx; vi[1] -= dy * fy; vi[2] -= dz * fz;
            vi[3] -= dx * fy; vi[4] -= dx * fz; vi[5] -= dy * fz;
          }
        }
        // block reduction of the central atom's force and virial
        if( B == 1 )
        {
          for(int k=0;k<3;k++) ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(i) + k ] , fi[k] );
          if constexpr ( Vir ) for(int k=0;k<6;k++) ONIKA_CU_ATOMIC_ADD( out.virial_atom[ 6 * size_t(i) + k ] , vi[k] );
          return;
        }
        ONIKA_CU_BLOCK_SYNC();
        for(int k=0;k<3;k++) red[k*kPaceWave+tid] = fi[k];
        if constexpr ( Vir ) for(int k=0;k<6;k++) red[(3+k)*kPaceWave+tid] = vi[k];
        ONIKA_CU_BLOCK_SYNC();
        const int nk = Vir ? 9 : 3;
        if( tid < nk )
        {
          double s = 0.0;
          for(int x=0;x<B;x++) s += red[tid*kPaceWave+x];
          if( tid < 3 ) ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(i) + tid ] , s );
          else ONIKA_CU_ATOMIC_ADD( out.virial_atom[ 6 * size_t(i) + tid - 3 ] , s );
        }
      }
    };

    // the whole evaluation on the GPU for a model of shape (LM, NR, NB): chunks of central atoms (ordered by element by
    // the device gather), basis, readout of the shared ACE engine, forces
    template<int LM, int NR, int NB, class LaunchT>
    inline void pace_gpu_compute_shape( const mlip_ace::AceTables& T, mlip_ace::AceBuffers& buf, PaceGpuTables& F, PaceGpuWork& work,
                                        const BondsView& bv, OutputsView& out, double mem_gb, const LaunchT& pec, int max_chunk )
    {
      using namespace mlip_ace::ace_onika;
      const int n_central = bv.n_central;
      if( n_central <= 0 ) return;
      const AceView tv = mlip_ace::make_view( T );
      PaceGpuView fv;
      fv.qmap = F.qmap.data(); fv.q1map = F.q1map.data(); fv.wmap = F.wmap.data(); fv.wnorm = F.wnorm.data(); fv.norm = F.norm.data();
      work.upload( F.rtab , F.readout );
      fv.rtab = work.rtab.data();

      const size_t ns = std::max( 1 , T.nsrc_max );
      const size_t nchn = std::max( 1 , T.nch_max );
      static constexpr int NS = NB + NR * ( LM + 1 ) * ( LM + 2 ) / 2;
      static const char* rd = std::getenv( "PACE_GPU_READOUT" );
      const bool team = F.readout.ok && !( rd != nullptr && std::strcmp( rd , "tree" ) == 0 );
      const size_t per_atom = 4 * ns + ( team ? 0 : 4 * nchn ) + 3;
      const double budget = ( mem_gb > 0 ? mem_gb : 1.0 ) * 1e9 / 8.0;
      int chunk = std::max( 1 , std::min( n_central , int( std::min( budget / double(per_atom) , 2.0e9 ) ) ) );
      if( max_chunk > 0 ) chunk = std::min( chunk , max_chunk );
      const size_t cap = size_t(chunk);
      work.A.reserve( 2 * ns * cap , true );
      work.W.reserve( 2 * ns * cap , true );
      if( !team ) { work.C.reserve( 2 * nchn * cap , true ); work.G.reserve( 2 * nchn * cap , true ); }
      buf.flags.assign( 1 , 0 );
      if( T.has_core ) work.H.reserve( 2 * cap , true );

      ChunkView ch;
      if( team ) { ch.vs = 0; ch.vm = 0; ch.V = 1; ch.sg = ns; ch.cg = 0; }     // [atom][source]: an atom per block
      else { ch.vs = 62; ch.vm = ~size_t(0); ch.V = cap; ch.sg = 0; ch.cg = 0; }  // [source][atom]: an atom per thread
      ch.order = bv.central_atoms;
      ch.Are = work.A.data(); ch.Aim = ch.Are + ns * cap;
      ch.Wre = work.W.data(); ch.Wim = ch.Wre + ns * cap;
      if( !team ) { ch.Cre = work.C.data(); ch.Cim = ch.Cre + nchn * cap; ch.Gre = work.G.data(); ch.Gim = ch.Gre + nchn * cap; }
      PaceReadoutView rv;
      if( team )
      {
        const PaceReadoutWork& w = work.readout;
        rv.pair_f = w.pair_f.data(); rv.leaf_f = w.leaf_f.data(); rv.high_f = w.high_f.data();
        rv.pair_c = w.pair_c.data(); rv.leaf_c = w.leaf_c.data(); rv.high_c = w.high_c.data();
        rv.pair_row = w.pair_row.data(); rv.high_rank = w.high_rank.data();
        rv.npair_row = int( F.readout.pair_row.size() / 2 ); rv.nhigh_row = int( F.readout.high_rank.size() );
      }
      ch.scratch = nullptr; ch.nscratch = 0;
      ch.flags = buf.flags.data();
      if( T.has_core ) { ch.Hc = work.H.data(); ch.Hd = ch.Hc + cap; }

      onika::parallel::BlockParallelForOptions bo;
      bo.max_block_size = kPaceWave;
      for(int c0=0;c0<n_central;c0+=chunk)
      {
        const int nc = std::min( chunk , n_central - c0 );
        const size_t nblk = ( size_t(nc) + kPaceWave - 1 ) / kPaceWave * ( LM + 1 );
        onika::parallel::block_parallel_for( nblk , PaceBasisFunctor<LM,NR,NB>{ tv, bv, ch, fv, c0, nc } , pec.op->parallel_execution_context("pace_basis") , bo );
        if( !team ) pec.flat( nc , ReadoutFunctor{ tv, bv, ch, out, c0 } , "ace_readout" );
        else
        {
          auto run = [&]( const auto& f ) { onika::parallel::block_parallel_for( size_t(nc) , f , pec.op->parallel_execution_context("pace_readout") , bo ); };
          const bool r6 = F.readout.max_rank <= 6;
          if( F.readout.np == 1 ) { if( r6 ) run( PaceReadoutFunctor<NS,1,6>{ tv, bv, ch, out, rv, c0 } ); else run( PaceReadoutFunctor<NS,1,kPaceMaxHigh>{ tv, bv, ch, out, rv, c0 } ); }
          else { if( r6 ) run( PaceReadoutFunctor<NS,2,6>{ tv, bv, ch, out, rv, c0 } ); else run( PaceReadoutFunctor<NS,2,kPaceMaxHigh>{ tv, bv, ch, out, rv, c0 } ); }
        }
        if( out.virial_atom != nullptr )
          onika::parallel::block_parallel_for( size_t(nc) , PaceForcesFunctor<LM,NR,NB,true>{ tv, bv, ch, out, fv, c0 } , pec.op->parallel_execution_context("pace_forces") , bo );
        else
          onika::parallel::block_parallel_for( size_t(nc) , PaceForcesFunctor<LM,NR,NB,false>{ tv, bv, ch, out, fv, c0 } , pec.op->parallel_execution_context("pace_forces") , bo );
      }
      ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() );
    }

    // tables for the first compiled shape that fits the model
    inline bool pace_gpu_prepare( const mlip_ace::AceTables& T, PaceGpuTables& F )
    {
      if( F.built ) return F.ok;
#     define PACE_GPU_TRY(lm,nr,nb) if( build_pace_gpu_tables<lm,nr,nb>( T, F ) ) return true;
      PACE_GPU_SHAPES(PACE_GPU_TRY)
#     undef PACE_GPU_TRY
      F.built = true;
      return false;
    }

    template<class LaunchT>
    inline void pace_gpu_compute( const mlip_ace::AceTables& T, mlip_ace::AceBuffers& buf, PaceGpuTables& F, PaceGpuWork& work,
                                  const BondsView& bv, OutputsView& out, double mem_gb, const LaunchT& pec, int max_chunk )
    {
#     define PACE_GPU_RUN(lm,nr,nb) if( F.LM == lm && F.NR == nr && F.NB == nb ) { pace_gpu_compute_shape<lm,nr,nb>( T, buf, F, work, bv, out, mem_gb, pec, max_chunk ); return; }
      PACE_GPU_SHAPES(PACE_GPU_RUN)
#     undef PACE_GPU_RUN
    }
  }
}

namespace onika
{
  namespace parallel
  {
    template<int LM, int NR, int NB> struct BlockParallelForFunctorTraits< exaStamp::pace_gpu::PaceBasisFunctor<LM,NR,NB> > { static inline constexpr bool CudaCompatible = true; };
    template<int LM, int NR, int NB, bool Vir> struct BlockParallelForFunctorTraits< exaStamp::pace_gpu::PaceForcesFunctor<LM,NR,NB,Vir> > { static inline constexpr bool CudaCompatible = true; };
  }
}

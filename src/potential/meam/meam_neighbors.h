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

#include <exaStamp/ell_neighbors.h>
#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_launch.h>

#include <algorithm>
#include <cstdint>
#include <memory>

// Neighbor rows of the MEAM kernels, shared by meam_force, meam_lj_force and meam_alloy_force

namespace exaStamp
{
  // Neighbors within Rcut (screening atoms included) of the atoms that compute their energy. Rows are stored by
  // slices: entry c of atom i at ( (i/slice)*cap + c )*slice + i%slice. slice = 8 on a GPU (consecutive threads read consecutive
  // addresses), 1 on a CPU (a row is contiguous).
  struct MeamNeighborsView
  {
    static constexpr int ELEMENT_SHIFT = 28;            // j and its element in one word
    static constexpr uint32_t INDEX_MASK = ( 1u << ELEMENT_SHIFT ) - 1u;
    uint32_t* j = nullptr;
    double* d = nullptr;                                // [3] r_j - r_i
    double* S = nullptr;                                // screening, written and read by the force kernel
    double* F = nullptr;                                // [3] as d: forces of atom i on its neighbors (optional)
    uint32_t* count = nullptr;
    size_t cap = 0;
    size_t slice = 1;
    ONIKA_HOST_DEVICE_FUNC inline size_t row( size_t i ) const { return ( i / slice ) * cap * slice + i % slice; }
  };

  // row of one atom
  struct MeamNeighborRow
  {
    const uint32_t* __restrict__ j = nullptr;
    const double* __restrict__ d = nullptr;
    size_t stride = 1;
    size_t row = 0;
    ONIKA_HOST_DEVICE_FUNC inline size_t at( int k ) const { return row + size_t(k) * stride; }
    // the 3 coordinates are stored slice by slice too: x of the slice, then y, then z (stride apart)
    ONIKA_HOST_DEVICE_FUNC inline size_t at3( int k ) const { return ( row - row % stride + size_t(k) * stride ) * 3 + row % stride; }
    ONIKA_HOST_DEVICE_FUNC inline void get( int k, double& x, double& y, double& z ) const
    {
      const size_t q = at3( k );
      x = d[q]; y = d[q+stride]; z = d[q+2*stride];
    }
    ONIKA_HOST_DEVICE_FUNC inline int type( int k ) const { return int( j[at(k)] >> MeamNeighborsView::ELEMENT_SHIFT ); }
    ONIKA_HOST_DEVICE_FUNC inline size_t index( int k ) const { return j[at(k)] & MeamNeighborsView::INDEX_MASK; }
  };

  struct MeamNeighborsEmit
  {
    static constexpr bool kColumn = true;
    MeamNeighborsView v;
    unsigned int* flags = nullptr;                      // rows over cap, longest of them
    ONIKA_HOST_DEVICE_FUNC inline bool active() const { return v.count != nullptr; }
    ONIKA_HOST_DEVICE_FUNC inline void col( size_t i, int64_t c, uint32_t jf, int, int tj, const exanb::Vec3d& r, double ) const
    {
      if( size_t(c) >= v.cap ) return;
      const size_t base = ( ( i / v.slice ) * v.cap + size_t(c) ) * v.slice, lane = i % v.slice;
      v.j[ base + lane ] = jf | ( uint32_t(tj) << MeamNeighborsView::ELEMENT_SHIFT );
      double* q = v.d + 3 * base + lane;
      q[0] = r.x; q[v.slice] = r.y; q[2*v.slice] = r.z;
    }
    ONIKA_HOST_DEVICE_FUNC inline void end_row( size_t i, int64_t entries ) const
    {
      v.count[i] = uint32_t( size_t(entries) < v.cap ? size_t(entries) : v.cap );
      if( size_t(entries) > v.cap )
      {
        ONIKA_CU_ATOMIC_ADD( flags[0] , 1u );
        ONIKA_CU_ATOMIC_MAX( flags[1] , static_cast<unsigned int>( entries ) );
      }
    }
  };

  // storage (see reactive::build_column_list), kept from step to step
  struct MeamNeighbors
  {
    using emit_type = MeamNeighborsEmit;
    struct Buffers { EllBuffer<uint32_t> j, count; EllBuffer<double> d, S, F; };
    std::shared_ptr<Buffers> buffers;
    reactive::DeviceArray<unsigned int> flags;
    MeamNeighborsView view;
    size_t cap = 0;

    bool with_forces = false;                           // allocate view.F

    inline MeamNeighborsEmit make_emit( size_t n, bool gpu )
    {
      if( n >= size_t( MeamNeighborsView::INDEX_MASK ) ) exanb::fatal_error() << "MEAM: too many atoms in a sub-domain (" << n << ")" << std::endl;
      if( buffers == nullptr ) buffers = std::make_shared<Buffers>();
      view.cap = cap;
      view.slice = gpu ? 8 : 1;
      const size_t ne = std::max( ( ( n + view.slice - 1 ) / view.slice ) * view.slice * cap , size_t(1) );
      buffers->j.reserve( ne, gpu ); buffers->S.reserve( ne, gpu ); buffers->d.reserve( 3*ne, gpu );
      buffers->count.reserve( std::max( n , size_t(1) ) , gpu );
      view.j = buffers->j.data(); view.S = buffers->S.data(); view.d = buffers->d.data();
      if( with_forces ) { buffers->F.reserve( 3*ne, gpu ); view.F = buffers->F.data(); }
      view.count = buffers->count.data();
      flags.resize( 2, gpu );
      flags.host()[0] = flags.host()[1] = 0; flags.to_device( 2 );
      return MeamNeighborsEmit{ view, flags.data() };
    }
    inline bool complete() { flags.to_host( 2 ); return flags.host()[0] == 0; }
    inline size_t longest() const { return flags.m_host[1]; }
  };

  // candidate neighbors of an atom (within the cutoff of the neighbor lists): from the ELL list, or from the chunk streams when the
  // chunk size is not 1
  struct MeamCandidates
  {
    const uint32_t* nbh = nullptr;                      // ELL list
    const uint32_t* count = nullptr;
    size_t stride = 0;
    exanb::GridChunkNeighborsData streams = nullptr;    // chunk streams
    unsigned int chunk_size = 1;
    exanb::IJK dims = {0,0,0};
    const size_t* poff = nullptr;
    const uint32_t* cell_of = nullptr;

    template<class FuncT>
    ONIKA_HOST_DEVICE_FUNC inline void for_each( size_t i, const FuncT& f ) const
    {
      if( nbh != nullptr )
      {
        const unsigned int nn = count[i];
        for(unsigned int n=0;n<nn;n++) f( size_t( nbh[ size_t(n) * stride + i ] ) );
        return;
      }
      const size_t c = cell_of[i];
      if( streams[c] == nullptr ) return;
      const exanb::IJK loc = exanb::grid_index_to_ijk( dims, c );
      const uint16_t* __restrict__ stream = reactive::particle_stream( streams[c], static_cast<unsigned int>( poff[c+1] - poff[c] ), static_cast<unsigned int>( i - poff[c] ) );
      const unsigned int cell_groups = *(stream++);
      for(unsigned int cg=0;cg<cell_groups;cg++)
      {
        const size_t cb = exanb::grid_ijk_to_index( dims , loc + exanb::decode_cell_index( *(stream++) ) );
        const unsigned int nchunks = *(stream++);
        for(unsigned int chunk=0;chunk<nchunks;chunk++)
        {
          const size_t first = poff[cb] + size_t( *(stream++) ) * chunk_size;
          for(size_t j=first; j<first+chunk_size && j<poff[cb+1]; j++) if( j != i ) f( j );
        }
      }
    }
  };
}

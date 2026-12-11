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

// Bond list of the bond-order (reactive) potentials. Flat atom index = cell particle offset + index in cell, over all
// cells, ghosts included: ghost atoms are centres too, so that their coordinations are computed redundantly instead
// of being exchanged. Ghosts near the outer edge have truncated rows: the ghost layer must cover the interaction range
// plus the bond cutoff.
//
// Layout (CSR, both directions stored):
//   offset[i] .. offset[i+1]  bonds of atom i
//   j[q]                      flat index of the neighbour
//   rij[3q..3q+2]             r_j - r_i in the real frame (domain xform applied)
//   rev[q]                    index of the bond (j -> i) in the row of j, -1 if j's row does not contain i
//                             (j at the outer edge of the ghost layer)
// Per-bond quantities of a potential (bond orders, dE/dBO accumulators...) are arrays of size nbonds indexed by q.
//
// Built on the device: count, scan, fill (thread per cell), rev (thread per atom). The pair filter keep(ti, tj, d2)
// must be symmetric in (i, j) for rev to be complete.

#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/grid_algorithm.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>

#include <onika/log.h>
#include <onika/memory/allocator.h>
#include <onika/cuda/cuda.h>
#include <onika/parallel/parallel_for.h>
#include <exaStamp/reactive/reactive_launch.h>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <vector>

namespace exaStamp
{
  namespace reactive
  {
    // read-only view, device addressable when the storage is
    struct BondListView
    {
      int n_nodes = 0;                  // number of flat atoms (ghosts included)
      const int* type = nullptr;        // [n_nodes] potential type (0 .. ntypes-1), -1: not in the potential
      const int64_t* offset = nullptr;  // [n_nodes+1]
      const int* j = nullptr;           // [nbonds]
      const int* rev = nullptr;         // [nbonds]
      const double* rij = nullptr;      // [nbonds][3]
      int64_t nbonds = 0;
    };

    // storage, kept from step to step (grows only)
    struct BondList
    {
      onika::memory::CudaMMVector<int> sp_type;     // exaStamp species -> potential type
      onika::memory::CudaMMVector<int> type;
      onika::memory::CudaMMVector<int64_t> offset;
      DeviceArray<int64_t> part;                    // block sums of the scan
      onika::memory::CudaMMVector<int> j;
      onika::memory::CudaMMVector<int> rev;
      onika::memory::CudaMMVector<double> rij;
      onika::memory::CudaMMVector<uint32_t> cell_of; // [n_nodes] cell of each flat atom
      int64_t nbonds = 0;

      inline BondListView view() const
      {
        return BondListView{ int( n_nodes_ ), type.data(), offset.data(), j.data(), rev.data(), rij.data(), nbonds };
      }
      size_t n_nodes_ = 0;              // number of flat atoms of the last build
    };

    // keeps the pairs closer than a cutoff
    struct KeepWithinCutoff
    {
      double rc2 = 0.0;
      ONIKA_HOST_DEVICE_FUNC inline bool operator () ( int , int , double d2 ) const { return d2 < rc2; }
    };

    template<class T> static inline void grow(onika::memory::CudaMMVector<T>& v, size_t n) { if( v.size() < n ) v.resize( n ); }

    // neighbor stream of particle p of a cell of np particles: through the particle offset table when the neighbor
    // lists have one (chunk_neighbors config build_particle_offset: true, the exaStamp default), else by walking the
    // streams of the particles before it
    ONIKA_HOST_DEVICE_FUNC inline const uint16_t* particle_stream( const uint16_t* cell_stream, unsigned int np, unsigned int p )
    {
      const auto sinfo = exanb::chunknbh_stream_info( cell_stream , np );
      if( sinfo.offset != nullptr ) return sinfo.stream + sinfo.offset[p] + sinfo.shift;
      const uint16_t* s = sinfo.stream;
      for(unsigned int k=0;k<p;k++)
      {
        const unsigned int cell_groups = *(s++);
        for(unsigned int cg=0;cg<cell_groups;cg++) { ++ s; const unsigned int nchunks = *(s++); s += nchunks; }
      }
      return s;
    }

    // one thread per cell: cell index of each flat atom (thread per atom kernels)
    struct AtomCellMapFunctor
    {
      const size_t* poff = nullptr; uint32_t* cell_of = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t c ) const
      {
        for(size_t i=poff[c];i<poff[c+1];i++) cell_of[i] = uint32_t( c );
      }
    };

    template<class GridT, class LaunchT>
    static inline void build_atom_cell_map( GridT& grid, onika::memory::CudaMMVector<uint32_t>& cell_of, const LaunchT& pec )
    {
      grid.rebuild_particle_offsets();
      if( grid.number_of_cells() >= size_t( std::numeric_limits<uint32_t>::max() ) ) exanb::fatal_error() << "reactive: too many cells for uint32 indices" << std::endl;
      grow( cell_of, std::max( grid.number_of_particles() , size_t(1) ) );
      pec.flat( grid.number_of_cells() , AtomCellMapFunctor{ grid.cell_particle_offset_data(), cell_of.data() } , "reactive_atom_cell" );
    }

    // one thread per atom, every atom (ghost atoms included). Count pass (j == nullptr): type and bond count into
    // offset[i+1]. Fill pass: bonds from offset[i].
    template<class CellsT, class KeepT>
    struct BondGatherAtomFunctor
    {
      CellsT* cells = nullptr;
      exanb::GridChunkNeighborsData nbh = nullptr;
      unsigned int cs = 1;
      exanb::IJK dims;
      const size_t* poff = nullptr;
      const uint32_t* cell_of = nullptr;
      const int* sp_type = nullptr;
      int nspecies = 0;
      exanb::Mat3d xform;
      bool identity = true;
      KeepT keep;
      int* type = nullptr;
      int64_t* offset = nullptr;
      int* j = nullptr;                 // fill pass
      double* rij = nullptr;            // fill pass

      ONIKA_HOST_DEVICE_FUNC inline int pot_type(int s) const { return ( s >= 0 && s < nspecies ) ? sp_type[s] : -1; }

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        using namespace exanb;
        const bool fill = j != nullptr;
        const size_t c = cell_of[i];
        const unsigned int np = cells[c].size();
        const unsigned int p_a = static_cast<unsigned int>( i - poff[c] );
        const int ta = pot_type( cells[c][field::type][p_a] );
        if( !fill ) { type[i] = ta; offset[i+1] = 0; }
        if( nbh[c] == nullptr || ta < 0 ) return;

        const IJK loc_a = grid_index_to_ijk( dims, c );
        const double xa = cells[c][field::rx][p_a], ya = cells[c][field::ry][p_a], za = cells[c][field::rz][p_a];
        const uint16_t* __restrict__ stream = particle_stream( nbh[c], np, p_a );
        int64_t q = fill ? offset[i] : 0;
        const unsigned int cell_groups = *(stream++);
        for(unsigned int cg=0;cg<cell_groups;cg++)
        {
          const uint16_t cell_b_enc = *(stream++);
          const IJK loc_b = loc_a + decode_cell_index( cell_b_enc );
          const size_t cb = grid_ijk_to_index( dims , loc_b );
          const unsigned int nb = cells[cb].size();
          const auto* __restrict__ tyb = cells[cb][field::type];
          const auto* __restrict__ rxb = cells[cb][field::rx];
          const auto* __restrict__ ryb = cells[cb][field::ry];
          const auto* __restrict__ rzb = cells[cb][field::rz];
          const unsigned int nchunks = *(stream++);
          for(unsigned int chunk=0;chunk<nchunks;chunk++)
          {
            const unsigned int chunk_start = static_cast<unsigned int>( *(stream++) ) * cs;
            for(unsigned int k=0;k<cs;k++)
            {
              const unsigned int pb = chunk_start + k;
              if( pb >= nb || ( cb == c && pb == p_a ) ) continue;
              const int tb = pot_type( tyb[pb] );
              if( tb < 0 ) continue;
              Vec3d d = { rxb[pb] - xa, ryb[pb] - ya, rzb[pb] - za };
              if( !identity ) d = xform * d;
              if( ! keep( ta, tb, norm2(d) ) ) continue;
              if( fill ) { j[q] = int( poff[cb] + pb ); rij[3*q] = d.x; rij[3*q+1] = d.y; rij[3*q+2] = d.z; }
              ++ q;
            }
          }
        }
        if( !fill ) offset[i+1] = q;
      }
    };

    // exclusive scan of the counts in offset[1..n], in blocks
    static constexpr size_t kBondScanBlock = 32;
    struct BondScanSumFunctor
    {
      const int64_t* offset = nullptr;
      int64_t* part = nullptr;
      size_t n = 0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t b ) const
      {
        const size_t i1 = ( b + 1 ) * kBondScanBlock < n ? ( b + 1 ) * kBondScanBlock : n;
        int64_t s = 0;
        for(size_t i=b*kBondScanBlock;i<i1;i++) s += offset[i+1];
        part[b] = s;
      }
    };
    struct BondScanOffsetFunctor
    {
      int64_t* offset = nullptr;
      const int64_t* part = nullptr;
      size_t n = 0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t b ) const
      {
        const size_t i1 = ( b + 1 ) * kBondScanBlock < n ? ( b + 1 ) * kBondScanBlock : n;
        int64_t s = part[b];
        if( b == 0 ) offset[0] = 0;
        for(size_t i=b*kBondScanBlock;i<i1;i++) { s += offset[i+1]; offset[i+1] = s; }
      }
    };

    // one thread per atom: index of the reverse bond
    struct BondReverseFunctor
    {
      const int64_t* offset = nullptr;
      const int* j = nullptr;
      int* rev = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        for(int64_t q=offset[i];q<offset[i+1];q++)
        {
          const int jj = j[q];
          int r = -1;
          for(int64_t s=offset[jj];s<offset[jj+1];s++) if( j[s] == int(i) ) { r = int(s); break; }
          rev[q] = r;
        }
      }
    };

    // Builds the bond list. species_type: exaStamp species index -> potential type (-1: not in the potential).
    // LaunchT: launcher with flat(n, functor, tag) (see mlip_utils::OnikaLauncher).
    template<class GridT, class KeepT, class LaunchT>
    static inline void build_bond_list( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                        const std::vector<int>& species_type, const KeepT& keep, BondList& bl, const LaunchT& pec )
    {
      using namespace exanb;
      grid.rebuild_particle_offsets();
      const size_t ncells = grid.number_of_cells();
      const size_t n_nodes = grid.number_of_particles();
      if( n_nodes >= size_t(std::numeric_limits<int>::max()) ) fatal_error() << "reactive bond list: too many atoms for int indices" << std::endl;
      if( chunk_neighbors.number_of_cells() != ncells ) fatal_error() << "reactive bond list: neighbor list / grid mismatch" << std::endl;

      if( bl.sp_type.size() != species_type.size() || ! std::equal( species_type.begin(), species_type.end(), bl.sp_type.begin() ) )
      {
        bl.sp_type.assign( species_type.begin(), species_type.end() );
      }
      bl.n_nodes_ = n_nodes;
      grow( bl.type, std::max( n_nodes , size_t(1) ) );
      grow( bl.offset, n_nodes + 1 );
      const size_t nblk = ( n_nodes + kBondScanBlock - 1 ) / kBondScanBlock;
      bl.part.resize( std::max( nblk , size_t(1) ) , pec.gpu() );

      build_atom_cell_map( grid, bl.cell_of, pec );
      BondGatherAtomFunctor<typename GridT::CellParticles,KeepT> gf;
      gf.cells = grid.cells();
      gf.nbh = chunk_neighbors.data();
      gf.cs = chunk_neighbors.m_chunk_size;
      gf.dims = grid.dimension();
      gf.poff = grid.cell_particle_offset_data();
      gf.cell_of = bl.cell_of.data();
      gf.sp_type = bl.sp_type.data();
      gf.nspecies = int( species_type.size() );
      gf.xform = domain.xform();
      gf.identity = domain.xform_is_identity();
      gf.keep = keep;
      gf.type = bl.type.data();
      gf.offset = bl.offset.data();

      // count
      pec.flat( n_nodes , gf , "reactive_bonds_count" );

      // offsets (block sums on the device, exclusive scan of the few block sums on the host)
      int64_t nbonds = 0;
      if( n_nodes > 0 )
      {
        pec.flat( nblk , BondScanSumFunctor{ bl.offset.data(), bl.part.data(), n_nodes } , "reactive_bonds_scan" );
        bl.part.to_host( nblk );
        int64_t* part = bl.part.host();
        for(size_t b=0;b<nblk;b++) { const int64_t s = part[b]; part[b] = nbonds; nbonds += s; }
        bl.part.to_device( nblk );
        pec.flat( nblk , BondScanOffsetFunctor{ bl.offset.data(), bl.part.data(), n_nodes } , "reactive_bonds_scan" );
      }
      else bl.offset[0] = 0;
      if( nbonds >= int64_t(std::numeric_limits<int>::max()) ) fatal_error() << "reactive bond list: too many bonds for int indices" << std::endl;
      bl.nbonds = nbonds;
      grow( bl.j, std::max( nbonds , int64_t(1) ) );
      grow( bl.rev, std::max( nbonds , int64_t(1) ) );
      grow( bl.rij, 3 * std::max( nbonds , int64_t(1) ) );

      // fill, then reverse indices
      gf.j = bl.j.data();
      gf.rij = bl.rij.data();
      pec.flat( n_nodes , gf , "reactive_bonds_fill" );
      pec.flat( n_nodes , BondReverseFunctor{ bl.offset.data(), bl.j.data(), bl.rev.data() } , "reactive_bonds_rev" );
    }

    // host check of a built list (tests, debug): symmetric pairs must have reverse bonds with opposite rij.
    // Returns the number of bonds without a reverse (expected only for ghosts at the edge of the ghost layer).
    static inline int64_t check_bond_list( const BondList& bl, bool& consistent )
    {
      consistent = true;
      int64_t missing = 0;
      const size_t n = bl.n_nodes_;
      for(size_t i=0;i<n;i++)
      {
        for(int64_t q=bl.offset[i];q<bl.offset[i+1];q++)
        {
          const int r = bl.rev[q];
          if( r < 0 ) { ++ missing; continue; }
          const int jj = bl.j[q];
          if( r < bl.offset[jj] || r >= bl.offset[jj+1] || bl.j[r] != int(i) || bl.rev[r] != int(q) ) consistent = false;
          for(int k=0;k<3;k++) if( std::abs( bl.rij[3*q+k] + bl.rij[3*r+k] ) > 1e-9 ) consistent = false;
        }
      }
      return missing;
    }
  }
}

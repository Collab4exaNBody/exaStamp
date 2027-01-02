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
#include <exaStamp/ell_neighbors.h>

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
      onika::memory::CudaMMVector<double> pos4;     // [4 n_nodes] x, y, z, potential type (ELL builds only)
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

    // build options. Defaults: rows of every flat atom (ghosts included) and reverse indices (bond-order potentials).
    //   reverse: false skips the rev pass (O(bonds x row length)); rev is then not filled
    //   owned_rows_only: true gives empty rows to the ghost atoms (centres in the ghost cells); rev then misses the
    //                    bonds to ghosts, so it is only for users that read the owned rows (QEq matrix)
    //   ell: if not null, candidate pairs from this ELL list (exaStamp/ell_neighbors.h, decoded from the chunk lists
    //        only when they change, shared by the operators through slot ell_neighbors) instead of decoding the chunk
    //        streams at every call: coalesced reads of flat neighbour indices. Same pairs in the same order, so the
    //        same list. Needs chunk size 1; ell_build_id / ell_streams_on_gpu: slots chunk_neighbors_build_id and
    //        chunk_neighbors_on_gpu (build id null: the ELL list is decoded again at every call)
    // Candidates of the ELL list within a shorter radius (radius + skin, the skin of the neighbor list), in the same
    // order, column-major as the ELL list: nbh[c*n+i], count[i]. Rebuilt with the ELL list (same build id), from the
    // positions of that call; valid as the ELL list is (pairs within radius until the next rebuild, the atoms moving
    // less than skin/2). Builders whose filters stop at radius then read fewer candidates, for the same lists.
    struct EllSubList
    {
      onika::memory::CudaMMVector<uint32_t> nbh, count;
      size_t n = 0, cap = 0;
      uint64_t build_id = std::numeric_limits<uint64_t>::max();
      double radius2 = -1.0;
      DeviceArray<unsigned int> flags;   // rows over cap, longest row
    };

    struct BondListOptions
    {
      bool reverse = true;
      bool owned_rows_only = false;
      EllNeighbors* ell = nullptr;
      const uint64_t* ell_build_id = nullptr;
      bool ell_streams_on_gpu = false;
      EllSubList* sub = nullptr;          // build_bond_lists2: candidates from this sub-list (needs ell_build_id)
      double sub_radius = 0.0;            // its radius, skin included; the filters must reject every pair beyond
      onika::memory::CudaMMVector<uint64_t>* mask = nullptr;   // build_bond_lists2 with sub: the count pass keeps one bit per
                                          // candidate and list here, the fill pass only reads the kept candidates
    };

    template<class T> static inline void grow(onika::memory::CudaMMVector<T>& v, size_t n) { reactive::grow_device( v, n ); }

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
      ssize_t owned_gl = -1;            // >= 0: no bonds for centres in the ghost cells (ghost layers = owned_gl)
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
        if( owned_gl >= 0 && ( loc_a.i < owned_gl || loc_a.j < owned_gl || loc_a.k < owned_gl
                            || loc_a.i >= dims.i - owned_gl || loc_a.j >= dims.j - owned_gl || loc_a.k >= dims.k - owned_gl ) ) return;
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

    // flat positions and potential types (ELL builds): pos4[4i..4i+3] = x, y, z, type; type[i] too
    template<class CellsT>
    struct BondPackAtomFunctor
    {
      CellsT* cells = nullptr;
      const size_t* poff = nullptr;
      const uint32_t* cell_of = nullptr;
      const int* sp_type = nullptr;
      int nspecies = 0;
      double* pos4 = nullptr;
      int* type = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        const size_t c = cell_of[i];
        const unsigned int p = static_cast<unsigned int>( i - poff[c] );
        const int s = cells[c][field::type][p];
        const int t = ( s >= 0 && s < nspecies ) ? sp_type[s] : -1;
        pos4[4*i] = cells[c][field::rx][p]; pos4[4*i+1] = cells[c][field::ry][p]; pos4[4*i+2] = cells[c][field::rz][p];
        pos4[4*i+3] = double( t );
        type[i] = t;
      }
    };

    // what the fill pass of the ELL builders writes for bond q (j = flat index of the neighbour, d = r_j - r_i, d2 = |d|^2).
    // Default: j and rij. A potential can store something else in place of rij (EmitFactory with kRij = false and
    // emit_type: see qeq_reaxff, which writes its matrix values).
    struct EmitJRij
    {
      static constexpr bool kColumn = false;   // CSR: entry q = offset[i] + c (column emitters: see build_column_list)
      int* j = nullptr;
      double* rij = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline bool active() const { return j != nullptr; }
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( int64_t q, uint32_t jf, int, int, const exanb::Vec3d& d, double ) const
      {
        j[q] = int( jf ); rij[3*q] = d.x; rij[3*q+1] = d.y; rij[3*q+2] = d.z;
      }
    };
    struct EmitJRijFactory
    {
      using emit_type = EmitJRij;
      static constexpr bool kRij = true;
      // called after the scan (bl.nbonds known, bl.j and bl.rij grown)
      template<class BL> inline EmitJRij operator () ( BL& bl ) const { return EmitJRij{ bl.j.data(), bl.rij.data() }; }
    };

    // same as BondGatherAtomFunctor from an ELL list: neighbour n of atom i is enbh[n*stride+i] (flat index), in the
    // order of the chunk stream. Count pass (j == nullptr): bond count into offset[i+1]. Fill pass: bonds from offset[i]
    template<class KeepT, class EmitT = EmitJRij>
    struct BondGatherEllFunctor
    {
      const double* pos4 = nullptr;
      const uint32_t* enbh = nullptr;
      const uint32_t* ecount = nullptr;
      size_t stride = 0;
      const uint32_t* cell_of = nullptr;
      exanb::IJK dims;
      exanb::Mat3d xform;
      bool identity = true;
      KeepT keep;
      ssize_t owned_gl = -1;
      int64_t* offset = nullptr;
      EmitT emit;                       // fill pass if emit.active()
      // fill pass with a column emitter (EmitT::kColumn): emit.col(i, c, ...) for the c-th entry of row i, then
      // emit.end_row(i, entries), also for the rows without entries; offset is not used
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        using namespace exanb;
        const bool fill = emit.active();
        constexpr bool col = EmitT::kColumn;
        if( !fill ) offset[i+1] = 0;
        const int ta = int( pos4[4*i+3] );
        bool row = ta >= 0;
        if( row && owned_gl >= 0 )
        {
          const IJK loc_a = grid_index_to_ijk( dims, cell_of[i] );
          row = ! ( loc_a.i < owned_gl || loc_a.j < owned_gl || loc_a.k < owned_gl
                 || loc_a.i >= dims.i - owned_gl || loc_a.j >= dims.j - owned_gl || loc_a.k >= dims.k - owned_gl );
        }
        if( ! row )
        {
          if constexpr ( col ) { if( fill ) emit.end_row( i, 0 ); }
          return;
        }
        const double xa = pos4[4*i], ya = pos4[4*i+1], za = pos4[4*i+2];
        const unsigned int nn = ecount[i];
        int64_t q = ( fill && ! col ) ? offset[i] : 0;
        for(unsigned int n=0;n<nn;n++)
        {
          const uint32_t jf = enbh[ size_t(n) * stride + i ];
          if( jf == uint32_t(i) ) continue;
          const double* pb = pos4 + 4*size_t(jf);
          const int tb = int( pb[3] );
          if( tb < 0 ) continue;
          Vec3d d = { pb[0] - xa, pb[1] - ya, pb[2] - za };
          if( !identity ) d = xform * d;
          const double d2 = norm2(d);
          if( ! keep( ta, tb, d2 ) ) continue;
          if( fill )
          {
            if constexpr ( col ) emit.col( i, q, jf, ta, tb, d, d2 );
            else                 emit( q, jf, ta, tb, d, d2 );
          }
          ++ q;
        }
        if( !fill ) offset[i+1] = q;
        if constexpr ( col ) { if( fill ) emit.end_row( i, q ); }
      }
    };

    // two lists from one pass over the ELL candidates (same as two BondGatherEllFunctor, one candidate loop)
    template<class KeepA, class KeepB>
    struct BondGatherEll2Functor
    {
      BondGatherEllFunctor<KeepA> a;    // candidates, geometry, keep and outputs of list A
      KeepB keep_b;
      int64_t* offset_b = nullptr;
      int* j_b = nullptr;
      double* rij_b = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        using namespace exanb;
        const bool fill = a.emit.active();
        if( !fill ) { a.offset[i+1] = 0; offset_b[i+1] = 0; }
        const int ta = int( a.pos4[4*i+3] );
        if( ta < 0 ) return;
        if( a.owned_gl >= 0 )
        {
          const IJK loc_a = grid_index_to_ijk( a.dims, a.cell_of[i] );
          if( loc_a.i < a.owned_gl || loc_a.j < a.owned_gl || loc_a.k < a.owned_gl
           || loc_a.i >= a.dims.i - a.owned_gl || loc_a.j >= a.dims.j - a.owned_gl || loc_a.k >= a.dims.k - a.owned_gl ) return;
        }
        const double xa = a.pos4[4*i], ya = a.pos4[4*i+1], za = a.pos4[4*i+2];
        const unsigned int nn = a.ecount[i];
        int64_t qa = fill ? a.offset[i] : 0, qb = fill ? offset_b[i] : 0;
        for(unsigned int n=0;n<nn;n++)
        {
          const uint32_t jf = a.enbh[ size_t(n) * a.stride + i ];
          if( jf == uint32_t(i) ) continue;
          const double* pb = a.pos4 + 4*size_t(jf);
          const int tb = int( pb[3] );
          if( tb < 0 ) continue;
          Vec3d d = { pb[0] - xa, pb[1] - ya, pb[2] - za };
          if( !a.identity ) d = a.xform * d;
          const double d2 = norm2(d);
          if( a.keep( ta, tb, d2 ) )
          {
            if( fill ) a.emit( qa, jf, ta, tb, d, d2 );
            ++ qa;
          }
          if( keep_b( ta, tb, d2 ) )
          {
            if( fill ) { j_b[qb] = int( jf ); rij_b[3*qb] = d.x; rij_b[3*qb+1] = d.y; rij_b[3*qb+2] = d.z; }
            ++ qb;
          }
        }
        if( !fill ) { a.offset[i+1] = qa; offset_b[i+1] = qb; }
      }
    };

    // BondGatherEll2Functor with one bit per candidate and list: mask[(2*(n/64)+L)*stride+i], bit n%64, for candidate n of
    // atom i and list L. Count pass: filters, counts and masks. Fill pass: the kept candidates only (same lists)
    template<class KeepA, class KeepB>
    struct BondGatherMaskFunctor
    {
      BondGatherEll2Functor<KeepA,KeepB> g;
      uint64_t* mask = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline exanb::Vec3d rij( size_t i, uint32_t jf ) const
      {
        const double* pa = g.a.pos4 + 4*i;
        const double* pb = g.a.pos4 + 4*size_t(jf);
        const exanb::Vec3d d = { pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2] };
        if( g.a.identity ) return d;
        return g.a.xform * d;
      }
      ONIKA_HOST_DEVICE_FUNC static inline unsigned int lowest_bit( uint64_t m )
      {
        // position of the lowest bit of m != 0
        unsigned int b = 0;
        if( ( m & 0xFFFFFFFFull ) == 0 ) { b += 32; m >>= 32; }
        if( ( m & 0xFFFFull ) == 0 ) { b += 16; m >>= 16; }
        if( ( m & 0xFFull ) == 0 ) { b += 8; m >>= 8; }
        if( ( m & 0xFull ) == 0 ) { b += 4; m >>= 4; }
        if( ( m & 0x3ull ) == 0 ) { b += 2; m >>= 2; }
        if( ( m & 0x1ull ) == 0 ) { b += 1; }
        return b;
      }

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        const size_t stride = g.a.stride;
        const unsigned int nn = g.a.ecount[i], nw = ( nn + 63 ) / 64;
        if( ! g.a.emit.active() )
        {
          const int ta = int( g.a.pos4[4*i+3] );
          int64_t na = 0, nb = 0;
          for(unsigned int wd=0;wd<nw;wd++)
          {
            uint64_t ma = 0, mb = 0;
            const unsigned int n1 = 64*(wd+1) < nn ? 64*(wd+1) : nn;
            if( ta >= 0 ) for(unsigned int n=64*wd;n<n1;n++)
            {
              const uint32_t jf = g.a.enbh[ size_t(n) * stride + i ];
              const int tb = int( g.a.pos4[4*size_t(jf)+3] );
              if( jf == uint32_t(i) || tb < 0 ) continue;
              const double d2 = norm2( rij( i, jf ) );
              if( g.a.keep( ta, tb, d2 ) ) { ma |= 1ull << ( n & 63u ); ++ na; }
              if( g.keep_b( ta, tb, d2 ) ) { mb |= 1ull << ( n & 63u ); ++ nb; }
            }
            mask[ size_t(2*wd) * stride + i ] = ma;
            mask[ size_t(2*wd+1) * stride + i ] = mb;
          }
          g.a.offset[i+1] = na; g.offset_b[i+1] = nb;
          return;
        }
        for(int L=0;L<2;L++)
        {
          int64_t q = L == 0 ? g.a.offset[i] : g.offset_b[i];
          const int64_t q1 = L == 0 ? g.a.offset[i+1] : g.offset_b[i+1];
          for(unsigned int wd=0; wd<nw && q<q1; wd++)
          {
            for( uint64_t m = mask[ size_t(2*wd+L) * stride + i ] ; m != 0 ; m &= m - 1 )
            {
              const uint32_t jf = g.a.enbh[ size_t( 64*wd + lowest_bit( m ) ) * stride + i ];
              const exanb::Vec3d d = rij( i, jf );
              if( L == 0 ) g.a.emit( q, jf, 0, 0, d, 0.0 );       // EmitJRij: j and rij only
              else { g.j_b[q] = int( jf ); g.rij_b[3*q] = d.x; g.rij_b[3*q+1] = d.y; g.rij_b[3*q+2] = d.z; }
              ++ q;
            }
          }
        }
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

    // offsets from the counts in offset[1..n] (block sums on the device, exclusive scan of the few block sums on the
    // host), then storage for the bonds
    template<class LaunchT>
    static inline void bond_list_scan_and_grow( BondList& bl, size_t n_nodes, bool reverse, const LaunchT& pec, bool with_rij = true )
    {
      using namespace exanb;
      const size_t nblk = ( n_nodes + kBondScanBlock - 1 ) / kBondScanBlock;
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
      if( reverse ) grow( bl.rev, std::max( nbonds , int64_t(1) ) );
      if( with_rij ) grow( bl.rij, 3 * std::max( nbonds , int64_t(1) ) );
    }

    struct EllSubListFunctor
    {
      const double* pos4 = nullptr;
      const uint32_t* enbh = nullptr;
      const uint32_t* ecount = nullptr;
      size_t stride = 0;
      exanb::Mat3d xform;
      bool identity = true;
      double radius2 = 0.0;
      uint32_t* nbh = nullptr;
      uint32_t* count = nullptr;
      unsigned int cap = 0;
      unsigned int* flags = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        using namespace exanb;
        unsigned int c = 0;
        if( int( pos4[4*i+3] ) >= 0 )
        {
          const double xa = pos4[4*i], ya = pos4[4*i+1], za = pos4[4*i+2];
          const unsigned int nn = ecount[i];
          for(unsigned int n=0;n<nn;n++)
          {
            const uint32_t jf = enbh[ size_t(n) * stride + i ];
            if( jf == uint32_t(i) ) continue;
            const double* pb = pos4 + 4*size_t(jf);
            if( int( pb[3] ) < 0 ) continue;
            Vec3d d = { pb[0] - xa, pb[1] - ya, pb[2] - za };
            if( !identity ) d = xform * d;
            if( norm2(d) > radius2 ) continue;
            if( c < cap ) nbh[ size_t(c) * stride + i ] = jf;
            ++ c;
          }
        }
        count[i] = c < cap ? c : cap;
        if( c > cap ) { ONIKA_CU_ATOMIC_ADD( flags[0] , 1u ); ONIKA_CU_ATOMIC_MAX( flags[1] , c ); }
      }
    };

    // refreshes the sub-list if the ELL list was rebuilt (or the radius / atom count changed); pos4 packed
    template<class LaunchT>
    static inline void ell_sublist_update( EllSubList& sub, double radius, const EllNeighbors& ell, uint64_t build_id, const double* pos4,
                                           const exanb::Domain& domain, size_t n_nodes, const LaunchT& pec )
    {
      const double r2 = radius * radius;
      if( sub.build_id == build_id && sub.radius2 == r2 && sub.n == n_nodes ) return;
      EllSubListFunctor f;
      f.pos4 = pos4; f.enbh = ell.nbh(); f.ecount = ell.count(); f.stride = ell.stride();
      f.xform = domain.xform(); f.identity = domain.xform_is_identity(); f.radius2 = r2;
      sub.flags.resize( 2, pec.gpu() );
      reactive::grow_device( sub.count, std::max( n_nodes , size_t(1) ) );
      for(int pass=0; pass<2; pass++)
      {
        reactive::grow_device( sub.nbh, std::max( sub.cap * n_nodes , size_t(1) ) );
        f.nbh = sub.nbh.data(); f.count = sub.count.data(); f.cap = (unsigned int) sub.cap; f.flags = sub.flags.data();
        sub.flags.host()[0] = sub.flags.host()[1] = 0; sub.flags.to_device( 2 );
        pec.flat( n_nodes , f , "reactive_ell_sublist" );
        sub.flags.to_host( 2 );
        if( sub.flags.host()[0] == 0 ) { sub.build_id = build_id; sub.radius2 = r2; sub.n = n_nodes; return; }
        const size_t longest = sub.flags.host()[1];
        sub.cap = longest + longest / 8 + 8;
      }
      exanb::fatal_error() << "reactive ELL sub-list: rows over capacity after growing it to " << sub.cap << std::endl;
    }

    // ELL builders: candidates refreshed, positions and types packed (bl.pos4, bl.type), gather functor set up.
    // bl.sp_type, bl.cell_of and bl.offset [n+1] must be ready.
    template<class GridT, class KeepT, class EmitT, class LaunchT>
    static inline void ell_gather_setup( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                         const std::vector<int>& species_type, const KeepT& keep, BondList& bl, const LaunchT& pec,
                                         const BondListOptions& opt, BondGatherEllFunctor<KeepT,EmitT>& ef )
    {
        using namespace exanb;
        const size_t n_nodes = grid.number_of_particles();
        if( chunk_neighbors.m_chunk_size != 1 ) fatal_error() << "reactive bond list: ELL candidates need chunk size 1, got " << chunk_neighbors.m_chunk_size << std::endl;
        // ghost centres need their rows: ELL over every cell (gl = 0); the ELL rebuild refreshes the particle
        // offsets, which only change with the lists
        opt.ell->update( grid, chunk_neighbors, opt.ell_build_id, opt.ell_streams_on_gpu, 0, pec.gpu(),
                         [&pec](){ return pec.op->parallel_execution_context("reactive_ell"); }, "reactive_bond_list" );
        grow( bl.pos4, 4 * std::max( n_nodes , size_t(1) ) );
        pec.flat( n_nodes , BondPackAtomFunctor<typename GridT::CellParticles>{ grid.kernel_cells( pec.gpu(), false ), grid.cell_particle_offset_data(), bl.cell_of.data(),
                                                                                 bl.sp_type.data(), int( species_type.size() ), bl.pos4.data(), bl.type.data() } , "reactive_bonds_pack" );
        ef.pos4 = bl.pos4.data(); ef.enbh = opt.ell->nbh(); ef.ecount = opt.ell->count(); ef.stride = opt.ell->stride();
        ef.cell_of = bl.cell_of.data(); ef.dims = grid.dimension();
        ef.xform = domain.xform(); ef.identity = domain.xform_is_identity(); ef.keep = keep;
        ef.owned_gl = opt.owned_rows_only ? ssize_t( grid.ghost_layers() ) : ssize_t(-1);
        ef.offset = bl.offset.data();
        if( opt.ell->stride() != n_nodes ) fatal_error() << "reactive bond list: ELL list of " << opt.ell->stride() << " atoms for " << n_nodes << std::endl;
    }

    // Builds the bond list. species_type: exaStamp species index -> potential type (-1: not in the potential).
    // LaunchT: launcher with flat(n, functor, tag) (see mlip_utils::OnikaLauncher).
    // make_emit (ELL builds only): what the fill pass writes (EmitJRijFactory: j and rij); with kRij = false, rij is
    // neither grown nor written. Stream builds always write j and rij.
    template<class GridT, class KeepT, class LaunchT, class EmitFactoryT = EmitJRijFactory>
    static inline void build_bond_list( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                        const std::vector<int>& species_type, const KeepT& keep, BondList& bl, const LaunchT& pec,
                                        const BondListOptions& opt = BondListOptions{}, const EmitFactoryT& make_emit = EmitFactoryT{} )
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
      const bool use_ell = opt.ell != nullptr;
      BondGatherEllFunctor<KeepT, typename EmitFactoryT::emit_type> ef;
      if( use_ell ) ell_gather_setup( grid, chunk_neighbors, domain, species_type, keep, bl, pec, opt, ef );
      if( use_ell && opt.sub != nullptr && opt.sub_radius > 0.0 && opt.ell_build_id != nullptr )
      {
        ell_sublist_update( *opt.sub, opt.sub_radius, *opt.ell, *opt.ell_build_id, bl.pos4.data(), domain, n_nodes, pec );
        ef.enbh = opt.sub->nbh.data(); ef.ecount = opt.sub->count.data();
      }
      BondGatherAtomFunctor<typename GridT::CellParticles,KeepT> gf;
      gf.cells = grid.kernel_cells( pec.gpu(), false );
      if( ! use_ell ) gf.nbh = chunk_neighbors.data();
      gf.cs = chunk_neighbors.m_chunk_size;
      gf.dims = grid.dimension();
      gf.poff = grid.cell_particle_offset_data();
      gf.cell_of = bl.cell_of.data();
      gf.sp_type = bl.sp_type.data();
      gf.nspecies = int( species_type.size() );
      gf.xform = domain.xform();
      gf.identity = domain.xform_is_identity();
      gf.keep = keep;
      gf.owned_gl = opt.owned_rows_only ? ssize_t( grid.ghost_layers() ) : ssize_t(-1);
      gf.type = bl.type.data();
      gf.offset = bl.offset.data();

      // count
      if( use_ell ) pec.flat( n_nodes , ef , "reactive_bonds_count" );
      else          pec.flat( n_nodes , gf , "reactive_bonds_count" );

      bond_list_scan_and_grow( bl, n_nodes, opt.reverse, pec, ! use_ell || EmitFactoryT::kRij );

      // fill, then reverse indices
      if( use_ell ) { ef.emit = make_emit( bl ); pec.flat( n_nodes , ef , "reactive_bonds_fill" ); }
      else          { gf.j = bl.j.data(); gf.rij = bl.rij.data(); pec.flat( n_nodes , gf , "reactive_bonds_fill" ); }
      if( opt.reverse ) pec.flat( n_nodes , BondReverseFunctor{ bl.offset.data(), bl.j.data(), bl.rev.data() } , "reactive_bonds_rev" );
    }

    // Column (ELLPACK-like) list from the ELL candidates: the emitter stores entry c of row i (column-major: consecutive
    // rows at consecutive addresses, coalesced writes and reads by a thread per row), in one pass without a count pass. Same entries in
    // the same order as build_bond_list. ColumnT: cap (entries per row), emit_type (a column emitter),
    // make_emit(n, gpu) (sizes the arrays to cap * n, resets the overflow flags), complete() (no row over cap) and
    // longest(). A row longer than cap is counted, not written: cap then grows to the longest row + 1/8 and the pass
    // is redone (also the first call, cap = 0). bl: work arrays only (pos4, type, cell_of, offset).
    template<class GridT, class KeepT, class LaunchT, class ColumnT>
    static inline void build_column_list( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                          const std::vector<int>& species_type, const KeepT& keep, BondList& bl, const LaunchT& pec,
                                          const BondListOptions& opt, ColumnT& col )
    {
      using namespace exanb;
      if( opt.ell == nullptr ) fatal_error() << "reactive column list: needs the ELL candidates" << std::endl;
      grid.rebuild_particle_offsets();
      const size_t n_nodes = grid.number_of_particles();
      if( n_nodes >= size_t(std::numeric_limits<int>::max()) ) fatal_error() << "reactive column list: too many atoms for int indices" << std::endl;
      if( chunk_neighbors.number_of_cells() != grid.number_of_cells() ) fatal_error() << "reactive column list: neighbor list / grid mismatch" << std::endl;
      if( bl.sp_type.size() != species_type.size() || ! std::equal( species_type.begin(), species_type.end(), bl.sp_type.begin() ) )
      {
        bl.sp_type.assign( species_type.begin(), species_type.end() );
      }
      bl.n_nodes_ = n_nodes;
      grow( bl.type, std::max( n_nodes , size_t(1) ) );
      grow( bl.offset, n_nodes + 1 );
      build_atom_cell_map( grid, bl.cell_of, pec );
      BondGatherEllFunctor<KeepT, typename ColumnT::emit_type> ef;
      ell_gather_setup( grid, chunk_neighbors, domain, species_type, keep, bl, pec, opt, ef );
      for(int pass=0; pass<2; pass++)
      {
        ef.emit = col.make_emit( n_nodes, pec.gpu() );
        pec.flat( n_nodes , ef , "reactive_column_fill" );
        if( col.complete() ) return;
        col.cap = col.longest() + col.longest() / 8 + 8;
      }
      fatal_error() << "reactive column list: rows over capacity after growing it to " << col.cap << std::endl;
    }

    // Builds two bond lists (filters keep_a, keep_b) from one pass over the candidates: same lists as two
    // build_bond_list calls. ELL candidates only (opt.ell != nullptr); otherwise two build_bond_list calls.
    template<class GridT, class KeepA, class KeepB, class LaunchT>
    static inline void build_bond_lists2( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                          const std::vector<int>& species_type, const KeepA& keep_a, BondList& bla,
                                          const KeepB& keep_b, BondList& blb, const LaunchT& pec, const BondListOptions& opt )
    {
      using namespace exanb;
      if( opt.ell == nullptr || chunk_neighbors.m_chunk_size != 1 )
      {
        BondListOptions o = opt; o.ell = nullptr;
        build_bond_list( grid, chunk_neighbors, domain, species_type, keep_a, bla, pec, o );
        build_bond_list( grid, chunk_neighbors, domain, species_type, keep_b, blb, pec, o );
        return;
      }
      grid.rebuild_particle_offsets();
      const size_t n_nodes = grid.number_of_particles();
      if( n_nodes >= size_t(std::numeric_limits<int>::max()) ) fatal_error() << "reactive bond list: too many atoms for int indices" << std::endl;
      if( chunk_neighbors.number_of_cells() != grid.number_of_cells() ) fatal_error() << "reactive bond list: neighbor list / grid mismatch" << std::endl;
      opt.ell->update( grid, chunk_neighbors, opt.ell_build_id, opt.ell_streams_on_gpu, 0, pec.gpu(),
                       [&pec](){ return pec.op->parallel_execution_context("reactive_ell"); }, "reactive_bond_list" );
      if( opt.ell->stride() != n_nodes ) fatal_error() << "reactive bond list: ELL list of " << opt.ell->stride() << " atoms for " << n_nodes << std::endl;
      const size_t nblk = ( n_nodes + kBondScanBlock - 1 ) / kBondScanBlock;
      for( BondList* bl : { &bla, &blb } )
      {
        if( bl->sp_type.size() != species_type.size() || ! std::equal( species_type.begin(), species_type.end(), bl->sp_type.begin() ) )
          bl->sp_type.assign( species_type.begin(), species_type.end() );
        bl->n_nodes_ = n_nodes;
        grow( bl->type, std::max( n_nodes , size_t(1) ) );
        grow( bl->offset, n_nodes + 1 );
        bl->part.resize( std::max( nblk , size_t(1) ) , pec.gpu() );
        build_atom_cell_map( grid, bl->cell_of, pec );
        grow( bl->pos4, 4 * std::max( n_nodes , size_t(1) ) );
        pec.flat( n_nodes , BondPackAtomFunctor<typename GridT::CellParticles>{ grid.kernel_cells( pec.gpu(), false ), grid.cell_particle_offset_data(), bl->cell_of.data(),
                                                                                 bl->sp_type.data(), int( species_type.size() ), bl->pos4.data(), bl->type.data() } , "reactive_bonds_pack" );
      }
      BondGatherEll2Functor<KeepA,KeepB> f;
      f.a.pos4 = bla.pos4.data(); f.a.enbh = opt.ell->nbh(); f.a.ecount = opt.ell->count(); f.a.stride = opt.ell->stride();
      if( opt.sub != nullptr && opt.sub_radius > 0.0 && opt.ell_build_id != nullptr )
      {
        ell_sublist_update( *opt.sub, opt.sub_radius, *opt.ell, *opt.ell_build_id, bla.pos4.data(), domain, n_nodes, pec );
        f.a.enbh = opt.sub->nbh.data(); f.a.ecount = opt.sub->count.data();
      }
      f.a.cell_of = bla.cell_of.data(); f.a.dims = grid.dimension();
      f.a.xform = domain.xform(); f.a.identity = domain.xform_is_identity(); f.a.keep = keep_a;
      f.a.owned_gl = opt.owned_rows_only ? ssize_t( grid.ghost_layers() ) : ssize_t(-1);
      f.a.offset = bla.offset.data();
      f.keep_b = keep_b; f.offset_b = blb.offset.data();
      uint64_t* mask = nullptr;
      if( opt.mask != nullptr && ! opt.owned_rows_only && opt.sub != nullptr && f.a.enbh == opt.sub->nbh.data() )
      {
        grow( *opt.mask, std::max( 2 * ( ( opt.sub->cap + 63 ) / 64 ) * n_nodes , size_t(1) ) );
        mask = opt.mask->data();
      }
      auto pass = [&]( const char* tag )
      {
        if( mask != nullptr ) pec.flat( n_nodes , BondGatherMaskFunctor<KeepA,KeepB>{ f, mask } , tag );
        else                  pec.flat( n_nodes , f , tag );
      };
      pass( "reactive_bonds_count" );
      bond_list_scan_and_grow( bla, n_nodes, opt.reverse, pec );
      bond_list_scan_and_grow( blb, n_nodes, opt.reverse, pec );
      f.a.emit = EmitJRij{ bla.j.data(), bla.rij.data() }; f.j_b = blb.j.data(); f.rij_b = blb.rij.data();
      pass( "reactive_bonds_fill" );
      if( opt.reverse )
      {
        pec.flat( n_nodes , BondReverseFunctor{ bla.offset.data(), bla.j.data(), bla.rev.data() } , "reactive_bonds_rev" );
        pec.flat( n_nodes , BondReverseFunctor{ blb.offset.data(), blb.j.data(), blb.rev.data() } , "reactive_bonds_rev" );
      }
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

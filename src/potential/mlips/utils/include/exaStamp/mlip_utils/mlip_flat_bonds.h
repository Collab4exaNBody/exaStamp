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

// Flat atoms and CSR bonds for the staged (gather -> kernels -> scatter) machine-learning potentials.
//
// Flat atom index = grid cell particle offset + index in cell, over all cells (ghost cells included). The central
// (non-ghost) atoms get the bonds to their neighbours within the model cutoff, r_ij = r_j - r_i in the real frame
// (domain xform applied); ghosts get none. The kernels write forces on all atoms (ghosts included), per-atom energies
// and per-atom virials (the whole bond virial on the central atom); mlip_scatter_outputs adds them into the grid
// fields, so that the force operator needs, in the simulation:
//
//   compute_force_prolog: [ zero_force_energy: { ghost: true } ]
//   compute_force_epilog: [ update_force_energy_from_ghost, force_to_accel ]
//
// Two implementations with the same result: gather_bonds / scatter_outputs on the host (OpenMP), and
// gather_bonds_gpu / scatter_outputs_gpu on the device (onika kernels, one thread per cell), so that a GPU run keeps
// positions, bonds and outputs on the device. Atoms whose species is not in the model are neither centres nor
// neighbours.

#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exanb/particle_neighbors/chunk_neighbors_apply.h>
#include <exanb/core/grid_algorithm.h>
#include <exaStamp/unit_system.h>
#include <exaStamp/ell_neighbors.h>

#include <onika/log.h>
#include <onika/memory/allocator.h>
#include <onika/cuda/cuda.h>
#include <onika/parallel/parallel_for.h>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

namespace exaStamp
{
  namespace mlip_utils
  {
    // CSR bonds of the central atoms, read by the kernels (device addressable when the arrays are)
    struct BondsView
    {
      int n_central = 0;                     // number of central atoms
      const int* central_atoms = nullptr;       // [n_central] flat index of the central atoms (device gather: ordered by model type)
      int n_nodes = 0;                  // number of flat atoms (ghosts included)
      const int* type = nullptr;        // [n_nodes] model type (0 .. ntypes-1), -1: not in the model
      const int64_t* offset = nullptr;  // [n_nodes+1] bonds of atom i: offset[i] .. offset[i+1]
      const int* j = nullptr;           // [nbonds] flat index of the neighbour
      const double* rij = nullptr;      // [nbonds][3] r_j - r_i
      const int* nb = nullptr;          // single-pass gather: bonds of atom i: offset[i] .. offset[i] + nb[i], then unused slots
      ONIKA_HOST_DEVICE_FUNC inline int64_t end(size_t i) const { return nb != nullptr ? offset[i] + nb[i] : offset[i+1]; }
    };

    // outputs, in eV and eV/ang (added into, zeroed by the gather)
    struct OutputsView
    {
      double* f = nullptr;              // [n_nodes][3]
      double* energy_atom = nullptr;          // [n_nodes]
      double* virial_atom = nullptr;          // [n_nodes][6] xx yy zz xy xz yz, or nullptr
    };

    // array of the device gather that the host never reads: device memory (EllBuffer), grown without copy or initialization.
    // A copy starts empty (the contexts that hold a FlatBonds stay copyable), the gather fills it again
    template<class T>
    struct GatherBuffer : public exaStamp::EllBuffer<T>
    {
      GatherBuffer() = default;
      GatherBuffer(const GatherBuffer&) {}
      GatherBuffer& operator = (const GatherBuffer& o) { if( this != &o ) this->release(); return *this; }
      inline void grow( size_t n ) { this->reserve( n , true ); }
    };

    // storage of the flat arrays, kept from step to step
    struct FlatBonds
    {
      onika::memory::CudaMMVector<int> type;
      onika::memory::CudaMMVector<int> central_atoms;
      onika::memory::CudaMMVector<int64_t> offset;
      onika::memory::CudaMMVector<int> nbh;
      onika::memory::CudaMMVector<double> rij;
      onika::memory::CudaMMVector<double> f;
      onika::memory::CudaMMVector<double> energy_atom;
      onika::memory::CudaMMVector<double> virial_atom;
      // device gather only
      onika::memory::CudaMMVector<int> sp_type;     // copy of species_type
      onika::memory::CudaMMVector<int> elem;        // [ntypes] central atoms of each model type, then insertion cursors
      onika::memory::CudaMMVector<int64_t> part;    // block sums of the bond counts
      // device gather from the ELL list only
      GatherBuffer<uint32_t> cell_of;   // [n] cell of each particle (refreshed with the ELL list)
      GatherBuffer<double> pos4;        // [4n] x, y, z, model type (every call)
      uint64_t ell_builds_seen = std::numeric_limits<uint64_t>::max();
      // single-pass gather: slots by the lengths of the ELL rows and central atoms, refreshed with the ELL list
      GatherBuffer<int64_t> cap_offset;
      GatherBuffer<int> cap_central;
      GatherBuffer<int> nb;             // [n] bonds of each atom (every call)
      GatherBuffer<int> cap_nbh;        // nbh and rij of the ELL gather (with unused slots if single pass)
      GatherBuffer<double> cap_rij;
      uint64_t cap_builds_seen = std::numeric_limits<uint64_t>::max();
      int cap_ncentral = 0;
      int64_t cap_nbonds = 0;
    };

    // device gather candidates from the shared ELL list (include/exaStamp/ell_neighbors.h) instead of the chunk streams:
    // decoded once per neighbor list build, one thread per particle (the host must not read the bonds: device memory); same bonds in the same order (the ELL rows keep
    // the stream order). Needs chunk size 1.
    struct MlipEllOptions
    {
      exaStamp::EllNeighbors* ell = nullptr;
      const uint64_t* build_id = nullptr;   // slot chunk_neighbors_build_id (nullptr: rebuilt at every call)
      bool streams_on_gpu = false;          // slot chunk_neighbors_on_gpu
      // no counting pass: the slots of an atom are those of its ELL row (more memory), the kernels must use BondsView::end
      bool single_pass = false;
    };

    // species map given as a pointer and a size (gather_bonds takes any container with size() and data())
    struct SpeciesMapView
    {
      const int* p = nullptr;
      int n = 0;
      inline int size() const { return n; }
      inline const int* data() const { return p; }
    };

    // Gathers the flat atoms and the bonds of the central atoms within rcut. species_type: exaStamp species index ->
    // model type (-1: not in the model, such atoms are neither centres nor neighbours).
    template<class GridT, class SpeciesVecT>
    static inline void gather_bonds( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                     const SpeciesVecT& species_type, double rcut, bool want_virial_atom,
                                     FlatBonds& fb, BondsView& bv, OutputsView& out, int nth )
    {
      using namespace exanb;
      chunk_neighbors.require_streams();   // here, not in the OpenMP threads below
      grid.rebuild_particle_offsets();
      const size_t ncells = grid.number_of_cells();
      const size_t* poff = grid.cell_particle_offset_data();
      const size_t n_nodes = grid.number_of_particles();
      if( n_nodes >= size_t(std::numeric_limits<int>::max()) ) fatal_error() << "MLIP flat bonds: too many atoms for int indices" << std::endl;
      auto* cells = grid.cells();
      const IJK dims = grid.dimension();
      const Mat3d xform = domain.xform();
      const bool identity = domain.xform_is_identity();
      const double rc2 = rcut * rcut;

      fb.type.resize( n_nodes );
      fb.offset.assign( n_nodes + 1 , 0 );
      int* type = fb.type.data();
      int64_t* offset = fb.offset.data();
      const int nspecies = species_type.size();
      const int* sp_type = species_type.data();

      // pass 1: types, bond counts
      size_t ncentral = 0;
#     pragma omp parallel for schedule(static) num_threads(nth)
      for(size_t c=0;c<ncells;c++)
      {
        const size_t np = cells[c].size();
        const auto* __restrict__ ty = cells[c][field::type];
        for(size_t p=0;p<np;p++)
        {
          const int s = ty[p];
          type[poff[c]+p] = ( s >= 0 && s < nspecies ) ? sp_type[s] : -1;
        }
      }
#     pragma omp parallel for schedule(dynamic) reduction(+:ncentral) num_threads(nth)
      for(size_t c=0;c<ncells;c++)
      {
        if( grid.is_ghost_cell(c) ) continue;
        const size_t np = cells[c].size();
        for(size_t p=0;p<np;p++) if( type[poff[c]+p] >= 0 ) ++ ncentral;
        const auto* __restrict__ rx = cells[c][field::rx];
        const auto* __restrict__ ry = cells[c][field::ry];
        const auto* __restrict__ rz = cells[c][field::rz];
        apply_cell_particle_neighbors( grid, chunk_neighbors, c, grid_index_to_ijk(dims,c), std::false_type{},
          [&](unsigned int p, size_t cb, unsigned int pb, size_t)
          {
            if( type[poff[c]+p] < 0 || type[poff[cb]+pb] < 0 ) return;
            Vec3d d = { cells[cb][field::rx][pb] - rx[p], cells[cb][field::ry][pb] - ry[p], cells[cb][field::rz][pb] - rz[p] };
            if( !identity ) d = xform * d;
            if( norm2(d) < rc2 ) ++ offset[ poff[c] + p + 1 ];
          } );
      }

      // central atoms, CSR offsets
      fb.central_atoms.resize( ncentral );
      {
        size_t k = 0;
        for(size_t c=0;c<ncells;c++)
        {
          if( grid.is_ghost_cell(c) ) continue;
          const size_t np = cells[c].size();
          for(size_t p=0;p<np;p++) if( type[poff[c]+p] >= 0 ) fb.central_atoms[k++] = int( poff[c] + p );
        }
      }
      for(size_t i=0;i<n_nodes;i++) offset[i+1] += offset[i];
      const size_t nbonds = offset[n_nodes];
      fb.nbh.resize( nbonds );
      fb.rij.resize( 3 * nbonds );
      int* nbh = fb.nbh.data();
      double* rij = fb.rij.data();

      // pass 2: bonds
#     pragma omp parallel for schedule(dynamic) num_threads(nth)
      for(size_t c=0;c<ncells;c++)
      {
        if( grid.is_ghost_cell(c) ) continue;
        const auto* __restrict__ rx = cells[c][field::rx];
        const auto* __restrict__ ry = cells[c][field::ry];
        const auto* __restrict__ rz = cells[c][field::rz];
        int64_t q = 0;
        unsigned int plast = ~0u;
        apply_cell_particle_neighbors( grid, chunk_neighbors, c, grid_index_to_ijk(dims,c), std::false_type{},
          [&](unsigned int p, size_t cb, unsigned int pb, size_t)
          {
            if( p != plast ) { q = offset[ poff[c] + p ]; plast = p; }
            if( type[poff[c]+p] < 0 || type[poff[cb]+pb] < 0 ) return;
            Vec3d d = { cells[cb][field::rx][pb] - rx[p], cells[cb][field::ry][pb] - ry[p], cells[cb][field::rz][pb] - rz[p] };
            if( !identity ) d = xform * d;
            if( norm2(d) < rc2 )
            {
              nbh[q] = int( poff[cb] + pb );
              rij[3*q] = d.x; rij[3*q+1] = d.y; rij[3*q+2] = d.z;
              ++ q;
            }
          } );
      }

      fb.f.assign( 3 * n_nodes , 0.0 );
      fb.energy_atom.assign( n_nodes , 0.0 );
      if( want_virial_atom ) fb.virial_atom.assign( 6 * n_nodes , 0.0 );
      else fb.virial_atom.clear();

      bv = BondsView{};
      bv.n_central = int( ncentral );
      bv.central_atoms = fb.central_atoms.data();
      bv.n_nodes = int( n_nodes );
      bv.type = type;
      bv.offset = offset;
      bv.j = nbh;
      bv.rij = rij;
      out = OutputsView{};
      out.f = fb.f.data();
      out.energy_atom = fb.energy_atom.data();
      out.virial_atom = want_virial_atom ? fb.virial_atom.data() : nullptr;
    }

    // model outputs (eV, eV/ang) added into the grid fields, ghosts included (folded back by update_*_from_ghost)
    template<class GridT>
    static inline void scatter_outputs( GridT& grid, const FlatBonds& fb, int nth )
    {
      using namespace exanb;
      static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;
      static constexpr double conv_energy = EXASTAMP_CONST_QUANTITY( 1. * eV );
      const size_t ncells = grid.number_of_cells();
      const size_t* poff = grid.cell_particle_offset_data();
      auto* cells = grid.cells();
      const double* f = fb.f.data();
      const double* ea = fb.energy_atom.data();
      const double* va = fb.virial_atom.empty() ? nullptr : fb.virial_atom.data();
#     pragma omp parallel for schedule(static) num_threads(nth)
      for(size_t c=0;c<ncells;c++)
      {
        const size_t np = cells[c].size();
        auto* __restrict__ fx = cells[c][field::fx];
        auto* __restrict__ fy = cells[c][field::fy];
        auto* __restrict__ fz = cells[c][field::fz];
        auto* __restrict__ ep = cells[c][field::ep];
        for(size_t p=0;p<np;p++)
        {
          const size_t i = poff[c] + p;
          fx[p] += f[3*i] * conv_energy;
          fy[p] += f[3*i+1] * conv_energy;
          fz[p] += f[3*i+2] * conv_energy;
          ep[p] += ea[i] * conv_energy;
          if constexpr ( has_virial_field )
          {
            if( va != nullptr )
            {
              const double* v = va + 6*i;    // xx yy zz xy xz yz
              cells[c][field::virial][p] += Mat3d{ v[0], v[3], v[4], v[3], v[1], v[5], v[4], v[5], v[2] } * conv_energy;
            }
          }
        }
      }
    }


    // ======================= device gather / scatter =======================

    // one thread per cell: model types of its atoms, then, for a non-ghost cell, the bonds of each atom within rcut
    // (same order as the host gather). Count pass (j == nullptr): bond counts into offset[i+1] and central atoms per
    // model type into elem. Fill pass: bonds from offset[i], central atoms placed in central_atoms at the cursors elem
    // (ordered by type), outputs zeroed (ghosts included).
    template<class CellsT>
    struct GatherCellFunctor
    {
      CellsT* cells = nullptr;
      exanb::GridChunkNeighborsData nbh = nullptr;
      unsigned int cs = 1;              // chunk size of the neighbour streams
      exanb::IJK dims;
      ssize_t gl = 0;                   // ghost layers
      const size_t* poff = nullptr;
      const int* sp_type = nullptr;
      int nspecies = 0;
      exanb::Mat3d xform;
      bool identity = true;
      double rc2 = 0.0;
      int* type = nullptr;
      int64_t* offset = nullptr;
      int* elem = nullptr;
      int* central_atoms = nullptr;             // fill pass
      int* j = nullptr;                 // fill pass
      double* rij = nullptr;            // fill pass
      double* f = nullptr;              // fill pass, zeroed
      double* energy_atom = nullptr;
      double* virial_atom = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline int model_type(int s) const { return ( s >= 0 && s < nspecies ) ? sp_type[s] : -1; }

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t c ) const
      {
        using namespace exanb;
        const bool fill = j != nullptr;
        const unsigned int np = cells[c].size();
        const size_t p0 = poff[c];
        const auto* __restrict__ ty = cells[c][field::type];
        for(unsigned int p=0;p<np;p++)
        {
          const size_t i = p0 + p;
          if( !fill ) { type[i] = model_type( ty[p] ); offset[i+1] = 0; }
          else
          {
            f[3*i] = 0.0; f[3*i+1] = 0.0; f[3*i+2] = 0.0;
            energy_atom[i] = 0.0;
            if( virial_atom != nullptr ) for(int k=0;k<6;k++) virial_atom[6*i+k] = 0.0;
          }
        }
        const IJK loc_a = grid_index_to_ijk( dims, c );
        if( loc_a.i < gl || loc_a.j < gl || loc_a.k < gl || loc_a.i >= dims.i - gl || loc_a.j >= dims.j - gl || loc_a.k >= dims.k - gl ) return;
        if( np == 0 ) return;

        const auto* __restrict__ rx = cells[c][field::rx];
        const auto* __restrict__ ry = cells[c][field::ry];
        const auto* __restrict__ rz = cells[c][field::rz];
        const auto sinfo = chunknbh_stream_info( nbh[c] , np );
        const uint16_t* __restrict__ stream = sinfo.stream;
        for(unsigned int p_a=0;p_a<np;p_a++)
        {
          if( sinfo.offset != nullptr ) stream = sinfo.stream + sinfo.offset[p_a] + sinfo.shift;
          const size_t i = p0 + p_a;
          const int ta = model_type( ty[p_a] );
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
              if( ta < 0 ) continue;
              for(unsigned int k=0;k<cs;k++)
              {
                const unsigned int pb = chunk_start + k;
                if( pb >= nb || ( cb == c && pb == p_a ) ) continue;
                if( model_type( tyb[pb] ) < 0 ) continue;
                Vec3d d = { rxb[pb] - rx[p_a], ryb[pb] - ry[p_a], rzb[pb] - rz[p_a] };
                if( !identity ) d = xform * d;
                if( norm2(d) >= rc2 ) continue;
                if( fill ) { j[q] = int( poff[cb] + pb ); rij[3*q] = d.x; rij[3*q+1] = d.y; rij[3*q+2] = d.z; }
                ++ q;
              }
            }
          }
          if( ta < 0 ) continue;
          if( !fill ) { offset[i+1] = q; ONIKA_CU_ATOMIC_ADD( elem[ta] , 1 ); }
          else central_atoms[ ONIKA_CU_ATOMIC_ADD( elem[ta] , 1 ) ] = int( i );
        }
      }
    };

    // ELL gather helpers: particle -> cell map, packed positions and model types
    template<class CellsT>
    struct EllCellOfFunctor
    {
      CellsT* cells = nullptr; const size_t* poff = nullptr; uint32_t* cell_of = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t c ) const
      {
        const unsigned int np = cells[c].size();
        for(unsigned int p=0;p<np;p++) cell_of[ poff[c] + p ] = uint32_t( c );
      }
    };
    template<class CellsT>
    struct EllPackFunctor
    {
      CellsT* cells = nullptr; const size_t* poff = nullptr; const uint32_t* cell_of = nullptr;
      const int* sp_type = nullptr; int nspecies = 0;
      double* pos4 = nullptr; int* type = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        const size_t c = cell_of[i]; const size_t p = i - poff[c];
        const int s = cells[c][field::type][p];
        const int t = ( s >= 0 && s < nspecies ) ? sp_type[s] : -1;
        type[i] = t;
        pos4[4*i] = cells[c][field::rx][p]; pos4[4*i+1] = cells[c][field::ry][p]; pos4[4*i+2] = cells[c][field::rz][p]; pos4[4*i+3] = double( t );
      }
    };

    // one thread per particle, candidates of the ELL list; same passes and outputs as GatherCellFunctor
    struct GatherEllFunctor
    {
      const double* pos4 = nullptr;
      const uint32_t* cell_of = nullptr;
      const uint32_t* enbh = nullptr;
      const uint32_t* ecount = nullptr;
      size_t stride = 0;
      exanb::IJK dims;
      ssize_t gl = 0;
      exanb::Mat3d xform;
      bool identity = true;
      double rc2 = 0.0;
      int64_t* offset = nullptr;
      int* elem = nullptr;
      int* central_atoms = nullptr;     // fill pass
      int* j = nullptr;                 // fill pass
      double* rij = nullptr;            // fill pass
      double* f = nullptr;              // fill pass, zeroed
      double* energy_atom = nullptr;
      double* virial_atom = nullptr;
      int* nb = nullptr;                // single pass: bond counts; offset and central_atoms are given

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        using namespace exanb;
        const bool fill = j != nullptr;
        if( !fill ) offset[i+1] = 0;
        else
        {
          f[3*i] = 0.0; f[3*i+1] = 0.0; f[3*i+2] = 0.0;
          energy_atom[i] = 0.0;
          if( virial_atom != nullptr ) for(int k=0;k<6;k++) virial_atom[6*i+k] = 0.0;
          if( nb != nullptr ) nb[i] = 0;
        }
        const IJK loc_a = grid_index_to_ijk( dims, cell_of[i] );
        if( loc_a.i < gl || loc_a.j < gl || loc_a.k < gl || loc_a.i >= dims.i - gl || loc_a.j >= dims.j - gl || loc_a.k >= dims.k - gl ) return;
        const int ta = int( pos4[4*i+3] );
        if( ta < 0 ) return;
        const double xa = pos4[4*i], ya = pos4[4*i+1], za = pos4[4*i+2];
        int64_t q = fill ? offset[i] : 0;
        const unsigned int nn = ecount[i];
        for(unsigned int n=0;n<nn;n++)
        {
          const uint32_t jf = enbh[ size_t(n) * stride + i ];
          if( jf == uint32_t(i) ) continue;
          const double* pb = pos4 + 4*size_t(jf);
          if( int( pb[3] ) < 0 ) continue;
          Vec3d d = { pb[0] - xa, pb[1] - ya, pb[2] - za };
          if( !identity ) d = xform * d;
          if( norm2(d) >= rc2 ) continue;
          if( fill ) { j[q] = int( jf ); rij[3*q] = d.x; rij[3*q+1] = d.y; rij[3*q+2] = d.z; }
          ++ q;
        }
        if( !fill ) { offset[i+1] = q; ONIKA_CU_ATOMIC_ADD( elem[ta] , 1 ); }
        else if( nb != nullptr ) nb[i] = int( q - offset[i] );
        else central_atoms[ ONIKA_CU_ATOMIC_ADD( elem[ta] , 1 ) ] = int( i );
      }
    };

    // single-pass gather, after a build of the ELL list: slots of each atom (its ELL row if it is a central atom) and number of
    // central atoms per type, then (central != nullptr) the central atoms ordered by type
    struct EllCapFunctor
    {
      const double* pos4 = nullptr;
      const uint32_t* cell_of = nullptr;
      const uint32_t* ecount = nullptr;
      exanb::IJK dims;
      ssize_t gl = 0;
      int64_t* offset = nullptr;
      int* elem = nullptr;
      int* central = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        using namespace exanb;
        const IJK c = grid_index_to_ijk( dims, cell_of[i] );
        const int ta = int( pos4[4*i+3] );
        const bool in = ta >= 0 && c.i >= gl && c.j >= gl && c.k >= gl && c.i < dims.i - gl && c.j < dims.j - gl && c.k < dims.k - gl;
        if( central == nullptr )
        {
          offset[i+1] = in ? ecount[i] : 0;
          if( in ) ONIKA_CU_ATOMIC_ADD( elem[ta] , 1 );
        }
        else if( in ) central[ ONIKA_CU_ATOMIC_ADD( elem[ta] , 1 ) ] = int( i );
      }
    };

    // bond counts (in offset[i+1]) to offsets, in blocks of kScanBlock atoms: block sums, then offsets from the
    // block bases (exclusive scan of the block sums on the host, a few values)
    static constexpr size_t kScanBlock = 256;
    struct ScanSumFunctor
    {
      const int64_t* offset = nullptr;
      int64_t* part = nullptr;
      size_t n = 0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t b ) const
      {
        const size_t i1 = ( b + 1 ) * kScanBlock < n ? ( b + 1 ) * kScanBlock : n;
        int64_t s = 0;
        for(size_t i=b*kScanBlock;i<i1;i++) s += offset[i+1];
        part[b] = s;
      }
    };
    struct ScanOffsetFunctor
    {
      int64_t* offset = nullptr;
      const int64_t* part = nullptr;
      size_t n = 0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t b ) const
      {
        const size_t i1 = ( b + 1 ) * kScanBlock < n ? ( b + 1 ) * kScanBlock : n;
        int64_t s = part[b];
        if( b == 0 ) offset[0] = 0;
        for(size_t i=b*kScanBlock;i<i1;i++) { s += offset[i+1]; offset[i+1] = s; }
      }
    };

    // grows v to n elements at least, contents lost (keeping the size touches no element: no host access to device data)
    template<class T> static inline void grow(onika::memory::CudaMMVector<T>& v, size_t n)
    {
      if( v.size() >= n ) return;
      onika::memory::CudaMMVector<T>().swap( v );
      v.resize( n + n / 16 );
    }

    // device version of gather_bonds. ntypes: number of model types. pec: launcher of the calling operator
    // (mlip_onika_launch.h). Central atoms are ordered by model type in bv.central_atoms.
    template<class GridT, class LaunchT>
    static inline void gather_bonds_gpu( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                         const std::vector<int>& species_type, int ntypes, double rcut, bool want_virial_atom,
                                         FlatBonds& fb, BondsView& bv, OutputsView& out, const LaunchT& pec,
                                         const MlipEllOptions* ell_opt = nullptr )
    {
      using namespace exanb;
      grid.rebuild_particle_offsets();
      const size_t ncells = grid.number_of_cells();
      const size_t n_nodes = grid.number_of_particles();
      if( n_nodes >= size_t(std::numeric_limits<int>::max()) ) fatal_error() << "MLIP flat bonds: too many atoms for int indices" << std::endl;

      if( fb.sp_type.size() != species_type.size() || ! std::equal( species_type.begin(), species_type.end(), fb.sp_type.begin() ) )
      {
        fb.sp_type.assign( species_type.begin(), species_type.end() );
      }
      grow( fb.type, n_nodes );
      grow( fb.offset, n_nodes + 1 );
      grow( fb.f, 3 * n_nodes );
      grow( fb.energy_atom, n_nodes );
      if( want_virial_atom ) grow( fb.virial_atom, 6 * n_nodes );
      fb.elem.assign( std::max( ntypes , 1 ) , 0 );
      const size_t nblk = ( n_nodes + kScanBlock - 1 ) / kScanBlock;
      grow( fb.part, std::max( nblk , size_t(1) ) );

      const bool use_ell = ell_opt != nullptr && ell_opt->ell != nullptr && chunk_neighbors.m_chunk_size == 1;
      if( use_ell )
      {
        // positions packed, then the two passes over the ELL candidates (rows of the owned particles)
        const ssize_t gl = grid.ghost_layers();
        exaStamp::EllNeighbors& ell = *ell_opt->ell;
        ell.update( grid, chunk_neighbors, ell_opt->build_id, ell_opt->streams_on_gpu, gl, pec.gpu(),
                    [&pec](){ return pec.op->parallel_execution_context("mlip_ell"); }, "mlip_flat_bonds" );
        if( ell.stride() != n_nodes ) fatal_error() << "MLIP flat bonds: ELL list of " << ell.stride() << " atoms for " << n_nodes << std::endl;
        if( fb.ell_builds_seen != ell.m_nb_builds || fb.cell_of.capacity() < n_nodes )
        {
          fb.cell_of.grow( std::max( n_nodes , size_t(1) ) );
          pec.flat( ncells , EllCellOfFunctor<typename GridT::CellParticles>{ grid.kernel_cells( pec.gpu(), false ), grid.cell_particle_offset_data(), fb.cell_of.data() } , "mlip_ell_cell_of" );
          fb.ell_builds_seen = ell.m_nb_builds;
        }
        fb.pos4.grow( 4 * std::max( n_nodes , size_t(1) ) );
        pec.flat( n_nodes , EllPackFunctor<typename GridT::CellParticles>{ grid.kernel_cells( pec.gpu(), false ), grid.cell_particle_offset_data(), fb.cell_of.data(),
                                                                            fb.sp_type.data(), int( species_type.size() ), fb.pos4.data(), fb.type.data() } , "mlip_ell_pack" );
        GatherEllFunctor ef;
        ef.pos4 = fb.pos4.data(); ef.cell_of = fb.cell_of.data(); ef.enbh = ell.nbh(); ef.ecount = ell.count(); ef.stride = ell.stride();
        ef.dims = grid.dimension(); ef.gl = gl; ef.xform = domain.xform(); ef.identity = domain.xform_is_identity(); ef.rc2 = rcut * rcut;
        if( ell_opt->single_pass )
        {
          if( fb.cap_builds_seen != ell.m_nb_builds || fb.cap_offset.capacity() < n_nodes + 1 )
          {
            fb.cap_offset.grow( n_nodes + 1 );
            EllCapFunctor cf;
            cf.pos4 = fb.pos4.data(); cf.cell_of = fb.cell_of.data(); cf.ecount = ell.count(); cf.dims = grid.dimension(); cf.gl = gl;
            cf.offset = fb.cap_offset.data(); cf.elem = fb.elem.data();
            pec.flat( n_nodes , cf , "mlip_gather_slots" );
            fb.cap_ncentral = 0;
            for(int t=0;t<ntypes;t++) { const int n = fb.elem[t]; fb.elem[t] = fb.cap_ncentral; fb.cap_ncentral += n; }
            fb.cap_nbonds = 0;
            if( n_nodes > 0 )
            {
              pec.flat( nblk , ScanSumFunctor{ fb.cap_offset.data(), fb.part.data(), n_nodes } , "mlip_gather_scan" );
              for(size_t b=0;b<nblk;b++) { const int64_t s = fb.part[b]; fb.part[b] = fb.cap_nbonds; fb.cap_nbonds += s; }
              pec.flat( nblk , ScanOffsetFunctor{ fb.cap_offset.data(), fb.part.data(), n_nodes } , "mlip_gather_scan" );
            }
            fb.cap_central.grow( std::max( fb.cap_ncentral , 1 ) );
            cf.central = fb.cap_central.data();
            pec.flat( n_nodes , cf , "mlip_gather_slots" );
            fb.cap_builds_seen = ell.m_nb_builds;
          }
          fb.nb.grow( std::max( n_nodes , size_t(1) ) );
          fb.cap_nbh.grow( std::max( fb.cap_nbonds , int64_t(1) ) );
          fb.cap_rij.grow( 3 * std::max( fb.cap_nbonds , int64_t(1) ) );
          ef.offset = fb.cap_offset.data(); ef.nb = fb.nb.data(); ef.j = fb.cap_nbh.data(); ef.rij = fb.cap_rij.data();
          ef.f = fb.f.data(); ef.energy_atom = fb.energy_atom.data(); ef.virial_atom = want_virial_atom ? fb.virial_atom.data() : nullptr;
          pec.flat( n_nodes , ef , "mlip_gather_fill" );
          bv = BondsView{};
          bv.n_central = fb.cap_ncentral; bv.central_atoms = fb.cap_central.data(); bv.n_nodes = int( n_nodes );
          bv.type = fb.type.data(); bv.offset = fb.cap_offset.data(); bv.j = fb.cap_nbh.data(); bv.rij = fb.cap_rij.data(); bv.nb = fb.nb.data();
          out = OutputsView{};
          out.f = fb.f.data(); out.energy_atom = fb.energy_atom.data(); out.virial_atom = want_virial_atom ? fb.virial_atom.data() : nullptr;
          return;
        }
        ef.offset = fb.offset.data(); ef.elem = fb.elem.data();
        pec.flat( n_nodes , ef , "mlip_gather_count" );
        int ncentral = 0;
        for(int t=0;t<ntypes;t++) { const int n = fb.elem[t]; fb.elem[t] = ncentral; ncentral += n; }
        int64_t nbonds = 0;
        if( n_nodes > 0 )
        {
          pec.flat( nblk , ScanSumFunctor{ fb.offset.data(), fb.part.data(), n_nodes } , "mlip_gather_scan" );
          for(size_t b=0;b<nblk;b++) { const int64_t s = fb.part[b]; fb.part[b] = nbonds; nbonds += s; }
          pec.flat( nblk , ScanOffsetFunctor{ fb.offset.data(), fb.part.data(), n_nodes } , "mlip_gather_scan" );
        }
        grow( fb.central_atoms, std::max( ncentral , 1 ) );
        fb.cap_nbh.grow( std::max( nbonds , int64_t(1) ) );
        fb.cap_rij.grow( 3 * std::max( nbonds , int64_t(1) ) );
        ef.central_atoms = fb.central_atoms.data(); ef.j = fb.cap_nbh.data(); ef.rij = fb.cap_rij.data();
        ef.f = fb.f.data(); ef.energy_atom = fb.energy_atom.data(); ef.virial_atom = want_virial_atom ? fb.virial_atom.data() : nullptr;
        pec.flat( n_nodes , ef , "mlip_gather_fill" );
        bv = BondsView{};
        bv.n_central = ncentral; bv.central_atoms = fb.central_atoms.data(); bv.n_nodes = int( n_nodes );
        bv.type = fb.type.data(); bv.offset = fb.offset.data(); bv.j = fb.cap_nbh.data(); bv.rij = fb.cap_rij.data();
        out = OutputsView{};
        out.f = fb.f.data(); out.energy_atom = fb.energy_atom.data(); out.virial_atom = want_virial_atom ? fb.virial_atom.data() : nullptr;
        return;
      }

      GatherCellFunctor<typename GridT::CellParticles> gf;
      gf.cells = grid.kernel_cells( pec.gpu(), false );
      gf.nbh = chunk_neighbors.data();
      gf.cs = chunk_neighbors.m_chunk_size;
      gf.dims = grid.dimension();
      gf.gl = grid.ghost_layers();
      gf.poff = grid.cell_particle_offset_data();
      gf.sp_type = fb.sp_type.data();
      gf.nspecies = int( species_type.size() );
      gf.xform = domain.xform();
      gf.identity = domain.xform_is_identity();
      gf.rc2 = rcut * rcut;
      gf.type = fb.type.data();
      gf.offset = fb.offset.data();
      gf.elem = fb.elem.data();

      // pass 1: types, bond counts, central atoms per type
      pec.flat( ncells , gf , "mlip_gather_count" );
      int ncentral = 0;
      for(int t=0;t<ntypes;t++) { const int n = fb.elem[t]; fb.elem[t] = ncentral; ncentral += n; }

      // offsets
      int64_t nbonds = 0;
      if( n_nodes > 0 )
      {
        pec.flat( nblk , ScanSumFunctor{ fb.offset.data(), fb.part.data(), n_nodes } , "mlip_gather_scan" );
        for(size_t b=0;b<nblk;b++) { const int64_t s = fb.part[b]; fb.part[b] = nbonds; nbonds += s; }
        pec.flat( nblk , ScanOffsetFunctor{ fb.offset.data(), fb.part.data(), n_nodes } , "mlip_gather_scan" );
      }
      grow( fb.central_atoms, std::max( ncentral , 1 ) );
      grow( fb.nbh, std::max( nbonds , int64_t(1) ) );
      grow( fb.rij, 3 * std::max( nbonds , int64_t(1) ) );

      // pass 2: bonds, central atoms ordered by type, outputs zeroed
      gf.central_atoms = fb.central_atoms.data();
      gf.j = fb.nbh.data();
      gf.rij = fb.rij.data();
      gf.f = fb.f.data();
      gf.energy_atom = fb.energy_atom.data();
      gf.virial_atom = want_virial_atom ? fb.virial_atom.data() : nullptr;
      pec.flat( ncells , gf , "mlip_gather_fill" );

      bv = BondsView{};
      bv.n_central = ncentral;
      bv.central_atoms = fb.central_atoms.data();
      bv.n_nodes = int( n_nodes );
      bv.type = fb.type.data();
      bv.offset = fb.offset.data();
      bv.j = fb.nbh.data();
      bv.rij = fb.rij.data();
      out = OutputsView{};
      out.f = fb.f.data();
      out.energy_atom = fb.energy_atom.data();
      out.virial_atom = want_virial_atom ? fb.virial_atom.data() : nullptr;
    }

    // one thread per cell: model outputs (eV, eV/ang) added into the grid fields, ghosts included
    template<class CellsT, bool HasVirial>
    struct ScatterCellFunctor
    {
      CellsT* cells = nullptr;
      const size_t* poff = nullptr;
      const double* f = nullptr;
      const double* energy_atom = nullptr;
      const double* virial_atom = nullptr;
      double conv = 1.0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t c ) const
      {
        using namespace exanb;
        const unsigned int np = cells[c].size();
        auto* __restrict__ fx = cells[c][field::fx];
        auto* __restrict__ fy = cells[c][field::fy];
        auto* __restrict__ fz = cells[c][field::fz];
        auto* __restrict__ ep = cells[c][field::ep];
        for(unsigned int p=0;p<np;p++)
        {
          const size_t i = poff[c] + p;
          fx[p] += f[3*i] * conv;
          fy[p] += f[3*i+1] * conv;
          fz[p] += f[3*i+2] * conv;
          if( energy_atom != nullptr ) ep[p] += energy_atom[i] * conv;
          if constexpr ( HasVirial )
          {
            if( virial_atom != nullptr )
            {
              const double* v = virial_atom + 6*i;    // xx yy zz xy xz yz
              cells[c][field::virial][p] += Mat3d{ v[0], v[3], v[4], v[3], v[1], v[5], v[4], v[5], v[2] } * conv;
            }
          }
        }
      }
    };

    // device version of scatter_outputs
    template<class GridT, class LaunchT>
    static inline void scatter_outputs_gpu( GridT& grid, const FlatBonds& fb, bool want_virial_atom, const LaunchT& pec, bool want_energy_atom = true )
    {
      using namespace exanb;
      static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;
      ScatterCellFunctor<typename GridT::CellParticles, has_virial_field> sf;
      sf.cells = grid.kernel_cells( pec.gpu() );
      sf.poff = grid.cell_particle_offset_data();
      sf.f = fb.f.data();
      sf.energy_atom = want_energy_atom ? fb.energy_atom.data() : nullptr;
      sf.virial_atom = want_virial_atom ? fb.virial_atom.data() : nullptr;
      sf.conv = EXASTAMP_CONST_QUANTITY( 1. * eV );
      pec.flat( grid.number_of_cells() , sf , "mlip_scatter" );
    }

  }
}

namespace onika
{
  namespace parallel
  {
    template<class CellsT> struct ParallelForFunctorTraits< exaStamp::mlip_utils::GatherCellFunctor<CellsT> > { static inline constexpr bool CudaCompatible = true; };
    template<class CellsT, bool V> struct ParallelForFunctorTraits< exaStamp::mlip_utils::ScatterCellFunctor<CellsT,V> > { static inline constexpr bool CudaCompatible = true; };
    template<class CellsT> struct ParallelForFunctorTraits< exaStamp::mlip_utils::EllCellOfFunctor<CellsT> > { static inline constexpr bool CudaCompatible = true; };
    template<class CellsT> struct ParallelForFunctorTraits< exaStamp::mlip_utils::EllPackFunctor<CellsT> > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::mlip_utils::EllCapFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::mlip_utils::GatherEllFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::mlip_utils::ScanSumFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::mlip_utils::ScanOffsetFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

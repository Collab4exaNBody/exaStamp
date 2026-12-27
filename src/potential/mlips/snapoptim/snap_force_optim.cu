/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements.  See the NOTICE file
distributed with this work for additional information
regarding copyright ownership.  The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License.  You may obtain a copy of the License at

  http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied.  See the License for the
specific language governing permissions and limitations
under the License.
*/

// snap_force_optim: SNAP forces (and energies, virials) with a staged, GPU-oriented formulation, after the
// optimisation study of Gayatri et al. (arXiv:2011.12875): adjoint refactorisation (Y = dE/dU, no Z or
// dB storage), separate kernels per stage, cooperative computation of each level of the U recursion in block
// shared memory, symmetry-halved Y and dU, force contraction fused with the dU recursion.
// Same physics, inputs and outputs as snap_force_fp64 (linear SNAP, one or several species without chemflag).
//
// Per step:
//   1. pack positions + species of all particles (ghosts included) into one array, zero the accumulators;
//   2. after a neighbor list rebuild only: decode exaNBody's chunk neighbor lists into a transposed fixed-width
//      index list (the neighbor list construction itself is untouched);
//   3. per owned atom: Utot, then Y (bilinear form of Utot with folded coefficients), then the energy if needed;
//   4. per owned atom: forces of all its pairs (u and du recomputed level by level), atomic scatter;
//   5. optional ZBL repulsion (slot zbl), on the same positions, neighbor index list and accumulators
//      (zbl_in_force: computed by the pair list and force kernels of 3. and 4. instead, no ZBL kernel);
//   6. add the accumulated forces / energies / virials into the grid fields.

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>
#include <string>
#include <onika/file_utils.h>
#include <onika/physics/units.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/block_parallel_for.h>

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid_fields.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>

#include <md/snap/snap_params.h>
#include <md/snap/snap_read_lammps.h>
#include <md/snap/snap_config.h>
#include <md/snap/sna.h>

#include <exaStamp/ell_neighbors.h>
#include <exaStamp/particle_species/particle_specie.h>

#include "snap_optim_tables.h"
#include "snap_optim_kernels.h"
#include "snap_optim_zbl.h"
#include "snap_optim_zbl_force.h"

#include <memory>
#include <limits>
#include <onika/cuda/cuda_context.h>
#include <cstring>
#include <cstdlib>
#include <algorithm>
#include <vector>

namespace exaStamp
{
  using namespace exanb;
  using namespace snap_optim;

  // Work arrays are EllBuffer (device memory on GPUs, see the state below). A new allocation is zeroed: by the GPU if
  // kernels use it (no host touch, no page migration), else by the OpenMP threads (pages spread over the NUMA nodes).
  template<class T> static inline void snap_optim_grow( EllBuffer<T> & buf , size_t n , bool on_gpu )
  {
    const size_t nb_alloc = buf.m_nb_alloc;
    buf.reserve( n , on_gpu );
    if( buf.m_nb_alloc == nb_alloc ) return;
    const size_t bytes = buf.capacity() * sizeof(T);
#   ifdef ONIKA_CUDA_VERSION
    if( on_gpu )
    {
      // the kernels run on another stream: wait for the end of the memset before any of them writes the buffer
      ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMSET( buf.data() , 0 , bytes , 0 ) );
      ONIKA_CU_CHECK_ERRORS( ONIKA_CU_STREAM_SYNCHRONIZE( 0 ) );
      return;
    }
#   endif
    static constexpr size_t chunk = size_t(1) << 20;
    uint8_t * const ptr = reinterpret_cast<uint8_t*>( buf.data() );
    const ssize_t nchunks = ( bytes + chunk - 1 ) / chunk;
#   pragma omp parallel for schedule(static)
    for(ssize_t i=0;i<nchunks;i++) std::memset( ptr + i * chunk , 0 , std::min( chunk , bytes - i * chunk ) );
  }

  // timing diagnostic: SNAP_OPTIM_REPEAT=<stage>[,<n>] (pairs, ui, yi, force, zbl) launches the kernel of that stage
  // n times (default 2) at every call, the cost of the stage is the difference with a normal run divided by n-1.
  // Results stay valid for pairs, yi and ui with u_lanes (they overwrite their output); the default U kernel, the
  // force and ZBL kernels accumulate, their repeated runs give wrong forces and energies.
  static inline int snap_optim_stage_repeat( const char* stage )
  {
    static const char* e = std::getenv("SNAP_OPTIM_REPEAT");
    if( e == nullptr ) return 1;
    const size_t n = std::strlen( stage );
    if( std::strncmp( e , stage , n ) != 0 ) return 1;
    if( e[n] == ',' ) return std::max( 1 , std::atoi( e + n + 1 ) );
    return ( e[n] == 0 ) ? 2 : 1;
  }

  // state shared by all snap_force_optim operators of the simulation graph (first iteration, time loop, ...)
  struct SnapOptimState
  {
    SnapExt::SnapConfig config;
    SnapInternal::SNARealT<double> * sna = nullptr; // never deleted, like snap_force_fp64's and snap_init's: SNARealT's destructor aborts
    SnapOptimTables tables;
    double rcut = 0.0;
    bool initialized = false;
    bool variant_logged = false;

    // buffers, indexed by the grid's particle offsets (all particles) or by owned atom number
    // On GPUs these are in device memory (EllBuffer), never read or written directly by the host: managed
    // memory stays in host memory on a discrete GPU without page migration (HSA_XNACK=0), and the kernels then read it
    // through the host-GPU link. EXASTAMP_ELL_MEMORY=managed restores managed memory. Contents are lost when they grow.
    EllBuffer<PackedPosition> pos;
    EllBuffer<Vec3d> force;
    EllBuffer<double> energy;
    EllBuffer<Mat3d> virial;
    EllBuffer<uint32_t> nbh;
    EllBuffer<uint32_t> count;
    EllBuffer<unsigned int> overflow;
    EllBuffer<uint32_t> owned;                   // copy of owned_host
    EllBuffer<size_t> offset;                    // copy of the grid's particle offsets (GPU only), refreshed at rebuild
    EllBuffer<double> y_r;     // Y in RealT: viewed as float by the fp32 variant
    EllBuffer<double> y_i;
    EllBuffer<double> ut_r;    // Utot atom-fastest [u][k] (atom-parallel Y), in RealT
    EllBuffer<double> ut_i;
    EllBuffer<uint32_t> pair_j;
    EllBuffer<double> fgeom;   // force_lane_geom: ForceLaneGeom of each pair
    EllBuffer<double> fxbuf;   // force_lane_buffer: S, X1, X2, X3 of each (pair, group of rows)
    EllBuffer<uint32_t> npair;
    EllBuffer<double> pair_geom;  // u_lane_geom: a, b, sfac*w of each pair
    EllBuffer<double> zbl_e;      // zbl_in_force: ZBL energy of each owned atom from the neighbors outside the pair list
    snap_optim::ZblPairTable zbl_table;  // zbl_in_force: constants of the pairs of types
    EllBuffer<SnapOptimZblPair> zbl_pairs;       // ZBL kernel: [ti*zbl_nspecies+tj], for the parameters below
    SnapOptimZblParams zbl;
    size_t zbl_nspecies = 0;
    std::vector<uint32_t> owned_host;
    const size_t * offset_host = nullptr;        // what offset is a copy of
    size_t offset_n = 0;
    bool on_gpu = false;       // where the buffers are used

    // the operator moved from GPU to CPU or back: buffers of the other kind of memory are dropped
    inline void set_on_gpu( bool yn )
    {
      if( yn == on_gpu ) return;
      pos.release(); force.release(); energy.release(); virial.release(); nbh.release(); count.release(); overflow.release(); owned.release();
      offset.release(); y_r.release(); y_i.release(); ut_r.release(); ut_i.release(); pair_j.release(); npair.release(); zbl_pairs.release();
      fgeom.release(); fxbuf.release(); pair_geom.release(); zbl_e.release();
      zbl_nspecies = 0;
      offset_host = nullptr; offset_n = 0;
      build_id = std::numeric_limits<uint64_t>::max();
      ncells = 0;   // forces a rebuild of the index list
      on_gpu = yn;
    }

    uint64_t build_id = std::numeric_limits<uint64_t>::max();        // GridChunkNeighbors::m_build_id
    uint64_t slot_build_id = std::numeric_limits<uint64_t>::max();   // slot chunk_neighbors_build_id, if connected
    const void * chunk_neighbors = nullptr;
    size_t ncells = 0;
    size_t stride = 0;
    unsigned int width = 0;
  };
  struct SnapOptimCache
  {
    std::shared_ptr<SnapOptimState> m_state;
  };

  template<class T> struct TypeTag { using type = T; };

  template<
      class GridT
    , class RealT = double
    , class EpFieldT = unused_field_id_t
    , class VirialFieldT = unused_field_id_t
    , class = AssertGridHasFields< GridT, field::_fx ,field::_fy ,field::_fz, field::_type >
    >
  class SnapForceOptim : public OperatorNode
  {
    ADD_SLOT( md::SnapParms         , parameters        , INPUT , REQUIRED , DocString{"SNAP parameter and coefficient files: { param: <file>, coef: <file> }"} );
    ADD_SLOT( bool                  , conv_coef_units   , INPUT , false , DocString{"Coefficients are given in internal energy units (no eV conversion)"} );
    ADD_SLOT( double                , rcut_max          , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( bool                  , trigger_thermo_state, INPUT , OPTIONAL );
    ADD_SLOT( uint64_t              , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter (optional): the neighbor index list is rebuilt when it or the neighbor lists' own build counter changes"} );
    ADD_SLOT( GridT                 , grid              , INPUT_OUTPUT );
    ADD_SLOT( Domain                , domain            , INPUT , REQUIRED );
    ADD_SLOT( SnapOptimCache        , snap_optim_cache  , INPUT_OUTPUT , SnapOptimCache{} , DocString{"tables and buffers shared by all snap_force_optim of the graph"} );
    ADD_SLOT( bool                  , y_atom_parallel   , INPUT , OPTIONAL , DocString{"Y with one atom per thread, Utot stored atom-fastest (coalesced, no shared memory). Only with y_atoms_per_block: 0. Default then: true on GPU, false on CPU"} );
    ADD_SLOT( long                  , pairs_per_block   , INPUT , OPTIONAL , DocString{"neighbors processed together by one block in the U and force kernels: 2, 4 or 8 (2J = 8 only; default 8 in fp32; in fp64 2, except 4 on AMD Instinct MI355X, where 4 is measured faster)"} );
    ADD_SLOT( long                  , y_atoms_per_block , INPUT , OPTIONAL , DocString{"U per (atom, group of neighbors) accumulated atomically, then Y for 2, 3, 4 or 8 (fp32 only) atoms per block with their Utot in shared memory, term program read once per block (0: off, then y_atom_parallel applies). Default on GPU: 2 in fp64, 4 in fp32; 0 on CPU"} );
    ADD_SLOT( long                  , force_block_size  , INPUT , OPTIONAL , DocString{"GPU threads per block of the force kernel: 64 or 128 (default 64)"} );
    ADD_SLOT( bool                  , force_rows        , INPUT , OPTIONAL , DocString{"GPU force kernel row by row: 2J+1 lanes per neighbor, previous row exchanged between lanes by shuffles (no u/du shared memory), as many neighbors per warp as fit. Default: false (slower on MI250X in fp64; ignored on CPU)"} );
    ADD_SLOT( SnapOptimZblParams    , zbl               , INPUT , OPTIONAL , DocString{"adds the ZBL repulsion between all species, switched off between r1 and rc: { r1: 4.0 ang, rc: 4.8 ang }. Replaces zbl_multi_force (do not use both). Default: no ZBL"} );
    ADD_SLOT( ParticleSpecies       , species           , INPUT , OPTIONAL , DocString{"atomic numbers, needed with zbl only"} );
    ADD_SLOT( bool                  , zbl_in_force      , INPUT , OPTIONAL , DocString{"With zbl and force_lane_block (at most 2 particle types): no ZBL kernel. The ZBL term of each pair of the SNAP pair list is computed by the force kernel, which reads the geometry of the pair anyway, by the threads of its shortest group of rows, with the constants of the pair of types (screening lengths, switching polynomial) taken from a table instead of recomputed for every pair; the neighbors inside the ZBL cutoff but outside the SNAP cutoff are taken by the pair list kernel. Same formulas; forces and energies equal to the ZBL kernel up to roundoff. The virial of the ZBL term is computed too (same formula as the ZBL kernel). Not tested: 2 particle types, virial field, triclinic cell. Default: false"} );
    ADD_SLOT( bool                  , y_shared_products , INPUT , OPTIONAL , DocString{"Y with y_atoms_per_block: each product Utot[u1]*Utot[u2] computed once and added to all its targets (2J=8: 14637 products for 31902 terms). Default: false"} );
    ADD_SLOT( long                  , y_shared_slots    , INPUT , OPTIONAL , DocString{"products per chunk of the y_shared_products program, read when the tables are built. Default: 32"} );
    ADD_SLOT( bool                  , y_shared_spread   , INPUT , OPTIONAL , DocString{"order of the y_shared_products program, read when the tables are built. true: fewer threads of a warp meet in the same bank or on the same element of the shared memory (order made for NVIDIA GPUs, warps of 32 threads). false: increasing order. Same energies within rounding. Default: true"} );
    ADD_SLOT( long                  , y_block_size      , INPUT , OPTIONAL , DocString{"GPU threads per block of the y_atoms_per_block kernel. Default: 128"} );
    ADD_SLOT( long                  , u_columns         , INPUT , OPTIONAL , DocString{"U with y_atoms_per_block: one thread per (neighbor, column), rows of the recursion in registers, no barrier; value = neighbors per block: 6, 12 (one wavefront of 64 on AMD) or 24. Default: 0 (level by level in shared memory, pairs_per_block neighbors per block)"} );
    ADD_SLOT( bool                  , force_adjoint     , INPUT , OPTIONAL , DocString{"force kernel by reverse differentiation of the U recursion (u forward, adjoints backward, no du): about a third of the arithmetic of the forward-mode kernel, forces equal to roundoff. Default: false. Ignored with force_rows or split_directions"} );
    ADD_SLOT( bool                  , u_lanes           , INPUT , OPTIONAL , DocString{"U kernel (with y_atoms_per_block, 2J = 8): one GPU thread per (atom, group of rows of the recursion) looping over the neighbors of the atom, rows and sums in registers, no shared memory, barrier or atomic. Same pair list and same U sums as the default kernel (one block per atom and group of neighbors), other summation order. Default: false"} );
    ADD_SLOT( bool                  , u_lane_geom       , INPUT , OPTIONAL , DocString{"With u_lanes: the pair list kernel stores a, b and the weighted switching function of each pair (40 bytes per pair of device memory) and the U threads read them instead of recomputing the pair geometry in each group of rows. Same values, same U sums. Default: false"} );
    ADD_SLOT( bool                  , force_lanes       , INPUT , OPTIONAL , DocString{"force kernel (2J = 8) with the thread layout of u_lanes: one GPU thread per (atom, group of rows of the recursion) looping over the neighbors of the atom, rows of u in registers and contracted with Y as they are computed, the derivative of a row taken from the row itself (no du, no adjoint, no shared memory, no barrier). Forces equal to the other kernels up to roundoff. Default: false. Ignored with force_rows or split_directions"} );
    ADD_SLOT( bool                  , force_lane_geom   , INPUT , OPTIONAL , DocString{"With force_lanes: the geometry of each pair (a, b and 3 force coefficients) is computed once per step by a kernel of its own and read by the 6 threads of the atom, instead of computed by each of them (64 bytes per pair of device memory). Default: false"} );
    ADD_SLOT( bool                  , force_lane_block  , INPUT , OPTIONAL , DocString{"With force_lanes and force_lane_geom (GPU, fp64; takes precedence over force_lane_buffer): the 7 groups of rows of 64 atoms in one block, one group per wave; the 4 sums of a pair go through shared memory and the force of the pair is built once in the same kernel (3 atomic additions per pair, no work array). Default: false"} );
    ADD_SLOT( bool                  , force_lane_buffer , INPUT , OPTIONAL , DocString{"With force_lanes and force_lane_geom (fp64): the threads store the 4 sums of their group of rows per pair, and a second kernel (one thread per atom) adds the groups and builds the force of the pair once: 3 atomic additions per pair instead of 3 per (pair, group). 224 bytes per pair of device memory. Default: false"} );
    ADD_SLOT( long                  , y_term_batch      , INPUT , OPTIONAL , DocString{"Y kernel (y_atoms_per_block): number of terms whose indices and coefficients are loaded before they are used (4, 8, 16 or 32); same operations in the same order, Y identical. 0: term by term. Default: 0"} );
    ADD_SLOT( bool                  , split_directions  , INPUT , OPTIONAL , DocString{"force kernel: one block per direction (less shared memory per block, u recomputed 3 times). Default: false"} );

    static inline constexpr bool has_energy_field = GridHasField<GridT,EpFieldT>::value;
    static inline constexpr bool has_virial_field = GridHasField<GridT,VirialFieldT>::value;

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(
SNAP forces, energies and virials, staged GPU-oriented implementation (same parameters, inputs and results as
snap_force_fp64). snap_force_optim_fp32 computes the U/Y recursions and contractions in single precision
(geometry and force accumulation in double), like snap_force_fp32. Supported: linear SNAP (quadraticflag 0), 2J = 2, 4, 6 or 8, one or several species without
chemflag, no inner switching function. Forces on ghost particles are accumulated (symmetric scheme): use it
with config_update_symmetric_forces.msp, like snap_force_fp64.

Usage example:

compute_force:
  - snap_force_optim:
      parameters: { param: "W.snapparam", coef: "W.snapcoeff" }
      zbl: { r1: 4.0 ang, rc: 4.8 ang }

zbl (optional) adds the ZBL repulsion of zbl_multi_force, with the same r1 and rc for all species pairs, in double
precision. It uses the positions and neighbor list already prepared for SNAP, so it is cheaper than a separate
zbl_multi_force operator, which must then be removed from compute_force (otherwise ZBL is counted twice). Keep
zbl_multi_force if the species pairs need different r1 or rc.
With zbl_in_force: true (needs force_lane_block) the ZBL term is computed by the force kernel and the ZBL kernel
is not launched. Not tested with zbl_in_force: 2 particle types, virial field, triclinic cell.
)EOF";
    }

    inline void execute () override final
    {
      using onika::parallel::block_parallel_for;
      using onika::parallel::ParallelExecutionSpace;
      if( snap_optim_cache->m_state == nullptr ) snap_optim_cache->m_state = std::make_shared<SnapOptimState>();
      SnapOptimState & st = * snap_optim_cache->m_state;
      if( ! st.initialized ) initialize( st );

      *rcut_max = std::max( *rcut_max , st.rcut );
      const bool with_zbl = zbl.has_value();
      if( with_zbl )
      {
        if( ! species.has_value() ) fatal_error() << "snap_force_optim: zbl needs the species" << std::endl;
        *rcut_max = std::max( *rcut_max , zbl->rc );   // one neighbor list for both, each kernel keeps the pairs inside its cutoff
      }
      const size_t ncells = grid->number_of_cells();
      if( ncells == 0 ) return;
      assert( chunk_neighbors->number_of_cells() == ncells );

      auto * pec = parallel_execution_context("pack");
      const bool on_gpu = pec->has_gpu_context() && pec->m_cuda_ctx->has_devices();   // read before pec is consumed by block_parallel_for
      st.set_on_gpu( on_gpu );
      const SnapOptimTablesView tables_view = st.tables.kernel_view( on_gpu );
      auto grow = [on_gpu]( auto & buf , size_t n ) { snap_optim_grow( buf , n , on_gpu ); };

      // neighbor list rebuilds: the lists' own build counter (GridChunkNeighbors::m_build_id) and, if connected, the
      // counter of the operator chunk_neighbors_build_counter; a change of either rebuilds the index list
      const uint64_t build_id = chunk_neighbors->m_build_id;
      const uint64_t slot_build_id = chunk_neighbors_build_id.has_value() ? *chunk_neighbors_build_id : 0;
      const bool rebuild = ( build_id != st.build_id ) || ( slot_build_id != st.slot_build_id ) || ( ncells != st.ncells )
                        || ( st.chunk_neighbors != static_cast<const void*>( chunk_neighbors.operator->() ) );
      if( rebuild ) grid->rebuild_particle_offsets();
      const size_t nall = grid->number_of_particles();
      const size_t * const host_offset = grid->cell_particle_offset_data();
      const IJK dims = grid->dimension();
      const ssize_t gl = grid->ghost_layers();
      using CellsT = decltype(grid->cells());

      bool eflag = false;
      if constexpr ( has_energy_field ) { if( trigger_thermo_state.has_value() ) eflag = *trigger_thermo_state; }

      if( on_gpu ) grid->check_cells_are_gpu_addressable();
      // the pack, neighbor index and unpack kernels get device memory addresses of the particle arrays when they
      // run on the device and the arrays have a device counterpart (onika device mirror), host addresses otherwise
      using PackFunctorT = SnapOptimPackFunctor<CellsT,Mat3d>;
      using EllBuildFunctorT = SnapOptimEllBuildFunctor<CellsT>;
      using UnpackFunctorT = SnapOptimUnpackFunctor<CellsT,EpFieldT,VirialFieldT,has_energy_field,has_virial_field>;
      const bool device_cells = on_gpu && onika::parallel::functor_gpu_support_v<PackFunctorT>
                             && onika::parallel::functor_gpu_support_v<EllBuildFunctorT> && onika::parallel::functor_gpu_support_v<UnpackFunctorT>;
      CellsT cells = grid->kernel_cells( device_cells );
      // particle offsets for the kernels: on the GPU a copy in an EllBuffer (the grid's array is managed memory, host
      // resident on a discrete GPU), made when the neighbor lists are rebuilt
      const size_t * offset = host_offset;
      if( on_gpu )
      {
        if( rebuild || st.offset_host != host_offset || st.offset_n != ncells + 1 )
        {
          grow( st.offset , ncells + 1 );
          copy_to_buffer( st.offset , host_offset , ncells + 1 );
          st.offset_host = host_offset;
          st.offset_n = ncells + 1;
        }
        offset = st.offset.data();
      }
      // device model (first device), for the device dependent default of pairs_per_block
      const bool dev_mi355x = on_gpu && std::strstr( pec->m_cuda_ctx->m_devices[0].m_deviceProp.name , "MI355X" ) != nullptr;

      grow( st.pos , nall );
      grow( st.force , nall );
      if( eflag ) grow( st.energy , nall );
      if constexpr ( has_virial_field ) grow( st.virial , nall );

      ParallelExecutionSpace<3> all_cells = { {0,0,0} , {dims.i,dims.j,dims.k} };
      ParallelExecutionSpace<3> inner_cells = { {gl,gl,gl} , {dims.i-gl,dims.j-gl,dims.k-gl} };

      // 1. positions + species, zeroed accumulators
      block_parallel_for( all_cells, SnapOptimPackFunctor<CellsT,Mat3d>{ cells, offset, dims, st.pos.data(), st.force.data()
                                                                      , eflag ? st.energy.data() : nullptr
                                                                      , has_virial_field ? st.virial.data() : nullptr }, pec );

      // 2. neighbor index list and owned atom list, after a neighbor list rebuild
      if( rebuild )
      {
        st.width = chunk_neighbors->m_max_neighbors;
        if( st.width > 256 ) fatal_error() << "snap_force_optim: "<<st.width<<" neighbors max, at most 256 supported" << std::endl;
        st.stride = nall;
        grow( st.nbh , st.stride * size_t(st.width) );
        grow( st.count , st.stride );
        grow( st.overflow , 1 );
        unsigned int overflow = 0;
        copy_to_buffer( st.overflow , & overflow , 1 );
        block_parallel_for( inner_cells, SnapOptimEllBuildFunctor<CellsT>{ cells, offset, chunk_neighbors->m_cell_stream.data(), dims
                                                                        , st.nbh.data(), st.count.data(), st.stride, st.width, st.overflow.data() }
                          , parallel_execution_context("nbh_build") );
        copy_from_buffer( & overflow , st.overflow , 1 );
        if( overflow != 0 ) fatal_error() << "snap_force_optim: "<<overflow<<" particles have more than "<<st.width<<" neighbors" << std::endl;

        st.owned_host.clear();
        for(ssize_t k=gl;k<dims.k-gl;k++) for(ssize_t j=gl;j<dims.j-gl;j++) for(ssize_t i=gl;i<dims.i-gl;i++)
        {
          const size_t cell = grid_ijk_to_index( dims , IJK{i,j,k} );
          const size_t n = grid->cell_number_of_particles( cell );   // host side particle count
          for(size_t p=0;p<n;p++) st.owned_host.push_back( host_offset[cell] + p );
        }
        grow( st.owned , st.owned_host.size() );
        copy_to_buffer( st.owned , st.owned_host.data() , st.owned_host.size() );
        st.build_id = build_id;
        st.slot_build_id = slot_build_id;
        st.chunk_neighbors = chunk_neighbors.operator->();
        st.ncells = ncells;
        ldbg << "snap_force_optim: neighbor index list rebuilt, "<<st.owned_host.size()<<" owned atoms, "<<nall<<" particles x "<<st.width<<" neighbors max" << std::endl;
      }
      const size_t nowned = st.owned_host.size();
      if( nowned == 0 ) return;
      const uint32_t * const owned = st.owned.data();

      const double conv = ( ! *conv_coef_units ) ? ONIKA_CONST_QUANTITY( 1. * eV ).convert() : 1.0;
      const bool xform = ! domain->xform_is_identity();
      const LinearXForm lx = xform ? LinearXForm{ domain->xform() } : LinearXForm{};

      // force kernel variant: 3 directions per block by default (MI250X fp64 and NVIDIA fp32 sweeps, 2026-12-03)
      const bool split = split_directions.has_value() ? *split_directions : false;
      // row-by-row force kernel: off by default (MI250X fp64 64K: 91-98 vs 57.5 ms per call, 2026-12-03)
      const bool rows = on_gpu && ( force_rows.has_value() ? *force_rows : false );
      const bool flanes = ! rows && ! split && ( force_lanes.has_value() ? *force_lanes : false );
      if( flanes && st.tables.twoj != 8 ) fatal_error() << "snap_force_optim: force_lanes needs twojmax = 8" << std::endl;
      if( flanes && ! snap_optim::ulane_tables_match( st.tables ) ) fatal_error() << "snap_force_optim: force_lanes: compile time coefficients differ from the tables" << std::endl;
      const bool flgeom = flanes && ( force_lane_geom.has_value() ? *force_lane_geom : false );
      const bool flbuf = flgeom && std::is_same_v<RealT,double> && ( force_lane_buffer.has_value() ? *force_lane_buffer : false );
      const bool flblock = flgeom && on_gpu && std::is_same_v<RealT,double> && ( force_lane_block.has_value() ? *force_lane_block : false );
      const long ybatch = y_term_batch.has_value() ? *y_term_batch : 0;
      if( ybatch != 0 && ybatch != 4 && ybatch != 8 && ybatch != 16 && ybatch != 32 ) fatal_error() << "snap_force_optim: y_term_batch must be 0, 4, 8, 16 or 32" << std::endl;
      const bool adjoint = ! rows && ! split && ! flanes && ( force_adjoint.has_value() ? *force_adjoint : false );
      // GPU default from the MI250X fp64 sweep (2 atoms: half the shared memory, 58.3 vs 61.0 ms) and the fp32 laptop sweep (4)
      const long ymulti = y_atoms_per_block.has_value() ? *y_atoms_per_block : ( on_gpu ? ( sizeof(RealT) == 8 ? 2 : 4 ) : 0 );
      if( ymulti != 0 && ymulti != 2 && ymulti != 3 && ymulti != 4 && ymulti != 8 ) fatal_error() << "snap_force_optim: y_atoms_per_block must be 0, 2, 3, 4 or 8" << std::endl;
      const bool yatom = ( ymulti == 0 ) && ( y_atom_parallel.has_value() ? *y_atom_parallel : on_gpu );
      const bool ut_global = yatom || ymulti != 0;   // U and Y in separate kernels
      // neighbors per block, fp64 and 2J = 8: 4 on MI355X (SNAP kernels 15% faster than with 2, same results in all
      // printed digits, Lux 2026-12-21). Not a global default: 4 is slower than 2 on MI300A (Tuolumne), and 2 is the
      // MI250X choice. Other devices keep PairsPerBlock; pairs_per_block overrides everywhere.
      const int gpairs_default = ( dev_mi355x && sizeof(RealT) == 8 && st.tables.twoj == 8 ) ? 4 : PairsPerBlock<RealT>::value;
      const int gpairs = pairs_per_block.has_value() ? int(*pairs_per_block) : gpairs_default;
      if( gpairs != 2 && gpairs != 4 && gpairs != 8 ) fatal_error() << "snap_force_optim: pairs_per_block must be 2, 4 or 8" << std::endl;
      if( gpairs != PairsPerBlock<RealT>::value && st.tables.twoj != 8 ) fatal_error() << "snap_force_optim: pairs_per_block is only selectable with twojmax = 8" << std::endl;
      // U per (atom, group of rows) instead of per (atom, group of neighbors)
      const bool ulanes = u_lanes.has_value() ? *u_lanes : false;
      const bool ulane_geom = ulanes && u_lane_geom.has_value() && *u_lane_geom;
      if( ulanes && ( ymulti == 0 || st.tables.twoj != 8 ) ) fatal_error() << "snap_force_optim: u_lanes needs y_atoms_per_block (2, 3 or 4) and twojmax = 8" << std::endl;
      if( ulanes && u_columns.has_value() && *u_columns != 0 ) fatal_error() << "snap_force_optim: u_lanes and u_columns are exclusive" << std::endl;
      if( ulanes && ! snap_optim::ulane_tables_match( st.tables ) ) fatal_error() << "snap_force_optim: u_lanes: compile time coefficients differ from the tables" << std::endl;
      // ZBL term computed by the force kernel
      const bool zbl_force = zbl_in_force.has_value() && *zbl_in_force;
      if( zbl_force )
      {
        if( ! with_zbl ) fatal_error() << "snap_force_optim: zbl_in_force needs zbl" << std::endl;
        if( ! flblock || ymulti == 0 ) fatal_error() << "snap_force_optim: zbl_in_force needs the force kernel of force_lane_block (GPU, fp64, y_atoms_per_block, force_lanes, force_lane_geom, force_lane_block)" << std::endl;
        if( species->size() > size_t(snap_optim::ZblPairTableTypes) ) fatal_error() << "snap_force_optim: zbl_in_force supports at most "<<snap_optim::ZblPairTableTypes<<" particle types, found "<<species->size() << std::endl;
        if( ! st.zbl_table.on || st.zbl_table.r1 != zbl->r1 || st.zbl_table.rc != zbl->rc || st.zbl_table.ntypes != int( species->size() ) )
        {
          // same constants as zbl_multi_force: functions of pair_potentials/zbl/potential.h
          unsigned int z[snap_optim::ZblPairTableTypes] = {};
          for(size_t s=0;s<species->size();s++)
          {
            if( species->at(s).m_z == 0 ) fatal_error() << "snap_force_optim: zbl needs the atomic number z of species " << species->at(s).name() << std::endl;
            z[s] = static_cast<unsigned int>( species->at(s).m_z );
          }
          ZBLParms zp = {};
          zp.r1 = zbl->r1;
          zp.rc = zbl->rc;
          st.zbl_table = snap_optim::zbl_pair_table( zp , z , int( species->size() ) , 1e-4 * onika::physics::elementaryCharge / onika::physics::atomicMass );
        }
      }
      if( ! st.variant_logged )
      {
        if( zbl_force ) lout << "snap_force_optim: ZBL term computed by the force kernel, no ZBL kernel (zbl_in_force: true)" << std::endl;
        if( std::getenv("SNAP_OPTIM_REPEAT") != nullptr ) lout << "snap_force_optim: SNAP_OPTIM_REPEAT=" << std::getenv("SNAP_OPTIM_REPEAT") << " (timing diagnostic, results may be wrong)" << std::endl;
        if( ulanes ) lout << "snap_force_optim: U one thread per (atom, group of rows) (u_lanes: true), 7 groups" << ( ulane_geom ? ", pair geometry stored by the pair list kernel (u_lane_geom: true)" : "" ) << std::endl;
        lout << "snap_force_optim: Y " << ( ymulti ? "several atoms per block (y_atoms_per_block: "+std::to_string(ymulti)+")" : yatom ? std::string("one atom per thread (y_atom_parallel: true)") : std::string("one atom per block (y_atom_parallel: false)") )
             << ", " << gpairs << " neighbors per block, force kernel " << ( rows ? "row by row (force_rows: true), "+std::to_string( ( force_block_size.has_value() ? *force_block_size : 64 ) / snap_optim::RowWarpSize * ( snap_optim::RowWarpSize / ( st.tables.twoj + 1 ) ) )+" neighbors per block" : split ? std::string("one direction per block (split_directions: true)") : flanes ? std::string( flgeom ? "one thread per (atom, group of rows), pair geometry stored (force_lanes: true, force_lane_geom: true)" : "one thread per (atom, group of rows) (force_lanes: true)" ) : adjoint ? std::string("adjoint, 3 directions per block (force_adjoint: true)") : std::string("3 directions per block (split_directions: false)") )
             << ", " << ( with_zbl ? "with ZBL, " : "" ) << ( on_gpu ? "GPU" : "CPU" ) << std::endl;
        if( flblock ) lout << "snap_force_optim: the 7 groups of rows of 64 atoms in one block, force of each pair built once (force_lane_block: true)" << std::endl;
        if( flbuf && ! flblock ) lout << "snap_force_optim: force of each pair built once from the sums of its groups of rows (force_lane_buffer: true)" << std::endl;
        if( ymulti != 0 && ybatch != 0 ) lout << "snap_force_optim: Y terms loaded "<<ybatch<<" at a time (y_term_batch: "<<ybatch<<")" << std::endl;
        lout << "snap_force_optim: Y program "<<st.tables.view.n_yterms<<" terms, "<<st.tables.view.n_yrows<<" rows, "<<st.tables.view.n_ygroups<<" groups" << std::endl;
        st.variant_logged = true;
      }

      // 3. + 4. per-atom kernels, one block (one wavefront) per owned atom
      onika::parallel::BlockParallelForOptions opts = {};
      opts.max_block_size = 64;
      const long fbs = force_block_size.has_value() ? *force_block_size : 64;
      if( fbs != 64 && fbs != 128 ) fatal_error() << "snap_force_optim: force_block_size must be 64 or 128" << std::endl;
      onika::parallel::BlockParallelForOptions force_opts = {};
      force_opts.max_block_size = fbs;
      if( on_gpu && onika::parallel::ParallelExecutionContext::gpu_block_size() < 64 )
        fatal_error() << "snap_force_optim: needs GPU blocks of at least 64 threads (onika gpu_block_size)" << std::endl;
      if( rows && onika::parallel::ParallelExecutionContext::gpu_block_size() < fbs )
        fatal_error() << "snap_force_optim: force_rows needs GPU blocks of force_block_size ("<<fbs<<") threads (onika gpu_block_size)" << std::endl;
      ParallelExecutionSpace<1> atoms = { {0} , {ssize_t(nowned)} };
      auto run_kernels = [&]( auto twoj_c , auto xform_c , auto g_c )
      {
        constexpr int TwoJ = decltype(twoj_c)::value;
        constexpr bool HasXForm = decltype(xform_c)::value;
        constexpr int GP = decltype(g_c)::value;
        constexpr int NH = half_size(TwoJ);
        grow( st.y_r , nowned * NH );
        grow( st.y_i , nowned * NH );
        grow( st.pair_j , nowned * st.width );
        grow( st.npair , nowned );
        if( ulane_geom ) grow( st.pair_geom , nowned * st.width * 5 );
        double * pair_geom = ulane_geom ? st.pair_geom.data() : nullptr;
        RealT * y_r = reinterpret_cast<RealT*>( st.y_r.data() );
        RealT * y_i = reinterpret_cast<RealT*>( st.y_i.data() );
        constexpr int NU = utot_size(TwoJ);
        const size_t ut_stride = ( ( nowned + YAtomLanes - 1 ) / YAtomLanes ) * YAtomLanes;
        RealT * ut_r = nullptr , * ut_i = nullptr;
        Cplx<RealT> * uh = nullptr;
        if( ymulti != 0 )
        {
          grow( st.ut_r , ( nowned * NH * sizeof(Cplx<RealT>) + sizeof(double) - 1 ) / sizeof(double) );
          uh = reinterpret_cast< Cplx<RealT>* >( st.ut_r.data() );
        }
        else if( ut_global )
        {
          grow( st.ut_r , NU * ut_stride );
          grow( st.ut_i , NU * ut_stride );
          ut_r = reinterpret_cast<RealT*>( st.ut_r.data() );
          ut_i = reinterpret_cast<RealT*>( st.ut_i.data() );
        }
        if( ymulti != 0 )
        {
          // pair list, then U per (atom, group of GP neighbors) accumulated atomically on half elements
          // force_lane_geom with u_lane_geom: the pair list kernel stores the geometry of the force kernel too
          const bool fgeom_pairs = flgeom && ulane_geom;
          if( zbl_force )
          {
            if( eflag ) grow( st.zbl_e , nowned );
            if( fgeom_pairs ) grow( st.fgeom , nowned * st.width * 8 );
            SnapOptimPairListZblFunctor<RealT,TwoJ,HasXForm,has_virial_field> pf = { tables_view, owned, st.pos.data(), st.nbh.data(), st.count.data(), st.stride, lx
                                                                      , st.pair_j.data(), st.npair.data(), st.width, ulanes ? nullptr : uh , pair_geom };
            pf.m_fgeom = fgeom_pairs ? reinterpret_cast< snap_optim::ForceLaneGeom * >( st.fgeom.data() ) : nullptr;
            pf.m_zbl = st.zbl_table;
            pf.m_force = st.force.data();
            pf.m_zbl_e = eflag ? st.zbl_e.data() : nullptr;
            pf.m_virial = has_virial_field ? st.virial.data() : nullptr;
            block_parallel_for( atoms, pf, parallel_execution_context("pairs"), opts );   // not repeated: it adds forces
          }
          else if( fgeom_pairs )
          {
            grow( st.fgeom , nowned * st.width * 8 );
            for(int rep_=snap_optim_stage_repeat("pairs");rep_>0;rep_--) block_parallel_for( atoms, SnapOptimPairListFunctor<RealT,TwoJ,HasXForm,true>{ tables_view, owned, st.pos.data(), st.nbh.data(), st.count.data(), st.stride, lx
                                                                      , st.pair_j.data(), st.npair.data(), st.width, ulanes ? nullptr : uh , pair_geom
                                                                      , reinterpret_cast< snap_optim::ForceLaneGeom * >( st.fgeom.data() ) }
                            , parallel_execution_context("pairs"), opts );
          }
          else
          for(int rep_=snap_optim_stage_repeat("pairs");rep_>0;rep_--) block_parallel_for( atoms, SnapOptimPairListFunctor<RealT,TwoJ,HasXForm>{ tables_view, owned, st.pos.data(), st.nbh.data(), st.count.data(), st.stride, lx
                                                                      , st.pair_j.data(), st.npair.data(), st.width, ulanes ? nullptr : uh , pair_geom }
                            , parallel_execution_context("pairs"), opts );
          const long ucol = u_columns.has_value() ? *u_columns : 0;
          auto run_ucol = [&]( auto ug_c )
          {
            constexpr int UG = decltype(ug_c)::value;
            constexpr int UCols = TwoJ / 2 + 1;
            using UCol = SnapOptimUColFunctor<RealT,TwoJ,HasXForm,UG>;
            if constexpr ( UCol::FitsInShared )
            {
              onika::parallel::BlockParallelForOptions uopts = {};
              uopts.max_block_size = ( ( UG * UCols + 63 ) / 64 ) * 64;
              ParallelExecutionSpace<1> ugroups = { {0} , {ssize_t( nowned * UCol::groups(st.width) )} };
              for(int rep_=snap_optim_stage_repeat("ui");rep_>0;rep_--) block_parallel_for( ugroups, UCol{ tables_view, owned, st.pos.data(), st.pair_j.data(), st.npair.data(), st.width, lx, uh }
                                , parallel_execution_context("ui"), uopts );
            }
            else fatal_error() << "snap_force_optim: u_columns: "<<UG<<" needs too much shared memory on this GPU, use 6 or 12" << std::endl;
          };
          if( ulanes )
          {
            if constexpr ( TwoJ == 8 )
            {
              const int lanes = on_gpu ? 64 : 1;
              auto launch_ulane = [&]( auto geom_tag )   // one kernel per variant: a run time test in the pair loop costs 0.2 ms
              {
                using ULane = SnapOptimULaneFunctor<RealT,TwoJ,HasXForm,decltype(geom_tag)::value>;
                ParallelExecutionSpace<1> ublocks = { {0} , { ULane::blocks( nowned , lanes ) } };
                for(int rep_=snap_optim_stage_repeat("ui");rep_>0;rep_--) block_parallel_for( ublocks, ULane{ tables_view, owned, st.pos.data(), st.pair_j.data(), st.npair.data(), st.width, lx, uh, lanes, nowned, pair_geom }
                                  , parallel_execution_context("ui"), opts );
              };
              if( ulane_geom ) launch_ulane( std::true_type{} );
              else             launch_ulane( std::false_type{} );
            }
          }
          else if( ucol == 0 )
          {
            using UGroup = SnapOptimUGroupFunctor<RealT,TwoJ,HasXForm,GP>;
            ParallelExecutionSpace<1> ugroups = { {0} , {ssize_t( nowned * UGroup::groups(st.width) )} };
            for(int rep_=snap_optim_stage_repeat("ui");rep_>0;rep_--) block_parallel_for( ugroups, UGroup{ tables_view, owned, st.pos.data(), st.pair_j.data(), st.npair.data(), st.width, lx, uh }
                              , parallel_execution_context("ui"), opts );
          }
          else if( ucol == 6 )  run_ucol( std::integral_constant<int,6>{} );
          else if( ucol == 12 ) run_ucol( std::integral_constant<int,12>{} );
          else if( ucol == 24 ) run_ucol( std::integral_constant<int,24>{} );
          else fatal_error() << "snap_force_optim: u_columns must be 0, 6, 12 or 24" << std::endl;
        }
        else
        {
          block_parallel_for( atoms, SnapOptimUiYiFunctor<RealT,TwoJ,HasXForm,GP>{ tables_view, owned, st.pos.data(), st.nbh.data(), st.count.data(), st.stride, lx
                                                                      , y_r, y_i, eflag ? st.energy.data() : nullptr , conv
                                                                      , st.pair_j.data(), st.npair.data(), st.width, ut_r, ut_i, ut_stride }
                            , parallel_execution_context( ut_global ? "ui" : "ui_yi" ), opts );
        }
        auto run_ymulti_nb = [&]( auto a_c , auto nb_c , auto shared_c )
        {
          constexpr int A = decltype(a_c)::value;
          constexpr int NB = decltype(nb_c)::value;
          onika::parallel::BlockParallelForOptions yopts = {};
          yopts.max_block_size = y_block_size.has_value() ? *y_block_size : 128;
          ParallelExecutionSpace<1> yblocks = { {0} , {ssize_t( ( nowned + A - 1 ) / A )} };
          for(int rep_=snap_optim_stage_repeat("yi");rep_>0;rep_--) block_parallel_for( yblocks, SnapOptimYMultiFunctor<RealT,TwoJ,A,NB,decltype(shared_c)::value>{ tables_view, owned, st.pos.data(), uh, nowned
                                                                      , y_r, y_i, eflag ? st.energy.data() : nullptr , conv }
                            , parallel_execution_context("yi"), yopts );
        };
        // y_term_batch selects the kernel instance (the shared-product program has no batched loads)
        auto run_ymulti = [&]( auto a_c )
        {
          if( y_shared_products.has_value() && *y_shared_products ) run_ymulti_nb( a_c , std::integral_constant<int,0>{} , std::true_type{} );
          else if( ybatch == 0 )  run_ymulti_nb( a_c , std::integral_constant<int,0>{} , std::false_type{} );
          else if( ybatch == 4 )  run_ymulti_nb( a_c , std::integral_constant<int,4>{} , std::false_type{} );
          else if( ybatch == 8 )  run_ymulti_nb( a_c , std::integral_constant<int,8>{} , std::false_type{} );
          else if( ybatch == 16 ) run_ymulti_nb( a_c , std::integral_constant<int,16>{} , std::false_type{} );
          else                    run_ymulti_nb( a_c , std::integral_constant<int,32>{} , std::false_type{} );
        };
        if( ymulti == 2 ) run_ymulti( std::integral_constant<int,2>{} );
        if( ymulti == 3 ) run_ymulti( std::integral_constant<int,3>{} );
        if( ymulti == 4 ) run_ymulti( std::integral_constant<int,4>{} );
        if constexpr ( sizeof(RealT) == 4 ) { if( ymulti == 8 ) run_ymulti( std::integral_constant<int,8>{} ); }   // fp64: shared memory too large
        else { if( ymulti == 8 ) fatal_error() << "snap_force_optim: y_atoms_per_block: 8 is fp32 only (fp64: 4)" << std::endl; }
        if( yatom )
        {
          ParallelExecutionSpace<1> yblocks = { {0} , {ssize_t( ( ut_stride / YAtomLanes ) * st.tables.view.n_ygroups )} };
          for(int rep_=snap_optim_stage_repeat("yi");rep_>0;rep_--) block_parallel_for( yblocks, SnapOptimYAtomFunctor<RealT,TwoJ>{ tables_view, owned, st.pos.data(), ut_r, ut_i, ut_stride, nowned
                                                                      , y_r, y_i, eflag ? st.energy.data() : nullptr , conv }
                            , parallel_execution_context("yi"), opts );
        }
        auto run_force = [&]( auto functor_c )
        {
          using ForceFunctor = typename decltype(functor_c)::type;
          ParallelExecutionSpace<1> pairs = { {0} , {ssize_t(nowned * ForceFunctor::blocks_per_atom(st.width))} };
          for(int rep_=snap_optim_stage_repeat("force");rep_>0;rep_--) block_parallel_for( pairs, ForceFunctor{ tables_view, owned, st.pos.data(), st.pair_j.data(), st.npair.data(), st.width, lx
                                                                      , y_r, y_i, st.force.data(), has_virial_field ? st.virial.data() : nullptr , conv }
                            , parallel_execution_context("force"), force_opts );
        };
        if( rows )
        {
          {
            if( fbs == 64 )  run_force( TypeTag< SnapOptimForceRowFunctor<RealT,TwoJ,HasXForm,has_virial_field,64> >{} );
            if( fbs == 128 ) run_force( TypeTag< SnapOptimForceRowFunctor<RealT,TwoJ,HasXForm,has_virial_field,128> >{} );
          }
        }
        else if( split ) run_force( TypeTag< SnapOptimForceFunctor<RealT,TwoJ,HasXForm,has_virial_field,GP> >{} );
        else if( flanes )
        {
          if constexpr ( TwoJ == 8 )
          {
            using FLane = SnapOptimForceLaneFunctor<RealT,TwoJ,HasXForm,has_virial_field>;
            const int lanes = on_gpu ? 64 : 1;
            ParallelExecutionSpace<1> fblocks = { {0} , { FLane::blocks( nowned , lanes ) } };
            const snap_optim::ForceLaneGeom * fgeom = nullptr;
            if( flgeom )
            {
              static_assert( sizeof(snap_optim::ForceLaneGeom) == 8 * sizeof(double) );
              grow( st.fgeom , nowned * st.width * 8 );
              fgeom = reinterpret_cast< const snap_optim::ForceLaneGeom * >( st.fgeom.data() );
              if( ! ( flgeom && ulane_geom ) )   // else stored by the pair list kernel
              block_parallel_for( atoms, snap_optim::SnapOptimForceLaneGeomFunctor<RealT,TwoJ,HasXForm>{ tables_view, owned, st.pos.data(), st.pair_j.data(), st.npair.data(), st.width, lx
                                                                        , reinterpret_cast< snap_optim::ForceLaneGeom * >( st.fgeom.data() ) }
                                , parallel_execution_context("force"), opts );
            }
            if( flblock )
            {
              // launched from snap_force_optim_block.cu (blocks of 7 x 64 threads)
              if constexpr ( std::is_same_v<RealT,double> )
              {
                FLane fl = { tables_view, owned, st.pos.data(), st.pair_j.data(), st.npair.data(), st.width, lx
                           , y_r, y_i, st.force.data(), has_virial_field ? st.virial.data() : nullptr , conv, lanes, nowned, fgeom , nullptr };
                if( zbl_force )
                {
                  fl.m_zbl = st.zbl_table;
                  fl.m_zbl_energy = eflag ? st.energy.data() : nullptr;
                  fl.m_zbl_res_e = eflag ? st.zbl_e.data() : nullptr;
                }
                for(int rep_=snap_optim_stage_repeat("force");rep_>0;rep_--)
                  snap_optim::snap_optim_force_lane_block_launch( parallel_execution_context("force"), nowned, fl );
              }
            }
            else
            {
            double * xbuf = nullptr;
            if( flbuf )
            {
              grow( st.fxbuf , nowned * st.width * snap_optim::ULaneRoles * 4 );
              xbuf = st.fxbuf.data();
            }
            for(int rep_=snap_optim_stage_repeat("force");rep_>0;rep_--) block_parallel_for( fblocks, FLane{ tables_view, owned, st.pos.data(), st.pair_j.data(), st.npair.data(), st.width, lx
                                                                        , y_r, y_i, st.force.data(), has_virial_field ? st.virial.data() : nullptr , conv, lanes, nowned, fgeom , reinterpret_cast<RealT*>( xbuf ) }
                              , parallel_execution_context("force"), opts );
            if( flbuf )
            {
              using FRed = snap_optim::SnapOptimForceLaneReduceFunctor<RealT,TwoJ,has_virial_field>;
              ParallelExecutionSpace<1> rblocks = { {0} , { FRed::blocks( nowned , lanes ) } };
              block_parallel_for( rblocks, FRed{ owned, st.pair_j.data(), st.npair.data(), st.width, fgeom, reinterpret_cast<const RealT*>( xbuf )
                                               , st.force.data(), has_virial_field ? st.virial.data() : nullptr , conv, lanes, nowned }
                                , parallel_execution_context("force"), opts );
            }
            }
          }
        }
        else if( adjoint ) run_force( TypeTag< SnapOptimForceAdjFunctor<RealT,TwoJ,HasXForm,has_virial_field,GP> >{} );
        else             run_force( TypeTag< SnapOptimForceFusedFunctor<RealT,TwoJ,HasXForm,has_virial_field,GP> >{} );
      };
      auto dispatch_g = [&]( auto twoj_c , auto xform_c )
      {
        constexpr int G0 = PairsPerBlock<RealT>::value;
        if constexpr ( decltype(twoj_c)::value == 8 )
        {
          if( gpairs == 2 ) { run_kernels( twoj_c , xform_c , std::integral_constant<int,2>{} ); return; }
          if( gpairs == 4 ) { run_kernels( twoj_c , xform_c , std::integral_constant<int,4>{} ); return; }
          if( gpairs == 8 ) { run_kernels( twoj_c , xform_c , std::integral_constant<int,8>{} ); return; }
        }
        run_kernels( twoj_c , xform_c , std::integral_constant<int,G0>{} );
      };
      auto dispatch_xform = [&]( auto twoj_c )
      {
        if( xform ) dispatch_g( twoj_c , std::true_type{} );
        else        dispatch_g( twoj_c , std::false_type{} );
      };
      switch( st.tables.twoj )
      {
        case 2: dispatch_xform( std::integral_constant<int,2>{} ); break;
        case 4: dispatch_xform( std::integral_constant<int,4>{} ); break;
        case 6: dispatch_xform( std::integral_constant<int,6>{} ); break;
        case 8: dispatch_xform( std::integral_constant<int,8>{} ); break;
        default: fatal_error() << "snap_force_optim: twojmax="<<st.tables.twoj<<" not supported (2, 4, 6, 8), use snap_force_fp64" << std::endl;
      }

      // 5. ZBL, after the Y kernels (they assign the energies)
      if( with_zbl && ! zbl_force )   // zbl_in_force: done by the pair list and force kernels
      {
        const size_t nspecies = species->size();
        if( st.zbl_nspecies != nspecies || st.zbl.r1 != zbl->r1 || st.zbl.rc != zbl->rc )
        {
          const auto zp = make_zbl_pairs( *species , *zbl );
          grow( st.zbl_pairs , zp.size() );
          copy_to_buffer( st.zbl_pairs , zp.data() , zp.size() );
          st.zbl = *zbl;
          st.zbl_nspecies = nspecies;
        }
        auto run_zbl = [&]( auto xform_c )
        {
          using ZblFunctor = SnapOptimZblFunctor< decltype(xform_c)::value , has_virial_field >;
          ParallelExecutionSpace<1> blocks = { {0} , {ssize_t( ( nowned + ZblFunctor::AtomsPerBlock - 1 ) / ZblFunctor::AtomsPerBlock )} };
          for(int rep_=snap_optim_stage_repeat("zbl");rep_>0;rep_--)
          block_parallel_for( blocks, ZblFunctor{ st.zbl_pairs.data(), int(nspecies), zbl->r1, zbl->rc, owned, nowned, st.pos.data()
                                                , st.nbh.data(), st.count.data(), st.stride, lx, st.force.data()
                                                , eflag ? st.energy.data() : nullptr , has_virial_field ? st.virial.data() : nullptr }
                            , parallel_execution_context("zbl"), opts );
        };
        if( xform ) run_zbl( std::true_type{} );
        else        run_zbl( std::false_type{} );
      }

      // 6. accumulated forces, energies, virials into the grid
      block_parallel_for( all_cells, SnapOptimUnpackFunctor<CellsT,EpFieldT,VirialFieldT,has_energy_field,has_virial_field>{ cells, offset, dims, st.force.data()
                                                                      , eflag ? st.energy.data() : nullptr , has_virial_field ? st.virial.data() : nullptr }
                        , parallel_execution_context("unpack") );
    }

  private:

    inline void initialize( SnapOptimState & st )
    {
      const std::string param_file = onika::data_file_path( parameters->lammps_param );
      const std::string coef_file = onika::data_file_path( parameters->lammps_coef );
      ldbg << "snap_force_optim: read "<<param_file<<" and "<<coef_file<<std::endl;
      SnapExt::snap_read_lammps( param_file, coef_file, st.config, *conv_coef_units );
      const auto & cfg = st.config;

      if( cfg.quadraticflag() ) fatal_error() << "snap_force_optim: quadraticflag is not supported, use snap_force_fp64" << std::endl;
      if( cfg.chemflag() ) fatal_error() << "snap_force_optim: chemflag is not supported, use snap_force_fp64" << std::endl;
      if( cfg.switchinnerflag() ) fatal_error() << "snap_force_optim: switchinnerflag is not supported, use snap_force_fp64" << std::endl;

      st.sna = new SnapInternal::SNARealT<double>( new SnapInternal::Memory()
                 , cfg.rfac0(), cfg.twojmax(), cfg.rmin0(), cfg.switchflag(), cfg.bzeroflag(), cfg.chemflag()
                 , cfg.bnormflag(), cfg.wselfallflag(), cfg.nelements(), cfg.switchinnerflag() );
      st.sna->init();

      std::vector< std::vector<double> > coefs;
      std::vector<double> rad, weight;
      double max_rad = 0.0;
      for( const auto & mat : cfg.materials() )
      {
        if( int(mat.number_of_coefficients()) != st.sna->ncoeff + 1 )
          fatal_error() << "snap_force_optim: species "<<mat.name()<<" has "<<mat.number_of_coefficients()<<" coefficients, expected "<<st.sna->ncoeff+1<<std::endl;
        coefs.emplace_back();
        for(size_t c=0;c<mat.number_of_coefficients();c++) coefs.back().push_back( mat.coefficient(c) );
        rad.push_back( mat.radelem() );
        weight.push_back( mat.weight() );
        max_rad = std::max( max_rad , double(mat.radelem()) );
      }
      // the pair cutoff is (radelem_i + radelem_j) * rcutfac
      st.rcut = cfg.rcutfac() * 2.0 * max_rad;
      if( y_shared_slots.has_value() )
      {
        if( *y_shared_slots < 1 || *y_shared_slots > 255 ) fatal_error() << "snap_force_optim: y_shared_slots must be in [1,255]" << std::endl;
        st.tables.ys_slots = int( *y_shared_slots );
      }
      if( y_shared_spread.has_value() ) st.tables.ys_spread = *y_shared_spread;
      st.tables.build( *st.sna, coefs, rad, weight, cfg.rcutfac() );
      ldbg << "snap_force_optim: 2J="<<st.tables.twoj<<", "<<coefs.size()<<" species, rcut="<<st.rcut
           <<", Y program: "<<st.tables.view.n_yterms<<" terms in "<<st.tables.view.n_ychunks<<" chunks, "
           <<st.tables.view.n_yproducts<<" products in "<<st.tables.view.n_yschunks<<" chunks of "<<st.tables.view.ys_slots<<( st.tables.ys_spread ? ", spread" : "" )<<" ("
           <<half_size(st.tables.twoj)<<" half elements, "<<utot_size(st.tables.twoj)<<" U elements)" << std::endl;
      st.initialized = true;
    }
  };

  template<class GridT> using SnapForceOptimFP64Tmpl = SnapForceOptim<GridT,double,field::_ep,field::_virial>;
  template<class GridT> using SnapForceOptimFP32Tmpl = SnapForceOptim<GridT,float ,field::_ep,field::_virial>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(snap_force_optim)
  {
    OperatorNodeFactory::instance()->register_factory( "snap_force_optim"      , make_grid_variant_operator< SnapForceOptimFP64Tmpl > );
    OperatorNodeFactory::instance()->register_factory( "snap_force_optim_fp32" , make_grid_variant_operator< SnapForceOptimFP32Tmpl > );
  }

}

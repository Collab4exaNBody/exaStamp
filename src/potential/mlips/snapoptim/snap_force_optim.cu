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
// optimisation study of Gayatri et al., "Rapid Exploration of Optimization Strategies on Advanced
// Architectures using TestSNAP and LAMMPS" (arXiv:2011.12875): adjoint refactorisation (Y = dE/dU, no Z or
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
//   5. optional ZBL repulsion (slot zbl), on the same positions, neighbor index list and accumulators;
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

#include <memory>
#include <limits>
#include <vector>

namespace exaStamp
{
  using namespace exanb;
  using namespace snap_optim;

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
    // On AMD GPUs these are in device memory (EllBuffer: hipMalloc), never read or written directly by the host: managed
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
    EllBuffer<double> y_r;     // Y in RealT: viewed as float by the fp32 variant
    EllBuffer<double> y_i;
    EllBuffer<double> ut_r;    // Utot atom-fastest [u][k] (atom-parallel Y), in RealT
    EllBuffer<double> ut_i;
    EllBuffer<uint32_t> pair_j;
    EllBuffer<uint32_t> npair;
    EllBuffer<SnapOptimZblPair> zbl_pairs;       // [ti*zbl_nspecies+tj], for the parameters below
    SnapOptimZblParams zbl;
    size_t zbl_nspecies = 0;
    std::vector<uint32_t> owned_host;
    bool on_gpu = false;       // where the buffers are used

    // the operator moved from GPU to CPU or back: buffers of the other kind of memory are dropped
    inline void set_on_gpu( bool yn )
    {
      if( yn == on_gpu ) return;
      pos.release(); force.release(); energy.release(); virial.release(); nbh.release(); count.release(); overflow.release(); owned.release();
      y_r.release(); y_i.release(); ut_r.release(); ut_i.release(); pair_j.release(); npair.release(); zbl_pairs.release();
      zbl_nspecies = 0;
      build_id = std::numeric_limits<uint64_t>::max();
      ncells = 0;   // forces a rebuild of the index list
      on_gpu = yn;
    }

    uint64_t build_id = std::numeric_limits<uint64_t>::max();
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
    ADD_SLOT( uint64_t              , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the neighbor index list is rebuilt at every call"} );
    ADD_SLOT( GridT                 , grid              , INPUT_OUTPUT );
    ADD_SLOT( Domain                , domain            , INPUT , REQUIRED );
    ADD_SLOT( SnapOptimCache        , snap_optim_cache  , INPUT_OUTPUT , SnapOptimCache{} , DocString{"tables and buffers shared by all snap_force_optim of the graph"} );
    ADD_SLOT( SnapOptimZblParams    , zbl               , INPUT , OPTIONAL , DocString{"adds the ZBL repulsion between all species, switched off between r1 and rc: { r1: 4.0 ang, rc: 4.8 ang }. Replaces zbl_multi_force (do not use both). Default: no ZBL"} );
    ADD_SLOT( ParticleSpecies       , species           , INPUT , OPTIONAL , DocString{"atomic numbers, needed with zbl only"} );
    ADD_SLOT( bool                  , y_atom_parallel   , INPUT , OPTIONAL , DocString{"Y with one atom per thread, Utot stored atom-fastest (coalesced, no shared memory). Only with y_atoms_per_block: 0. Default then: true on GPU, false on CPU"} );
    ADD_SLOT( long                  , pairs_per_block   , INPUT , OPTIONAL , DocString{"neighbors processed together by one block in the U and force kernels: 2, 4 or 8 (2J = 8 only; default 2 in fp64, 8 in fp32)"} );
    ADD_SLOT( long                  , y_atoms_per_block , INPUT , OPTIONAL , DocString{"U per (atom, group of neighbors) accumulated atomically, then Y for 2, 4 or 8 (fp32 only) atoms per block with their Utot in shared memory, term program read once per block (0: off, then y_atom_parallel applies). Default on GPU: 2 in fp64, 4 in fp32; 0 on CPU"} );
    ADD_SLOT( long                  , force_block_size  , INPUT , OPTIONAL , DocString{"GPU threads per block of the force kernel: 64 or 128 (default 64)"} );
    ADD_SLOT( bool                  , force_rows        , INPUT , OPTIONAL , DocString{"GPU force kernel row by row: 2J+1 lanes per neighbor, previous row exchanged between lanes by shuffles (no u/du shared memory), as many neighbors per warp as fit. Default: false (slower on MI250X in fp64; ignored on CPU)"} );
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
      const SnapOptimTablesView tables = st.tables.kernel_view( on_gpu );
      auto grow = [on_gpu]( auto & buf , size_t n ) { buf.reserve( n , on_gpu ); };

      // exaNBody v2.2.0's GridChunkNeighbors has no build counter: exaStamp's chunk_neighbors_build_counter provides it
      const bool has_build_id = chunk_neighbors_build_id.has_value();
      const uint64_t build_id = has_build_id ? *chunk_neighbors_build_id : 0;
      const bool rebuild = ! has_build_id || ( build_id != st.build_id ) || ( ncells != st.ncells )
                        || ( st.chunk_neighbors != static_cast<const void*>( chunk_neighbors.operator->() ) );
      if( rebuild ) grid->rebuild_particle_offsets();
      const size_t nall = grid->number_of_particles();
      const size_t * offset = grid->cell_particle_offset_data();
      const IJK dims = grid->dimension();
      const ssize_t gl = grid->ghost_layers();
      auto cells = grid->cells();
      using CellsT = decltype(cells);

      bool eflag = false;
      if constexpr ( has_energy_field ) { if( trigger_thermo_state.has_value() ) eflag = *trigger_thermo_state; }

      grow( st.pos , nall );
      grow( st.force , nall );
      if( eflag ) grow( st.energy , nall );
      if constexpr ( has_virial_field ) grow( st.virial , nall );

      if( on_gpu ) grid->check_cells_are_gpu_addressable();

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
          const size_t n = cells[cell].size();
          for(size_t p=0;p<n;p++) st.owned_host.push_back( offset[cell] + p );
        }
        grow( st.owned , st.owned_host.size() );
        copy_to_buffer( st.owned , st.owned_host.data() , st.owned_host.size() );
        st.build_id = build_id;
        st.chunk_neighbors = chunk_neighbors.operator->();
        st.ncells = ncells;
        ldbg << "snap_force_optim: neighbor index list rebuilt, "<<st.owned_host.size()<<" owned atoms, "<<nall<<" particles x "<<st.width<<" neighbors max" << std::endl;
      }
      const size_t nowned = st.owned_host.size();
      if( nowned == 0 ) return;

      const double conv = ( ! *conv_coef_units ) ? ONIKA_CONST_QUANTITY( 1. * eV ).convert() : 1.0;
      const bool xform = ! domain->xform_is_identity();
      const LinearXForm lx = xform ? LinearXForm{ domain->xform() } : LinearXForm{};

      // force kernel variant: 3 directions per block by default (MI250X fp64 and NVIDIA fp32 sweeps, 2026-12-03)
      const bool split = split_directions.has_value() ? *split_directions : false;
      // row-by-row force kernel: off by default (MI250X fp64 64K: 91-98 vs 57.5 ms per call, 2026-12-03)
      const bool rows = on_gpu && ( force_rows.has_value() ? *force_rows : false );
      // GPU default from the MI250X fp64 sweep (2 atoms: half the shared memory, 58.3 vs 61.0 ms) and the fp32 laptop sweep (4)
      const long ymulti = y_atoms_per_block.has_value() ? *y_atoms_per_block : ( on_gpu ? ( sizeof(RealT) == 8 ? 2 : 4 ) : 0 );
      if( ymulti != 0 && ymulti != 2 && ymulti != 4 && ymulti != 8 ) fatal_error() << "snap_force_optim: y_atoms_per_block must be 0, 2, 4 or 8" << std::endl;
      const bool yatom = ( ymulti == 0 ) && ( y_atom_parallel.has_value() ? *y_atom_parallel : on_gpu );
      const bool ut_global = yatom || ymulti != 0;   // U and Y in separate kernels
      const int gpairs = pairs_per_block.has_value() ? int(*pairs_per_block) : PairsPerBlock<RealT>::value;
      if( gpairs != 2 && gpairs != 4 && gpairs != 8 ) fatal_error() << "snap_force_optim: pairs_per_block must be 2, 4 or 8" << std::endl;
      if( gpairs != PairsPerBlock<RealT>::value && st.tables.twoj != 8 ) fatal_error() << "snap_force_optim: pairs_per_block is only selectable with twojmax = 8" << std::endl;
      if( ! st.variant_logged )
      {
        lout << "snap_force_optim: Y " << ( ymulti ? "several atoms per block (y_atoms_per_block: "+std::to_string(ymulti)+")" : yatom ? std::string("one atom per thread (y_atom_parallel: true)") : std::string("one atom per block (y_atom_parallel: false)") )
             << ", " << gpairs << " neighbors per block, force kernel " << ( rows ? "row by row (force_rows: true), "+std::to_string( ( force_block_size.has_value() ? *force_block_size : 64 ) / snap_optim::RowWarpSize * ( snap_optim::RowWarpSize / ( st.tables.twoj + 1 ) ) )+" neighbors per block" : split ? std::string("one direction per block (split_directions: true)") : std::string("3 directions per block (split_directions: false)") )
             << ", " << ( with_zbl ? "with ZBL, " : "" ) << ( on_gpu ? "GPU" : "CPU" ) << std::endl;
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
          block_parallel_for( atoms, SnapOptimPairListFunctor<RealT,TwoJ,HasXForm>{ tables, st.owned.data(), st.pos.data(), st.nbh.data(), st.count.data(), st.stride, lx
                                                                      , st.pair_j.data(), st.npair.data(), st.width, uh }
                            , parallel_execution_context("pairs"), opts );
          using UGroup = SnapOptimUGroupFunctor<RealT,TwoJ,HasXForm,GP>;
          ParallelExecutionSpace<1> ugroups = { {0} , {ssize_t( nowned * UGroup::groups(st.width) )} };
          block_parallel_for( ugroups, UGroup{ tables, st.owned.data(), st.pos.data(), st.pair_j.data(), st.npair.data(), st.width, lx, uh }
                            , parallel_execution_context("ui"), opts );
        }
        else
        {
          block_parallel_for( atoms, SnapOptimUiYiFunctor<RealT,TwoJ,HasXForm,GP>{ tables, st.owned.data(), st.pos.data(), st.nbh.data(), st.count.data(), st.stride, lx
                                                                      , y_r, y_i, eflag ? st.energy.data() : nullptr , conv
                                                                      , st.pair_j.data(), st.npair.data(), st.width, ut_r, ut_i, ut_stride }
                            , parallel_execution_context( ut_global ? "ui" : "ui_yi" ), opts );
        }
        auto run_ymulti = [&]( auto a_c )
        {
          constexpr int A = decltype(a_c)::value;
          onika::parallel::BlockParallelForOptions yopts = {};
          yopts.max_block_size = 128;
          ParallelExecutionSpace<1> yblocks = { {0} , {ssize_t( ( nowned + A - 1 ) / A )} };
          block_parallel_for( yblocks, SnapOptimYMultiFunctor<RealT,TwoJ,A>{ tables, st.owned.data(), st.pos.data(), uh, nowned
                                                                      , y_r, y_i, eflag ? st.energy.data() : nullptr , conv }
                            , parallel_execution_context("yi"), yopts );
        };
        if( ymulti == 2 ) run_ymulti( std::integral_constant<int,2>{} );
        if( ymulti == 4 ) run_ymulti( std::integral_constant<int,4>{} );
        if constexpr ( sizeof(RealT) == 4 ) { if( ymulti == 8 ) run_ymulti( std::integral_constant<int,8>{} ); }   // fp64: shared memory too large
        else { if( ymulti == 8 ) fatal_error() << "snap_force_optim: y_atoms_per_block: 8 is fp32 only (fp64: 4)" << std::endl; }
        if( yatom )
        {
          ParallelExecutionSpace<1> yblocks = { {0} , {ssize_t( ( ut_stride / YAtomLanes ) * st.tables.view.n_ygroups )} };
          block_parallel_for( yblocks, SnapOptimYAtomFunctor<RealT,TwoJ>{ tables, st.owned.data(), st.pos.data(), ut_r, ut_i, ut_stride, nowned
                                                                      , y_r, y_i, eflag ? st.energy.data() : nullptr , conv }
                            , parallel_execution_context("yi"), opts );
        }
        auto run_force = [&]( auto functor_c )
        {
          using ForceFunctor = typename decltype(functor_c)::type;
          ParallelExecutionSpace<1> pairs = { {0} , {ssize_t(nowned * ForceFunctor::blocks_per_atom(st.width))} };
          block_parallel_for( pairs, ForceFunctor{ tables, st.owned.data(), st.pos.data(), st.pair_j.data(), st.npair.data(), st.width, lx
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
      if( with_zbl )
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
          block_parallel_for( blocks, ZblFunctor{ st.zbl_pairs.data(), int(nspecies), zbl->r1, zbl->rc, st.owned.data(), nowned, st.pos.data()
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
      st.tables.build( *st.sna, coefs, rad, weight, cfg.rcutfac() );
      ldbg << "snap_force_optim: 2J="<<st.tables.twoj<<", "<<coefs.size()<<" species, rcut="<<st.rcut
           <<", Y program: "<<st.tables.view.n_yterms<<" terms in "<<st.tables.view.n_ychunks<<" chunks ("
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

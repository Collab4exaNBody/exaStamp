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

#include <exanb/compute/compute_cell_particle_pairs.h>
#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>

#include "sw_force_op.h"
#include "sw_params.h"
#include "sw_ell.h"

namespace exaStamp
{
  using namespace exanb;

  template <class GridT, class = AssertGridHasFields<GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type>>
  class SWForce : public OperatorNode
  {
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT        , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( bool                      , ghost           , INPUT        , false , DocString{"compute central atoms in the ghost layer too (not needed with ghost force fold-back)"} );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT        , REQUIRED );
    ADD_SLOT( SWContext                 , sw_ctx          , INPUT        , REQUIRED , DocString{"Stillinger-Weber tables built by sw_init"} );
    ADD_SLOT( GridParticleLocks         , particle_locks  , INPUT        , OPTIONAL , DocString{"particle spin locks (unused, updates are atomic)"} );
    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"energies and virial are computed only when true (thermo, dump, restart, ... due at this step); always computed if absent"} );
    ADD_SLOT( bool                      , use_ell         , INPUT        , true , DocString{"ELL kernel (sw_ell.h): one thread per atom, shared ELL list, global short list (chunk size 1)"} );
    ADD_SLOT( bool                      , ell_moments     , INPUT        , true , DocString{"ELL kernel, one species: triplet term from moments of the neighbors (O(n)) instead of the loop over neighbor pairs; same result to round-off"} );
    ADD_SLOT( long                      , ell_max_short   , INPUT        , 32 , DocString{"ELL kernel: capacity of the per-atom short list (neighbors inside the SW cutoff)"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is rebuilt at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( EllNeighborsCache         , ell_neighbors   , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );

    EllBuffer<SWEllPos> m_ell_pos;
    EllBuffer<uint32_t> m_ell_short;

    static constexpr bool UseWeights   = false;
    static constexpr bool UseNeighbors = true;
    using ComputeBuffer = ComputePairBuffer2<UseWeights, UseNeighbors, SWComputeBuffer, SWCopyParticleType, SW_MAX_NEIGHBORS>;

    static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;
    using ComputeFieldsWithoutVirial = FieldSet< field::_ep, field::_fx, field::_fy, field::_fz, field::_type >;
    using ComputeFieldsWithVirial    = FieldSet< field::_ep, field::_fx, field::_fy, field::_fz, field::_type, field::_virial >;
    using ComputeFields = std::conditional_t< has_virial_field, ComputeFieldsWithVirial, ComputeFieldsWithoutVirial >;
    static constexpr ComputeFields compute_force_field_set{};

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(

Stillinger-Weber many-body potential (two-body + three-body angular term), multi-species.
Parameters come from sw_init. Forces are atomically scattered to neighbors, including ghost
particles, so forces and energies must be zeroed in the ghost layer before the force computation
and ghost contributions folded back afterwards :

compute_force_prolog:
  - zero_force_energy: { ghost: true }
compute_force_epilog:
  - update_force_energy_from_ghost
  - force_to_accel

compute_force:
  - sw_force

Per-atom energy : half of each pair energy, and the whole energy of each triplet to its central atom.

)EOF";
    }

    inline void execute() override final
    {
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );
      if( grid->number_of_cells() == 0 ) return;

      if( sw_ctx->ntypes <= 0 || sw_ctx->triplets.empty() )
      {
        fatal_error() << "sw_force: Stillinger-Weber tables are empty, sw_init must run first" << std::endl;
      }

      SWForceOp force_op{ sw_ctx->triplets.data(), sw_ctx->ntypes, sw_ctx->threebody };

      if( *use_ell && chunk_neighbors->m_chunk_size == 1 && chunk_neighbors->m_cell_stream.size() == grid->number_of_cells() )
      {
        execute_ell( force_op );
        return;
      }

      exanb::GridChunkNeighborsLightWeightIt<false> nbh_it{ *chunk_neighbors };
      ComputePairNullWeightIterator cp_weight{};
      LinearXForm cp_xform{ domain->xform() };
      ComputePairOptionalLocks<false> cp_locks{};
      auto force_buf = make_compute_pair_buffer<ComputeBuffer>();

      compute_cell_particle_pairs( *grid, sw_ctx->rcut, *ghost,
                                   make_compute_pair_optional_args( nbh_it, cp_weight, cp_xform, cp_locks ),
                                   force_buf, force_op, compute_force_field_set,
                                   parallel_execution_context() );
    }

  private:
    inline void execute_ell( const SWForceOp& force_op )
    {
      using onika::parallel::block_parallel_for;
      using onika::parallel::ParallelExecutionSpace;
      const bool on_gpu = ( global_cuda_ctx() != nullptr ) && global_cuda_ctx()->has_devices();
      const ssize_t gl = *ghost ? 0 : grid->ghost_layers();

      EllNeighbors & ell = ell_neighbors->state();
      const bool streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
      ell.update( *grid, *chunk_neighbors, chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr,
                  streams_on_gpu, gl, on_gpu, [this](){ return parallel_execution_context("nbh_build"); }, "sw_force" );

      const size_t nall = grid->number_of_particles();
      const IJK dims = grid->dimension();
      const size_t * offset = grid->cell_particle_offset_data();
      // device addresses of the particle arrays when the kernels run on the device (onika device mirror)
      auto cells = grid->kernel_cells( on_gpu );
      using CellsT = decltype(cells);
      if( on_gpu ) grid->check_cells_are_gpu_addressable();
      const unsigned int max_short = static_cast<unsigned int>( std::max( 1L , *ell_max_short ) );
      m_ell_pos.reserve( nall , on_gpu );
      m_ell_short.reserve( size_t(max_short) * ell.stride() , on_gpu );
      const ParallelExecutionSpace<3> all_cells = { {0,0,0} , {dims.i,dims.j,dims.k} };
      block_parallel_for( all_cells, SWEllPackFunctor<CellsT>{ cells, offset, m_ell_pos.data(), dims }, parallel_execution_context("ell_pack") );

      // per-particle virial: only if the grid has the field
      using VirFieldT = decltype( grid->field_accessor( field::virial ) );
      VirFieldT vir_field = {};
      if constexpr ( has_virial_field ) { vir_field = grid->field_accessor( field::virial ); }
      auto acc = grid->kernel_cells_accessor( on_gpu );
      using AccT = decltype(acc);
      const double rcut2 = sw_ctx->rcut * sw_ctx->rcut;
      auto run = [&]( auto want_ev, auto moments )
      {
        using F = SWEllForceFunctor<CellsT,AccT,VirFieldT,has_virial_field,decltype(want_ev)::value,decltype(moments)::value>;
        onika::parallel::parallel_for( nall, F{ force_op, cells, acc, vir_field, offset, m_ell_pos.data(), ell.nbh(), ell.count(), ell.stride(),
                                                m_ell_short.data(), max_short, dims, gl, rcut2, LinearXForm{ domain->xform() }, nall },
                                       parallel_execution_context("ell_force") );
      };
      const bool need_ev = trigger_thermo_state.has_value() ? *trigger_thermo_state : true;
      const bool moments = sw_ctx->ntypes == 1 && *ell_moments;
      if( need_ev ) { if( moments ) run( std::true_type{} , std::true_type{} );  else run( std::true_type{} , std::false_type{} ); }
      else          { if( moments ) run( std::false_type{} , std::true_type{} ); else run( std::false_type{} , std::false_type{} ); }
    }
  };

  template<class GridT> using SWForceTmpl = SWForce<GridT>;

  ONIKA_AUTORUN_INIT(sw_force)
  {
    OperatorNodeFactory::instance()->register_factory( "sw_force", make_grid_variant_operator<SWForceTmpl> );
  }

}

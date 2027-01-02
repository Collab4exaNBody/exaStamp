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

#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/mlip_utils/ace/ace_driver.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include <exaStamp/mlip_utils/mlip_onika_launch.h>

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>

#include <omp.h>

#include "pace_params.h"
#include "pace_gpu.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  template <class GridT, class = AssertGridHasFields<GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type>>
  class PaceForce : public OperatorNode
  {
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT        , exanb::GridChunkNeighbors{} , DocString{"neighbor list (full, not symmetric)"} );
    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"energies and virial are computed only when true (thermo, dump, restart, ... due at this step); always computed if absent"} );
    ADD_SLOT( bool                      , use_ell         , INPUT        , true , DocString{"GPU: bond candidates from the shared ELL list (decoded once per neighbor list build, one thread per particle) instead of the chunk streams at every call; same bonds. Needs chunk size 1, else the streams are used"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( exaStamp::EllNeighborsCache  , ell_neighbors   , INPUT_OUTPUT , exaStamp::EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );
    ADD_SLOT( bool                      , single_pass     , INPUT        , false , DocString{"GPU, ELL list: bonds gathered in one pass, without counting them first (more memory; slower for PACE: its basis kernel reads the bonds of 64 atoms at a time, faster when they are contiguous)"} );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT        , REQUIRED );
    ADD_SLOT( PaceContext               , pace_ctx        , INPUT_OUTPUT , REQUIRED , DocString{"model built by pace_init"} );

    static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;
    long m_checked = 0;

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(

Atomic cluster expansion (ML-PACE), native onika kernels of the shared ACE engine: GPU if available, else OpenMP.
The model comes from pace_init. Central atoms and their ghost neighbours are gathered into flat arrays, the kernels
give forces on every atom, ghosts included, so forces and energies must be zeroed in the ghost layer before and
ghost contributions folded back afterwards:

compute_force_prolog:
  - zero_force_energy: { ghost: true }
compute_force_epilog:
  - update_force_energy_from_ghost
  - force_to_accel

compute_force:
  - pace_force

Per-atom energy: the atomic energy E_i of the model. Per-atom virial: the whole virial of each bond on its central atom.

)EOF";
    }

    inline void execute() override final
    {
      PaceContext& ctx = *pace_ctx;
      if( !ctx.tables ) fatal_error() << "pace_force: no model, pace_init must run first" << std::endl;
      if( grid->number_of_cells() == 0 ) return;
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );
      const int nth = omp_get_max_threads();
      mlip_utils::BondsView bv;
      mlip_utils::OutputsView out;
      // GPU: gather, kernels and scatter on the device; else everything on the host (OpenMP)
      const mlip_utils::OnikaLauncher<PaceForce> pec{ this };
      const bool gpu = onika::parallel::functor_gpu_support_v< mlip_ace::ace_onika::BasisFunctor > && pec.gpu();
      const bool need_ev = trigger_thermo_state.has_value() ? *trigger_thermo_state : true;
      const bool want_virial = has_virial_field && need_ev;
      mlip_utils::MlipEllOptions ell_opt;
      if( *use_ell && chunk_neighbors->m_chunk_size == 1 )
      {
        ell_opt.ell = & ell_neighbors->state();
        ell_opt.build_id = chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr;
        ell_opt.streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
        ell_opt.single_pass = *single_pass;
      }
      if( gpu ) mlip_utils::gather_bonds_gpu( *grid, *chunk_neighbors, *domain, ctx.species_type, ctx.ntypes(), ctx.rcut, want_virial, ctx.flat, bv, out, pec, &ell_opt );
      else mlip_utils::gather_bonds( *grid, *chunk_neighbors, *domain, ctx.species_type, ctx.rcut, want_virial, ctx.flat, bv, out, nth );
      if( gpu && !need_ev ) out.energy_atom = nullptr;   // forces only
      int n_rho = 0;
      // GPU: register-resident kernels of pace_gpu.h when the model fits a compiled shape (PACE_GPU_LEGACY=1: the shared
      // ACE kernels instead)
      static const bool legacy = std::getenv( "PACE_GPU_LEGACY" ) != nullptr && std::atoi( std::getenv( "PACE_GPU_LEGACY" ) ) != 0;
      bool fast = false;
      if( gpu && !legacy )
      {
        const bool first = !ctx.gpu_tables.built;
        fast = pace_gpu::pace_gpu_prepare( *ctx.tables, ctx.gpu_tables );
        if( first )
        {
          if( fast ) lout << "pace_force: register-resident GPU kernels, shape lmax " << ctx.gpu_tables.LM << " nradmax " << ctx.gpu_tables.NR << " nradbase " << ctx.gpu_tables.NB
                           << ( ctx.gpu_tables.readout.ok ? ", readout: " + std::to_string( ctx.gpu_tables.readout.npair ) + " shared pairs, " + std::to_string( ctx.gpu_tables.readout.nleaf ) + " leaves, "
                                + std::to_string( ctx.gpu_tables.readout.nhigh ) + " products of rank > 3" : ", tree readout (" + ctx.gpu_tables.readout.why + ")" ) << std::endl;
          else lout << "pace_force: shared ACE GPU kernels (" << ctx.gpu_tables.why << ")" << std::endl;
        }
      }
      if( fast && !ctx.gpu_work ) ctx.gpu_work = std::make_shared<pace_gpu::PaceGpuWork>();
      if( fast ) pace_gpu::pace_gpu_compute( *ctx.tables, ctx.buf, ctx.gpu_tables, *ctx.gpu_work, bv, out, ctx.mem_gb, pec, ctx.chunksize );
      else mlip_ace::ace_onika_compute( *ctx.tables, ctx.buf, bv, out, gpu, ctx.mem_gb, pec, n_rho, ctx.chunksize );
      // PACE_GPU_CHECK=N: the first N calls, the same bonds also evaluated by the shared ACE kernels (whose results are kept)
      static const long ncheck = std::getenv( "PACE_GPU_CHECK" ) != nullptr ? std::atol( std::getenv( "PACE_GPU_CHECK" ) ) : 0;
      if( fast && m_checked < ncheck )
      {
        ++ m_checked;
        const size_t n = bv.n_nodes;
        auto diff = [&]( const char* name, double* v, size_t nv, std::vector<double>& ref, bool compare )
        {
          if( v == nullptr ) return;
          if( !compare ) { ref.assign( v , v + nv ); std::fill( v , v + nv , 0.0 ); return; }
          double d = 0.0, m = 0.0;
          for(size_t k=0;k<nv;k++) { d = std::max( d , std::abs( v[k] - ref[k] ) ); m = std::max( m , std::abs( v[k] ) ); }
          lout << "pace_check " << name << " max_abs_diff " << d << " max_abs_value " << m << std::endl;
        };
        std::vector<double> rf, re, rv;
        for( bool compare : { false , true } )
        {
          if( compare ) mlip_ace::ace_onika_compute( *ctx.tables, ctx.buf, bv, out, gpu, 1.0, pec, n_rho, 0 );
          diff( "force" , out.f , 3 * n , rf , compare );
          diff( "energy" , out.energy_atom , n , re , compare );
          diff( "virial" , out.virial_atom , 6 * n , rv , compare );
        }
      }
      if( gpu ) mlip_utils::scatter_outputs_gpu( *grid, ctx.flat, want_virial, pec, need_ev );
      else mlip_utils::scatter_outputs( *grid, ctx.flat, nth );
    }
  };

  template<class GridT> using PaceForceTmpl = PaceForce<GridT>;

  ONIKA_AUTORUN_INIT(pace_force)
  {
    OperatorNodeFactory::instance()->register_factory( "pace_force", make_grid_variant_operator<PaceForceTmpl> );
  }

}

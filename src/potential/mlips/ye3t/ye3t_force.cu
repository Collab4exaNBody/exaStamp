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
#include <memory>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include "../pace/include/pace_gpu.h"
#include <exaStamp/mlip_ye3t/ye3t_context.h>
#include <exaStamp/mlip_utils/ace/ace_driver.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include <exaStamp/mlip_utils/mlip_onika_launch.h>

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/cuda/cuda_context.h>

#include <omp.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>

namespace exaStamp
{
  using namespace exanb;

  template <class GridT, class = AssertGridHasFields<GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type>>
  class Ye3tForce : public OperatorNode
  {
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT        , exanb::GridChunkNeighbors{} , DocString{"neighbor list (full, not symmetric)"} );
    ADD_SLOT( bool                      , use_ell         , INPUT        , true , DocString{"GPU: bond candidates from the shared ELL list (decoded once per neighbor list build, one thread per particle) instead of the chunk streams at every call; same bonds. Needs chunk size 1, else the streams are used"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( exaStamp::EllNeighborsCache  , ell_neighbors   , INPUT_OUTPUT , exaStamp::EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );
    ADD_SLOT( bool                      , single_pass     , INPUT        , true , DocString{"GPU, ELL list: bonds gathered in one pass, without counting them first (more memory)"} );
    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"GPU: energies and virial are computed only when true (thermo, dump, restart, ... due at this step); always computed if absent"} );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT        , REQUIRED );
    ADD_SLOT( Ye3tContext               , ye3t_ctx        , INPUT_OUTPUT , REQUIRED , DocString{"model built by ye3t_init"} );

    static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(

Linear atomic cluster expansion (.yace models of the ye3t fitting code), native onika kernels: GPU if
available, else OpenMP. The model comes from ye3t_init. Central atoms and their ghost neighbours are gathered into
flat arrays, the kernels give forces on every atom, ghosts included, so forces and energies must be zeroed in the
ghost layer before and ghost contributions folded back afterwards:

compute_force_prolog:
  - zero_force_energy: { ghost: true }
compute_force_epilog:
  - update_force_energy_from_ghost
  - force_to_accel

compute_force:
  - ye3t_force

A tagged-Cauchy correction (composite model of ye3t_init) is computed after the linear ACE backbone, on the same bonds.

Per-atom energy: the atomic energy E_i of the model. Per-atom virial: the whole virial of each bond on its central atom.

)EOF";
    }

    // tables and device arrays of the register-resident kernels
    pace_gpu::PaceGpuTables m_gpu_tables;
    std::shared_ptr<pace_gpu::PaceGpuWork> m_gpu_work;
    long m_checked = 0;

    inline void execute() override final
    {
      Ye3tContext& ctx = *ye3t_ctx;
      if( !ctx.tables && !ctx.tagged ) fatal_error() << "ye3t_force: no model, ye3t_init must run first" << std::endl;
      if( grid->number_of_cells() == 0 ) return;
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );
      const int nth = omp_get_max_threads();
      mlip_utils::BondsView bv;
      mlip_utils::OutputsView out;
      static const bool prof = std::getenv( "YE3T_PROF" ) != nullptr;
      static double tg = 0.0, ts = 0.0;
      // GPU: gather, kernels and scatter on the device; else everything on the host (OpenMP)
      const mlip_utils::OnikaLauncher<Ye3tForce> pec{ this };
      const bool gpu = onika::parallel::functor_gpu_support_v< mlip_ace::ace_onika::BasisFunctor > && pec.gpu();
      
      auto T0 = std::chrono::steady_clock::now();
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
      else mlip_utils::gather_bonds( *grid, *chunk_neighbors, *domain, ctx.species_type, ctx.rcut, has_virial_field, ctx.flat, bv, out, nth );
      if( gpu && !need_ev && !ctx.tagged ) out.energy_atom = nullptr;   // forces only (the tagged kernel always adds its energy)
      if( prof ) tg += std::chrono::duration<double>( std::chrono::steady_clock::now() - T0 ).count();
      int n_rho = 0;
      if( ctx.tables )
      {
        const mlip_ye3t::Ye3tTables& T = *ctx.tables;
        // GPU: register-resident ACE kernels of PACE (pace_gpu.h) when the model fits a compiled shape (YE3T_GPU_LEGACY=1: the
        // shared ACE kernels instead); YE3T_GPU_CHECK=N: the first N calls compared per atom with the shared kernels
        static const bool legacy = std::getenv( "YE3T_GPU_LEGACY" ) != nullptr && std::atoi( std::getenv( "YE3T_GPU_LEGACY" ) ) != 0;
        static const long ncheck = std::getenv( "YE3T_GPU_CHECK" ) != nullptr ? std::atol( std::getenv( "YE3T_GPU_CHECK" ) ) : 0;
        bool fast = false;
        if( gpu && !legacy )
        {
          const bool first = !m_gpu_tables.built;
          fast = pace_gpu::pace_gpu_prepare( T, m_gpu_tables );
          if( first ) lout << "ye3t_force: " << ( fast ? "register-resident GPU kernels, shape lmax " + std::to_string( m_gpu_tables.LM ) + " nradmax " + std::to_string( m_gpu_tables.NR ) + " nradbase " + std::to_string( m_gpu_tables.NB )
                                                        + ( m_gpu_tables.readout.ok ? ", readout: " + std::to_string( m_gpu_tables.readout.npair ) + " shared pairs, " + std::to_string( m_gpu_tables.readout.nleaf ) + " leaves, "
                                                            + std::to_string( m_gpu_tables.readout.nhigh ) + " products of rank > 3" : ", tree readout (" + m_gpu_tables.readout.why + ")" ) : "shared ACE GPU kernels (" + m_gpu_tables.why + ")" ) << std::endl;
        }
        if( fast )
        {
          if( !m_gpu_work ) m_gpu_work = std::make_shared<pace_gpu::PaceGpuWork>();
          pace_gpu::pace_gpu_compute( T, ctx.buf, m_gpu_tables, *m_gpu_work, bv, out, ctx.mem_gb, pec, 0 );
          n_rho = int( ctx.buf.flags[0] );
          if( m_checked < ncheck )
          {
            ++ m_checked;
            const size_t n = bv.n_nodes;
            std::vector<double> ref[3];
            double* v[3] = { out.f , out.energy_atom , out.virial_atom };
            const size_t nv[3] = { 3*n , n , 6*n };
            const char* name[3] = { "force" , "energy" , "virial" };
            for(int q=0;q<3;q++) if( v[q] != nullptr ) { ref[q].assign( v[q] , v[q] + nv[q] ); std::fill( v[q] , v[q] + nv[q] , 0.0 ); }
            mlip_ace::ace_onika_compute( T, ctx.buf, bv, out, gpu, 1.0, pec, n_rho );
            for(int q=0;q<3;q++) if( v[q] != nullptr )
            {
              double d = 0.0, m = 0.0;
              for(size_t k=0;k<nv[q];k++) { d = std::max( d , std::abs( v[q][k] - ref[q][k] ) ); m = std::max( m , std::abs( v[q][k] ) ); }
              lout << "ye3t_check " << name[q] << " max_abs_diff " << d << " max_abs_value " << m << std::endl;
            }
          }
        }
        else mlip_ace::ace_onika_compute( T, ctx.buf, bv, out, gpu, ctx.mem_gb, pec, n_rho );
      }
      if( n_rho > 0 ) fatal_error() << "ye3t_force: " << n_rho << " atom(s) with a density beyond rho_core_cutoff - drho_core_cutoff (outside the validity of the linear model)" << std::endl;
      if( ctx.tagged )
      {
        mlip_ye3t::ye3t_tagged_compute( *ctx.tagged, ctx.tbuf, bv, out, gpu, ctx.mem_gb, pec );
      }
      T0 = std::chrono::steady_clock::now();
      if( gpu ) mlip_utils::scatter_outputs_gpu( *grid, ctx.flat, want_virial, pec, need_ev );
      else mlip_utils::scatter_outputs( *grid, ctx.flat, nth );
      if( prof ) { ts += std::chrono::duration<double>( std::chrono::steady_clock::now() - T0 ).count(); std::fprintf( stderr, "YE3T_PROF gather %.3f s scatter %.3f s\n", tg, ts ); }
    }
  };

  template<class GridT> using Ye3tForceTmpl = Ye3tForce<GridT>;

  ONIKA_AUTORUN_INIT(ye3t_force)
  {
    OperatorNodeFactory::instance()->register_factory( "ye3t_force", make_grid_variant_operator<Ye3tForceTmpl> );
  }

}

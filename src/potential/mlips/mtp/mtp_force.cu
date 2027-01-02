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
#include <exaStamp/mlip_mtp/mtp_driver.h>
#include <exaStamp/mlip_mtp/mtp_gpu.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include <exaStamp/mlip_utils/mlip_onika_launch.h>

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>

#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>

#include "include/mtp_config.h"

namespace exaStamp
{
  using namespace exanb;

  template <class GridT, class = AssertGridHasFields<GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type>>
  class MtpForce : public OperatorNode
  {
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT        , exanb::GridChunkNeighbors{} , DocString{"neighbor list (full, not symmetric)"} );
    ADD_SLOT( bool                      , use_ell         , INPUT        , true , DocString{"GPU: bond candidates from the shared ELL list (decoded once per neighbor list build, one thread per particle) instead of the chunk streams at every call; same bonds. Needs chunk size 1, else the streams are used"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( exaStamp::EllNeighborsCache  , ell_neighbors   , INPUT_OUTPUT , exaStamp::EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );
    ADD_SLOT( bool                      , single_pass     , INPUT        , true , DocString{"GPU, ELL list: bonds gathered in one pass, without counting them first (more memory)"} );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT        , REQUIRED );
    ADD_SLOT( MtpContext                , mtp_ctx         , INPUT_OUTPUT , REQUIRED , DocString{"model built by mtp_init"} );

    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"energies and virial are computed only when true (thermo, dump, restart, ... due at this step); always computed if absent"} );

    // tables of the register-resident GPU kernels (mtp_gpu.h)
    mlip_mtp::mtp_gpu::MtpGpuTables m_gpu_tables;
    long m_checked = 0;

    static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(

Moment Tensor Potential (MLIP-3 .mtp / .almtp) forces, energies and virial, native onika kernels: GPU if available,
else OpenMP. The model comes from mtp_init. Central atoms and their ghost neighbours are gathered into flat arrays,
the kernels give forces on every atom, ghosts included, so forces and energies must be zeroed in the ghost layer
before and ghost contributions folded back afterwards:

init_parameters:
  - species
  - mtp_init:
      parameters: { mtp_file: "pot.almtp" }

compute_force_prolog:
  - zero_force_energy: { ghost: true }
compute_force_epilog:
  - update_force_energy_from_ghost
  - force_to_accel

compute_force:
  - mtp_force

Per-atom energy: the site energy E_i of the model. Per-atom virial: the whole virial of each bond on its central atom.

)EOF";
    }

    inline void execute() override final
    {
      MtpContext& ctx = *mtp_ctx;
      if( ctx.tables == nullptr ) fatal_error() << "mtp_force: no model, mtp_init must run first" << std::endl;
      if( grid->number_of_cells() == 0 ) return;
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );
      const mlip_mtp::MtpTables& T = *ctx.tables;
      const int nth = omp_get_max_threads();
      mlip_utils::BondsView bv;
      mlip_utils::OutputsView out;
      // GPU: gather, kernels and scatter on the device; else everything on the host (OpenMP)
      const mlip_utils::OnikaLauncher<MtpForce> pec{ this };
      const bool gpu = onika::parallel::functor_gpu_support_v< mlip_mtp::mtp_onika::BasisFunctor<false> > && pec.gpu();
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
      if( gpu ) mlip_utils::gather_bonds_gpu( *grid, *chunk_neighbors, *domain, ctx.type_map, T.nsp, T.rmax, want_virial, ctx.flat, bv, out, pec, &ell_opt );
      else mlip_utils::gather_bonds( *grid, *chunk_neighbors, *domain, ctx.type_map, T.rmax, want_virial, ctx.flat, bv, out, nth );
      if( gpu && !need_ev ) out.energy_atom = nullptr;   // forces only
      // GPU: register-resident kernels (mtp_gpu.h) when the model fits a compiled shape (MTP_GPU_LEGACY=1: the general kernels
      // instead); MTP_GPU_CHECK=N: the first N calls compared per atom with the general kernels, whose results are kept
      static const bool legacy = std::getenv( "MTP_GPU_LEGACY" ) != nullptr && std::atoi( std::getenv( "MTP_GPU_LEGACY" ) ) != 0;
      static const long ncheck = std::getenv( "MTP_GPU_CHECK" ) != nullptr ? std::atol( std::getenv( "MTP_GPU_CHECK" ) ) : 0;
      bool fast = false;
      if( gpu && !legacy )
      {
        const bool first = !m_gpu_tables.built;
        fast = mlip_mtp::mtp_gpu::mtp_gpu_prepare( T, m_gpu_tables );
        if( first ) lout << "mtp_force: " << ( fast ? "register-resident GPU kernels, shape " + std::to_string( m_gpu_tables.shape ) : "general GPU kernels (" + m_gpu_tables.why + ")" ) << std::endl;
      }
      if( fast ) mlip_mtp::mtp_gpu::mtp_gpu_compute( T, ctx.buf, m_gpu_tables, bv, out, ctx.mem_gb, pec );
      else mlip_mtp::mtp_onika_compute( T, ctx.buf, bv, out, gpu, ctx.mem_gb, pec );
      if( fast && m_checked < ncheck )
      {
        ++ m_checked;
        const size_t n = bv.n_nodes;
        std::vector<double> ref[3];
        double* v[3] = { out.f , out.energy_atom , out.virial_atom };
        const size_t nv[3] = { 3*n , n , 6*n };
        const char* name[3] = { "force" , "energy" , "virial" };
        for(int q=0;q<3;q++) if( v[q] != nullptr ) { ref[q].assign( v[q] , v[q] + nv[q] ); std::fill( v[q] , v[q] + nv[q] , 0.0 ); }
        mlip_mtp::mtp_onika_compute( T, ctx.buf, bv, out, gpu, ctx.mem_gb, pec );
        for(int q=0;q<3;q++) if( v[q] != nullptr )
        {
          double d = 0.0, m = 0.0;
          for(size_t k=0;k<nv[q];k++) { d = std::max( d , std::abs( v[q][k] - ref[q][k] ) ); m = std::max( m , std::abs( v[q][k] ) ); }
          lout << "mtp_check " << name[q] << " max_abs_diff " << d << " max_abs_value " << m << std::endl;
        }
      }
      if( gpu ) mlip_utils::scatter_outputs_gpu( *grid, ctx.flat, want_virial, pec, need_ev );
      else mlip_utils::scatter_outputs( *grid, ctx.flat, nth );
    }
  };

  template<class GridT> using MtpForceTmpl = MtpForce<GridT>;

  ONIKA_AUTORUN_INIT(mtp_force)
  {
    OperatorNodeFactory::instance()->register_factory( "mtp_force", make_grid_variant_operator<MtpForceTmpl> );
  }

}

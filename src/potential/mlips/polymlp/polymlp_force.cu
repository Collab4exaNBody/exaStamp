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
#include <exaStamp/mlip_polymlp/polymlp_context.h>
#include <exaStamp/mlip_polymlp/polymlp_driver.h>
#include <exaStamp/mlip_polymlp/polymlp_gpu.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include <exaStamp/mlip_utils/mlip_onika_launch.h>

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/cuda/cuda_context.h>

#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  template <class GridT, class = AssertGridHasFields<GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type>>
  class PolymlpForce : public OperatorNode
  {
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT        , exanb::GridChunkNeighbors{} , DocString{"neighbor list (full, not symmetric)"} );
    ADD_SLOT( bool                      , use_ell         , INPUT        , true , DocString{"GPU: bond candidates from the shared ELL list (decoded once per neighbor list build, one thread per particle) instead of the chunk streams at every call; same bonds. Needs chunk size 1, else the streams are used"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( exaStamp::EllNeighborsCache  , ell_neighbors   , INPUT_OUTPUT , exaStamp::EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );
    ADD_SLOT( bool                      , single_pass     , INPUT        , true , DocString{"GPU, ELL list: bonds gathered in one pass, without counting them first (more memory)"} );
    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"energies and virial are computed only when true (thermo, dump, restart, ... due at this step); always computed if absent"} );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT        , REQUIRED );
    ADD_SLOT( PolymlpContext               , polymlp_ctx        , INPUT_OUTPUT , REQUIRED , DocString{"model built by polymlp_init"} );

    // tables of the GPU kernels of polymlp_gpu.h, one per part of the model
    std::vector<mlip_polymlp::polymlp_gpu::PolymlpGpuTables> m_gpu_tables;
    long m_checked = 0;

    static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(

Polynomial machine-learning potential (A. Seko, pypolymlp), native onika kernels: GPU if
available, else OpenMP. The model comes from polymlp_init. Central atoms and their ghost neighbours are gathered into
flat arrays, the kernels give forces on every atom, ghosts included, so forces and energies must be zeroed in the
ghost layer before and ghost contributions folded back afterwards:

compute_force_prolog:
  - zero_force_energy: { ghost: true }
compute_force_epilog:
  - update_force_energy_from_ghost
  - force_to_accel

compute_force:
  - polymlp_force

Per-atom energy: the atomic energy E_i of the model (the polynomial of the features of atom i). Per-atom virial: the whole virial of each bond on its central atom.

)EOF";
    }

    inline void execute() override final
    {
      PolymlpContext& ctx = *polymlp_ctx;
      if( ctx.parts.empty() ) fatal_error() << "polymlp_force: no model, polymlp_init must run first" << std::endl;
      if( grid->number_of_cells() == 0 ) return;
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );
      // bonds gathered once, within the largest cutoff; each part keeps the bonds within its own cutoff
      double rc = 0.0;
      for(const auto& T : ctx.parts) rc = std::max( rc , T->rc );
      const int nth = omp_get_max_threads();
      mlip_utils::BondsView bv;
      mlip_utils::OutputsView out;
      // GPU: gather, kernels and scatter on the device; else everything on the host (OpenMP)
      const mlip_utils::OnikaLauncher<PolymlpForce> pec{ this };
      const bool gpu = onika::parallel::functor_gpu_support_v< mlip_polymlp::polymlp_onika::BasisFunctor > && pec.gpu();
      
      mlip_utils::MlipEllOptions ell_opt;
      if( *use_ell && chunk_neighbors->m_chunk_size == 1 )
      {
        ell_opt.ell = & ell_neighbors->state();
        ell_opt.build_id = chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr;
        ell_opt.streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
        ell_opt.single_pass = *single_pass;
      }
      const bool need_ev = trigger_thermo_state.has_value() ? *trigger_thermo_state : true;
      const bool want_virial = has_virial_field && need_ev;
      if( gpu ) mlip_utils::gather_bonds_gpu( *grid, *chunk_neighbors, *domain, ctx.species_type, ctx.ntypes(), rc, want_virial, ctx.flat, bv, out, pec, &ell_opt );
      else mlip_utils::gather_bonds( *grid, *chunk_neighbors, *domain, ctx.species_type, rc, want_virial, ctx.flat, bv, out, nth );
      if( gpu && !need_ev ) out.energy_atom = nullptr;   // forces only
      // GPU: kernels of polymlp_gpu.h when the model fits a compiled shape (POLYMLP_GPU_LEGACY=1: the general kernels instead);
      // POLYMLP_GPU_CHECK=N: the first N calls compared per atom with the general kernels, whose results are kept
      static const bool legacy = std::getenv( "POLYMLP_GPU_LEGACY" ) != nullptr && std::atoi( std::getenv( "POLYMLP_GPU_LEGACY" ) ) != 0;
      static const long ncheck = std::getenv( "POLYMLP_GPU_CHECK" ) != nullptr ? std::atol( std::getenv( "POLYMLP_GPU_CHECK" ) ) : 0;
      bool any_fast = false;
      if( m_gpu_tables.size() != ctx.parts.size() ) m_gpu_tables.resize( ctx.parts.size() );
      for(size_t p=0;p<ctx.parts.size();p++)
      {
        const auto& T = *ctx.parts[p];
        auto& F = m_gpu_tables[p];
        bool fast = false;
        if( gpu && !legacy )
        {
          const bool first = !F.built;
          fast = mlip_polymlp::polymlp_gpu::polymlp_gpu_prepare( T, F );
          if( first )
          {
            if( fast ) lout << "polymlp_force: shared-memory GPU kernels, shape " << F.shape << ", " << F.ft.size() << " feature products, " << F.pt.size() << " polynomial terms" << std::endl;
            else lout << "polymlp_force: general GPU kernels (" << F.why << ")" << std::endl;
          }
        }
        any_fast = any_fast || fast;
        if( fast ) mlip_polymlp::polymlp_gpu::polymlp_gpu_compute( T, F, bv, out, ctx.mem_gb, pec );
        else mlip_polymlp::polymlp_onika_compute( T, ctx.buf, bv, out, gpu, ctx.mem_gb, pec );
      }
      if( any_fast && m_checked < ncheck )
      {
        ++ m_checked;
        const size_t n = bv.n_nodes;
        std::vector<double> ref[3];
        double* v[3] = { out.f , out.energy_atom , out.virial_atom };
        const size_t nv[3] = { 3*n , n , 6*n };
        const char* name[3] = { "force" , "energy" , "virial" };
        for(int q=0;q<3;q++) if( v[q] != nullptr ) { ref[q].assign( v[q] , v[q] + nv[q] ); std::fill( v[q] , v[q] + nv[q] , 0.0 ); }
        for(const auto& T : ctx.parts) mlip_polymlp::polymlp_onika_compute( *T, ctx.buf, bv, out, gpu, ctx.mem_gb, pec );
        for(int q=0;q<3;q++) if( v[q] != nullptr )
        {
          double d = 0.0, m = 0.0;
          for(size_t k=0;k<nv[q];k++) { d = std::max( d , std::abs( v[q][k] - ref[q][k] ) ); m = std::max( m , std::abs( v[q][k] ) ); }
          lout << "polymlp_check " << name[q] << " max_abs_diff " << d << " max_abs_value " << m << std::endl;
        }
      }
      if( gpu ) mlip_utils::scatter_outputs_gpu( *grid, ctx.flat, want_virial, pec, need_ev );
      else mlip_utils::scatter_outputs( *grid, ctx.flat, nth );
    }
  };

  template<class GridT> using PolymlpForceTmpl = PolymlpForce<GridT>;

  ONIKA_AUTORUN_INIT(polymlp_force)
  {
    OperatorNodeFactory::instance()->register_factory( "polymlp_force", make_grid_variant_operator<PolymlpForceTmpl> );
  }

}

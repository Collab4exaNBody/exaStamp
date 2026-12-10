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

namespace exaStamp
{
  using namespace exanb;

  template <class GridT, class = AssertGridHasFields<GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type>>
  class PaceForce : public OperatorNode
  {
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT        , exanb::GridChunkNeighbors{} , DocString{"neighbor list (full, not symmetric)"} );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT        , REQUIRED );
    ADD_SLOT( PaceContext               , pace_ctx        , INPUT_OUTPUT , REQUIRED , DocString{"model built by pace_init"} );

    static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;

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
      if( gpu ) mlip_utils::gather_bonds_gpu( *grid, *chunk_neighbors, *domain, ctx.species_type, ctx.ntypes(), ctx.rcut, has_virial_field, ctx.flat, bv, out, pec );
      else mlip_utils::gather_bonds( *grid, *chunk_neighbors, *domain, ctx.species_type, ctx.rcut, has_virial_field, ctx.flat, bv, out, nth );
      int n_rho = 0;
      mlip_ace::ace_onika_compute( *ctx.tables, ctx.buf, bv, out, gpu, ctx.mem_gb, pec, n_rho, ctx.chunksize );
      if( gpu ) mlip_utils::scatter_outputs_gpu( *grid, ctx.flat, has_virial_field, pec );
      else mlip_utils::scatter_outputs( *grid, ctx.flat, nth );
    }
  };

  template<class GridT> using PaceForceTmpl = PaceForce<GridT>;

  ONIKA_AUTORUN_INIT(pace_force)
  {
    OperatorNodeFactory::instance()->register_factory( "pace_force", make_grid_variant_operator<PaceForceTmpl> );
  }

}

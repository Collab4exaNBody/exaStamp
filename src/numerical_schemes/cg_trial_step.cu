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

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid_fields.h>
#include <exaStamp/minimizer_kernels.h>
#include <exanb/core/domain.h>
#include <onika/math/basic_types.h>

#include <memory>

namespace exaStamp
{
  using namespace exanb;

  // Moves particle positions along the conjugate-gradient direction h (vx,vy,vz):
  //   r += inv_xform * h * (alpha / dir_max)
  // alpha is the requested maximum atomic displacement for this trial (a length), dir_max is
  // max|h| as computed by cg_direction, so the largest single-atom displacement this step
  // produces is exactly alpha.
  template<
    class GridT,
    class = AssertGridHasFields< GridT, field::_rx,field::_ry,field::_rz, field::_vx,field::_vy,field::_vz >
    >
  struct CGTrialStep : public OperatorNode
  {
    ADD_SLOT( GridT  , grid    , INPUT_OUTPUT );
    ADD_SLOT( Domain , domain  , INPUT , REQUIRED );
    ADD_SLOT( double , alpha   , INPUT , REQUIRED );
    ADD_SLOT( double , dir_max , INPUT , REQUIRED );

    inline void execute () override final
    {
      if( *dir_max <= 0.0 ) return; // no direction (e.g. already at a stationary point)
      if( grid->number_of_cells() == 0 ) return;

      CGTrialStepFunctor func = { domain->inv_xform() , (*alpha) / (*dir_max) };
      field_accessor_tuple_from_field_set_t< FieldSet<field::_rx,field::_ry,field::_rz,field::_vx,field::_vy,field::_vz> > cp_fields = {};
      compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
    }

  };

  template<class GridT> using CGTrialStepTmpl = CGTrialStep<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(cg_trial_step)
  {
   OperatorNodeFactory::instance()->register_factory( "cg_trial_step", make_grid_variant_operator< CGTrialStepTmpl > );
  }

}

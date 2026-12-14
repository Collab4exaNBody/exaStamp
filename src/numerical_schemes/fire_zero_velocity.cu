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

#include <memory>

namespace exaStamp
{
  using namespace exanb;

  // Zeroes vx,vy,vz for every atom: FIRE's initial v(t)=0, and the "set velocity to zero" step
  // of the uphill-motion correction (Bitzek et al., F3/F4; Guenole et al. Algorithm 2 line 29).
  template<
    class GridT,
    class = AssertGridHasFields< GridT, field::_vx, field::_vy, field::_vz >
    >
  struct FIREZeroVelocity : public OperatorNode
  {
    ADD_SLOT( GridT , grid , INPUT_OUTPUT );

    inline void execute () override final
    {
      if( grid->number_of_cells() == 0 ) return;
      field_accessor_tuple_from_field_set_t< FieldSet<field::_vx,field::_vy,field::_vz> > cp_fields = {};
      compute_cell_particles( *grid , false , FIREZeroVelocityFunctor{} , cp_fields , parallel_execution_context() );
    }

  };

  template<class GridT> using FIREZeroVelocityTmpl = FIREZeroVelocity<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(fire_zero_velocity)
  {
   OperatorNodeFactory::instance()->register_factory( "fire_zero_velocity", make_grid_variant_operator< FIREZeroVelocityTmpl > );
  }

}

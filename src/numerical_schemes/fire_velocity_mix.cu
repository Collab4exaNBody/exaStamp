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
#include <cmath>

namespace exaStamp
{
  using namespace exanb;

  // FIRE velocity mixing: v <- (1-alpha)*v + alpha*F*(|v|/|F|), the same "mixing factor" ratio
  // (|v|/|F|, a single global scalar from fire_norms) applied to every atom's vector - this is
  // an Euler discretization of the bias term in Bitzek et al.'s equation of motion, steering v
  // towards the force direction without changing its magnitude.
  template<
    class GridT,
    class = AssertGridHasFields< GridT, field::_fx, field::_fy, field::_fz, field::_vx, field::_vy, field::_vz >
    >
  struct FIREVelocityMix : public OperatorNode
  {
    ADD_SLOT( GridT  , grid         , INPUT_OUTPUT );
    ADD_SLOT( double , alpha        , INPUT , REQUIRED );
    ADD_SLOT( double , force_sqnorm , INPUT , REQUIRED );
    ADD_SLOT( double , veloc_sqnorm , INPUT , REQUIRED );

    inline void execute () override final
    {
      if( *force_sqnorm <= 0.0 ) return; // no force (stationary point): mixing is undefined, skip
      if( grid->number_of_cells() == 0 ) return;

      const double scale = std::sqrt( (*veloc_sqnorm) / (*force_sqnorm) );
      const double a = *alpha;
      FIREVelocityMixFunctor func = { 1.0 - a , a , scale };
      field_accessor_tuple_from_field_set_t< FieldSet<field::_fx,field::_fy,field::_fz,field::_vx,field::_vy,field::_vz> > cp_fields = {};
      compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
    }

  };

  template<class GridT> using FIREVelocityMixTmpl = FIREVelocityMix<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(fire_velocity_mix)
  {
   OperatorNodeFactory::instance()->register_factory( "fire_velocity_mix", make_grid_variant_operator< FIREVelocityMixTmpl > );
  }

}

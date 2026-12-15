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

#include <mpi.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exaStamp/thermo_reduce.h>

namespace exaStamp
{
  using namespace exanb;

  template <
    typename GridT,
    class = AssertGridHasFields<GridT, field::_vx, field::_vy, field::_vz>
    >
  class GetAvgVelMass : public OperatorNode
  {
    ADD_SLOT( MPI_Comm        , mpi     , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT           , grid    , INPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies , species , INPUT , REQUIRED );
    ADD_SLOT( Vec3d           , out     , OUTPUT , DocString("-Sum[v_i*m_i] / mass_{system}") );

    ThermoTypeTables m_tables;

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
This operator returns out = - Sum_{particles p}(v_p*m_p) / mass_{system}, i.e. the opposite of the center of mass
velocity (to be used with shift_v to remove it). Runs on the GPU when available.
Remark: do not hesitate to use rebind to rename the output variable
YAML example [no option]:
  opex:
    rebind:
      out: output_name
    body:
      - avg_v_m
)EOF";
    }

    inline void execute() override final
    {
      m_tables.update( *species );
      ThermoSums sums = thermo_reduce_local<ThermoReduceMode::MOMENTUM>( *grid , m_tables , ThermoParticleFilter{} , parallel_execution_context() , "avg_v_m" );
      double global[4] = { sums.s[ThermoSums::MASS] , sums.s[ThermoSums::PX] , sums.s[ThermoSums::PY] , sums.s[ThermoSums::PZ] };
      MPI_Allreduce( MPI_IN_PLACE , global , 4 , MPI_DOUBLE , MPI_SUM , *mpi );
      if( global[0] <= 0.0 ) { *out = Vec3d{0.,0.,0.}; return; }
      *out = - Vec3d{ global[1] / global[0] , global[2] / global[0] , global[3] / global[0] };
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(avg_vel_m)
  {
    OperatorNodeFactory::instance()->register_factory("avg_v_m", make_grid_variant_operator<GetAvgVelMass>);
  }

}

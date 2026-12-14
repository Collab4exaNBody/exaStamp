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
#include <onika/log.h>

namespace exaStamp
{
  using namespace exanb;

  // Records the timestep and physical time of the step just completed, before next_time_step advances them.
  // Restart files written during the run are stamped with the completed step (end_iteration), so is the final
  // restart (simulation_epilog runs after the last next_time_step): restarting from either one continues with
  // step completed_timestep+1.
  struct RecordCompletedStep : public OperatorNode
  {
    ADD_SLOT( long   , timestep                , INPUT , REQUIRED );
    ADD_SLOT( double , physical_time           , INPUT , REQUIRED );
    ADD_SLOT( long   , completed_timestep      , INPUT_OUTPUT , 0 );
    ADD_SLOT( double , completed_physical_time , INPUT_OUTPUT , 0.0 );

    inline void execute () override final
    {
      *completed_timestep = *timestep;
      *completed_physical_time = *physical_time;
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(record_completed_step)
  {
    OperatorNodeFactory::instance()->register_factory( "record_completed_step", make_compatible_operator< RecordCompletedStep > );
  }

}

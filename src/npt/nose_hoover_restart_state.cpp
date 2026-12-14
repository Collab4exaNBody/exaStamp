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
#include <exaStamp/npt/npt.h>
#include <exaStamp/restart_extra_state.h>

namespace exaStamp
{
  using namespace exanb;

  // Stores the Nose-Hoover thermostat / barostat state (chains, barostat velocities, reference box)
  // so that the restart file writer puts it in the file. Called before each restart write.
  struct SaveNoseHooverRestartState : public OperatorNode
  {
    ADD_SLOT( NPTContext        , npt_ctx             , INPUT , REQUIRED );
    ADD_SLOT( long              , timestep            , INPUT , REQUIRED );
    ADD_SLOT( RestartExtraState , restart_extra_state , INPUT_OUTPUT , RestartExtraState{} );

    inline void execute () override final
    {
      restart_extra_state->set( NPTContext::restart_entry_name , *timestep , npt_ctx->pack_restart_state() );
      ldbg << "Nose-Hoover state saved for restart at timestep " << *timestep << std::endl;
    }
  };

  // Restores the Nose-Hoover state read from a restart file, if any. Must run after init_nose_hoover,
  // which sets the scheme parameters and zero chains from the input deck.
  struct RestoreNoseHooverRestartState : public OperatorNode
  {
    ADD_SLOT( RestartExtraState , restart_extra_state , INPUT , OPTIONAL , DocString{"integrator state read from the restart file"} );
    ADD_SLOT( NPTContext        , npt_ctx             , INPUT_OUTPUT , REQUIRED );

    inline void execute () override final
    {
      const RestartExtraState::Entry* entry = nullptr;
      if( restart_extra_state.has_value() ) entry = restart_extra_state->find( NPTContext::restart_entry_name );
      if( entry == nullptr )
      {
        ldbg << "No Nose-Hoover state to restore" << std::endl;
        return;
      }
      const std::string error = npt_ctx->unpack_restart_state( entry->m_data );
      if( ! error.empty() )
      {
        lerr << "WARNING: Nose-Hoover state of the restart file not used ("<< error <<"), thermostat/barostat variables start from 0" << std::endl;
        return;
      }
      lout << "Nose-Hoover state restored from restart file (saved at timestep "<< entry->m_timestep <<")" << std::endl;
      if( npt_ctx->tstat_flag && ! npt_ctx->eta_dot.empty() ) lout << "  thermostat eta_dot[0] = " << npt_ctx->eta_dot[0] << std::endl;
      if( npt_ctx->pstat_flag )
      {
        lout << "  barostat omega_dot = ";
        for(int i=0;i<6;i++) lout << npt_ctx->omega_dot[i] << ( i<5 ? " " : "" );
        lout << std::endl << "  reference volume = " << npt_ctx->vol0 << std::endl;
      }
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(nose_hoover_restart_state)
  {
    OperatorNodeFactory::instance()->register_factory( "save_nose_hoover_restart_state", make_compatible_operator< SaveNoseHooverRestartState > );
    OperatorNodeFactory::instance()->register_factory( "restore_nose_hoover_restart_state", make_compatible_operator< RestoreNoseHooverRestartState > );
  }

}

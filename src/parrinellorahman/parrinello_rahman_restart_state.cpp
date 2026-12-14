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
#include <exaStamp/parrinellorahman/parrinellorahman.h>
#include <exaStamp/restart_extra_state.h>

namespace exaStamp
{
  using namespace exanb;

  // Stores the Parrinello-Rahman thermostat state so that the restart file writer puts it in the file.
  struct SaveParrinelloRahmanRestartState : public OperatorNode
  {
    ADD_SLOT( ParrinelloRahmanContext , parrinello_rahman_ctx , INPUT , REQUIRED );
    ADD_SLOT( long                    , timestep              , INPUT , REQUIRED );
    ADD_SLOT( RestartExtraState       , restart_extra_state   , INPUT_OUTPUT , RestartExtraState{} );

    inline void execute () override final
    {
      restart_extra_state->set( ParrinelloRahmanContext::restart_entry_name , *timestep , parrinello_rahman_ctx->pack_restart_state() );
      ldbg << "Parrinello-Rahman state saved for restart at timestep " << *timestep << std::endl;
    }
  };

  // Restores the Parrinello-Rahman state read from a restart file, if any. Must run after init_parrinellorahman
  // and after the restart file is read (init_parrinellorahman usually runs in init_prolog, before setup_system).
  struct RestoreParrinelloRahmanRestartState : public OperatorNode
  {
    ADD_SLOT( RestartExtraState       , restart_extra_state   , INPUT , OPTIONAL , DocString{"integrator state read from the restart file"} );
    ADD_SLOT( ParrinelloRahmanContext , parrinello_rahman_ctx , INPUT_OUTPUT , REQUIRED );

    inline void execute () override final
    {
      const RestartExtraState::Entry* entry = nullptr;
      if( restart_extra_state.has_value() ) entry = restart_extra_state->find( ParrinelloRahmanContext::restart_entry_name );
      if( entry == nullptr )
      {
        ldbg << "No Parrinello-Rahman state to restore" << std::endl;
        return;
      }
      const std::string error = parrinello_rahman_ctx->unpack_restart_state( entry->m_data );
      if( ! error.empty() )
      {
        lerr << "WARNING: Parrinello-Rahman state of the restart file not used ("<< error <<"), thermostat variable starts from 0" << std::endl;
        return;
      }
      lout << "Parrinello-Rahman state restored from restart file (saved at timestep "<< entry->m_timestep <<"), gammaNVT = "
           << parrinello_rahman_ctx->m_gammaNVT << std::endl;
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(parrinello_rahman_restart_state)
  {
    OperatorNodeFactory::instance()->register_factory( "save_parrinellorahman_restart_state", make_compatible_operator< SaveParrinelloRahmanRestartState > );
    OperatorNodeFactory::instance()->register_factory( "restore_parrinellorahman_restart_state", make_compatible_operator< RestoreParrinelloRahmanRestartState > );
  }

}

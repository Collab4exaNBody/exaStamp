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
#include <exaStamp/restart_extra_state.h>

// Restart support for the FIRE and conjugate-gradient minimizers (config_fire.msp, config_conjugate_gradient.msp):
// their adaptive step and counters live in plain slots, saved before each restart write and restored after the
// restart file is read (init_epilog). Slot names are the ones used by those configuration files.

namespace exaStamp
{
  using namespace exanb;

  static inline const std::string fire_restart_entry_name = "fire";
  static inline const std::string cg_restart_entry_name = "conjugate_gradient";
  static constexpr uint32_t minimizer_restart_version = 1;

  struct SaveFireRestartState : public OperatorNode
  {
    ADD_SLOT( double            , fire_dt             , INPUT , REQUIRED );
    ADD_SLOT( double            , fire_alpha          , INPUT , REQUIRED );
    ADD_SLOT( long              , fire_n_ppos         , INPUT , 0 );
    ADD_SLOT( long              , fire_n_pneg         , INPUT , 0 );
    ADD_SLOT( long              , fire_iter           , INPUT , 0 );
    ADD_SLOT( long              , timestep            , INPUT , REQUIRED );
    ADD_SLOT( RestartExtraState , restart_extra_state , INPUT_OUTPUT , RestartExtraState{} );

    inline void execute () override final
    {
      RestartExtraState::Packer p;
      p.put( minimizer_restart_version );
      p.put( *fire_dt ); p.put( *fire_alpha );
      p.put( *fire_n_ppos ); p.put( *fire_n_pneg ); p.put( *fire_iter );
      restart_extra_state->set( fire_restart_entry_name , *timestep , std::move(p.m_data) );
    }
  };

  struct RestoreFireRestartState : public OperatorNode
  {
    ADD_SLOT( RestartExtraState , restart_extra_state , INPUT , OPTIONAL , DocString{"integrator state read from the restart file"} );
    ADD_SLOT( double            , fire_dt             , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( double            , fire_alpha          , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( long              , fire_n_ppos         , INPUT_OUTPUT , 0 );
    ADD_SLOT( long              , fire_n_pneg         , INPUT_OUTPUT , 0 );
    ADD_SLOT( long              , fire_iter           , INPUT_OUTPUT , 0 );
    ADD_SLOT( bool              , fire_state_restored , INPUT_OUTPUT , false , DocString{"true if the state was restored: velocities read from the restart file are then kept"} );

    inline void execute () override final
    {
      *fire_state_restored = false;
      const RestartExtraState::Entry* entry = nullptr;
      if( restart_extra_state.has_value() ) entry = restart_extra_state->find( fire_restart_entry_name );
      if( entry == nullptr ) { ldbg << "No FIRE state to restore" << std::endl; return; }
      RestartExtraState::Unpacker u { entry->m_data };
      const auto version = u.get<uint32_t>();
      const double dt = u.get<double>(); const double alpha = u.get<double>();
      const long n_ppos = u.get<long>(); const long n_pneg = u.get<long>(); const long iter = u.get<long>();
      if( version != minimizer_restart_version || ! u.ok() )
      {
        lerr << "WARNING: FIRE state of the restart file not used (unsupported version or corrupted data)" << std::endl;
        return;
      }
      *fire_dt = dt; *fire_alpha = alpha; *fire_n_ppos = n_ppos; *fire_n_pneg = n_pneg; *fire_iter = iter;
      *fire_state_restored = true;
      lout << "FIRE state restored from restart file: dt=" << dt << " alpha=" << alpha << " n_ppos=" << n_ppos
           << " n_pneg=" << n_pneg << " iter=" << iter << std::endl;
    }
  };

  struct SaveCGRestartState : public OperatorNode
  {
    ADD_SLOT( double            , alpha               , INPUT , REQUIRED );
    ADD_SLOT( double            , force_sqnorm_prev   , INPUT , 0.0 );
    ADD_SLOT( long              , iters_since_restart , INPUT , 0 );
    ADD_SLOT( long              , timestep            , INPUT , REQUIRED );
    ADD_SLOT( RestartExtraState , restart_extra_state , INPUT_OUTPUT , RestartExtraState{} );

    inline void execute () override final
    {
      RestartExtraState::Packer p;
      p.put( minimizer_restart_version );
      p.put( *alpha ); p.put( *force_sqnorm_prev ); p.put( *iters_since_restart );
      restart_extra_state->set( cg_restart_entry_name , *timestep , std::move(p.m_data) );
    }
  };

  struct RestoreCGRestartState : public OperatorNode
  {
    ADD_SLOT( RestartExtraState , restart_extra_state , INPUT , OPTIONAL , DocString{"integrator state read from the restart file"} );
    ADD_SLOT( double            , alpha               , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( double            , force_sqnorm_prev   , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( long              , iters_since_restart , INPUT_OUTPUT , 0 );

    inline void execute () override final
    {
      const RestartExtraState::Entry* entry = nullptr;
      if( restart_extra_state.has_value() ) entry = restart_extra_state->find( cg_restart_entry_name );
      if( entry == nullptr ) { ldbg << "No conjugate-gradient state to restore" << std::endl; return; }
      RestartExtraState::Unpacker u { entry->m_data };
      const auto version = u.get<uint32_t>();
      const double a = u.get<double>(); const double fprev = u.get<double>(); const long iters = u.get<long>();
      if( version != minimizer_restart_version || ! u.ok() )
      {
        lerr << "WARNING: conjugate-gradient state of the restart file not used (unsupported version or corrupted data)" << std::endl;
        return;
      }
      *alpha = a; *force_sqnorm_prev = fprev; *iters_since_restart = iters;
      lout << "Conjugate-gradient state restored from restart file: alpha=" << a << " force_sqnorm_prev=" << fprev
           << " iters_since_restart=" << iters << std::endl;
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(minimizer_restart_state)
  {
    OperatorNodeFactory::instance()->register_factory( "save_fire_restart_state", make_compatible_operator< SaveFireRestartState > );
    OperatorNodeFactory::instance()->register_factory( "restore_fire_restart_state", make_compatible_operator< RestoreFireRestartState > );
    OperatorNodeFactory::instance()->register_factory( "save_cg_restart_state", make_compatible_operator< SaveCGRestartState > );
    OperatorNodeFactory::instance()->register_factory( "restore_cg_restart_state", make_compatible_operator< RestoreCGRestartState > );
  }

}

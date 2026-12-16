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
#include <exaStamp/thermo_state/thermodynamic_state.h>

#include <cmath>

namespace exaStamp
{
  using namespace exanb;

  // acc += w * s, for every stored quantity of the thermodynamic state
  static inline void thermodynamic_state_axpy( ThermodynamicState& acc , const ThermodynamicState& s , double w , double& particle_count )
  {
    acc.set_virial( acc.virial() + w * s.virial() );
    acc.set_ke_tensor( acc.ke_tensor() + w * s.ke_tensor() );
    acc.set_pressure( acc.pressure() + w * s.pressure() );
    acc.set_pressurebis( acc.pressurebis() + w * s.pressurebis() );
    acc.set_deviator( acc.deviator() + w * s.deviator() );
    acc.set_vonmises( acc.vonmises() + w * s.vonmises() );
    acc.set_kinetic_energy( acc.kinetic_energy() + w * s.kinetic_energy() );
    acc.set_rotational_energy( acc.rotational_energy() + w * s.rotational_energy() );
    acc.set_temperature( acc.temperature() + w * s.temperature() );
    acc.set_kinetic_temperature( acc.kinetic_temperature() + w * s.kinetic_temperature() );
    acc.set_rotational_temperature( acc.rotational_temperature() + w * s.rotational_temperature() );
    acc.set_kinetic_momentum( acc.kinetic_momentum() + w * s.kinetic_momentum() );
    acc.set_ndof( acc.ndof() + w * s.ndof() );
    acc.set_potential_energy( acc.potential_energy() + w * s.potential_energy() );
    acc.set_internal_energy( acc.internal_energy() + w * s.internal_energy() );
    acc.set_chemical_energy( acc.chemical_energy() + w * s.chemical_energy() );
    acc.set_mass( acc.mass() + w * s.mass() );
    acc.set_volume( acc.volume() + w * s.volume() );
    particle_count += w * double( s.particle_count() );
  }

  // Time average of the thermodynamic state over windows of `samples` successive calls (block average).
  struct AverageThermodynamicStateNode : public OperatorNode
  {
    ADD_SLOT( ThermodynamicState , thermodynamic_state         , INPUT , REQUIRED , DocString{"state sampled at each call"} );
    ADD_SLOT( long               , samples                     , INPUT , 10 , DocString{"number of samples per average"} );
    ADD_SLOT( ThermodynamicState , thermodynamic_state_average , OUTPUT , DocString{"average of the last complete window"} );
    ADD_SLOT( bool               , thermodynamic_state_average_ready , OUTPUT , false , DocString{"true when this call completed a window (thermodynamic_state_average just updated)"} );
    ADD_SLOT( bool               , thermodynamic_state_average_first , OUTPUT , false , DocString{"true when the window just completed is the first one (e.g. to print a header)"} );

    ThermodynamicState m_sum = {};
    double m_particle_count = 0.0;
    long m_count = 0;
    long m_windows = 0;

    inline void execute () override final
    {
      if( *samples < 1 )
      {
        fatal_error() << "average_thermodynamic_state: samples must be at least 1, got " << *samples << std::endl;
      }

      thermodynamic_state_axpy( m_sum , *thermodynamic_state , 1.0 , m_particle_count );
      ++ m_count;

      *thermodynamic_state_average_ready = false;
      *thermodynamic_state_average_first = false;
      if( m_count < *samples ) return;

      ThermodynamicState avg = {};
      double particle_count = 0.0;
      thermodynamic_state_axpy( avg , m_sum , 1.0 / double(m_count) , particle_count );
      avg.set_particle_count( static_cast<size_t>( std::llround( m_particle_count / double(m_count) ) ) );
      *thermodynamic_state_average = avg;
      *thermodynamic_state_average_ready = true;
      *thermodynamic_state_average_first = ( m_windows == 0 );
      ++ m_windows;

      m_sum = ThermodynamicState{};
      m_particle_count = 0.0;
      m_count = 0;
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Block average of the thermodynamic state: each call adds thermodynamic_state to the current window; every
`samples` calls, thermodynamic_state_average receives the mean of the window (every quantity averaged,
particle count rounded) and thermodynamic_state_average_ready is true for that call only.
Derived quantities printed from the average (temperature, pressure, ...) are those of the averaged sums.

The thermostate_average hook of config_thermostate.msp does this at simulation_thermostate_average_frequency
and writes thermodynamic_state_average.csv; set thermostate_average_samples for the window size, e.g.:
  global:
    simulation_thermostate_average_frequency: 10   # sample every 10 steps
    thermostate_average_samples: 100               # one averaged line every 1000 steps

example (direct use):
  - simulation_thermodynamic_state
  - average_thermodynamic_state: { samples: 50 }
)EOF";
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(average_thermodynamic_state)
  {
    OperatorNodeFactory::instance()->register_factory( "average_thermodynamic_state", make_simple_operator< AverageThermodynamicStateNode > );
  }

}

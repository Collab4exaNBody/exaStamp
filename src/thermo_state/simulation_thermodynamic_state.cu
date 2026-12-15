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
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid_fields.h>
#include <exaStamp/thermo_reduce.h>

#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  // Thermodynamic state of the whole system (atoms), computed on the GPU when available (reduce_cell_particles).
  // Particles of the groups listed in exclude_groups are left out (e.g. frozen particles).
  template<
    class GridT ,
    class = AssertGridHasFields< GridT, field::_vx, field::_vy, field::_vz >
    >
  struct ThermodynamicStateNode : public OperatorNode
  {
    ADD_SLOT( MPI_Comm           , mpi                 , INPUT , MPI_COMM_WORLD);
    ADD_SLOT( GridT              , grid                , INPUT , REQUIRED);
    ADD_SLOT( Domain             , domain              , INPUT , REQUIRED);
    ADD_SLOT( ParticleSpecies    , species             , INPUT , REQUIRED);
    ADD_SLOT( double             , potential_energy_shift , INPUT , 0.0 );
    ADD_SLOT( ParticleGroups     , particle_groups     , INPUT , OPTIONAL );
    ADD_SLOT( std::vector<std::string> , exclude_groups , INPUT , std::vector<std::string>{} , DocString{"particle groups (see particle_group) left out of the thermodynamic state, e.g. frozen particles"} );
    ADD_SLOT( ThermodynamicState , thermodynamic_state , OUTPUT );

    ThermoTypeTables m_tables;
    ThermoGroupIdCache m_exclude;

    inline void execute () override final
    {
      m_tables.update( *species );

      ThermoParticleFilter filter = {};
      if( ! exclude_groups->empty() )
      {
        filter.m_use_exclude = true;
        filter.m_exclude = m_exclude.view( particle_groups.has_value() ? particle_groups.get_pointer() : nullptr , *exclude_groups , "simulation_thermodynamic_state" );
      }

      ThermoSums sums = thermo_reduce_local<ThermoReduceMode::ATOMS>( *grid , m_tables , filter , parallel_execution_context() , "simulation_thermodynamic_state" );
      thermo_sums_allreduce( &sums , 1 , *mpi );
      thermo_sums_to_state( sums , thermo_domain_volume(*domain) , *potential_energy_shift , *thermodynamic_state );
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Computes the thermodynamic state of the system (mass, momentum, kinetic and potential energies, temperature,
virial, pressure and stress) from per-particle data. Runs on the GPU when available.

exclude_groups: particle groups (see particle_group) left out of every sum, e.g. frozen or imposed-velocity
particles. Temperature and degrees of freedom then count only the other particles. Pressure and stress keep the
whole box volume and include only the virial of the remaining particles.

example:
  simulation_thermodynamic_state: { exclude_groups: [ PISTON ] }
)EOF";
    }
  };

  template<class GridT> using ThermodynamicStateNodeTmpl = ThermodynamicStateNode<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(simulation_thermodynamic_state)
  {
   OperatorNodeFactory::instance()->register_factory( "simulation_thermodynamic_state", make_grid_variant_operator< ThermodynamicStateNodeTmpl > );
  }

}

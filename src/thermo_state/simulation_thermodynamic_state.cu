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
  // groups: only the members of these particle groups are counted; exclude_groups: left out (e.g. frozen particles).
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
    ADD_SLOT( std::vector<std::string> , groups , INPUT , std::vector<std::string>{} , DocString{"if not empty, only the members of these particle groups (see particle_group) are counted"} );
    ADD_SLOT( std::vector<std::string> , exclude_groups , INPUT , std::vector<std::string>{} , DocString{"particle groups (see particle_group) left out of the thermodynamic state, e.g. frozen particles"} );
    ADD_SLOT( ParticleRegions    , particle_regions    , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG  , region              , INPUT , OPTIONAL , DocString{"keep only the particles inside this region expression (see particle_regions)"} );
    ADD_SLOT( ThermodynamicState , thermodynamic_state , OUTPUT );

    ThermoTypeTables m_tables;
    ThermoGroupIdCache m_include;
    ThermoGroupIdCache m_exclude;

    inline void execute () override final
    {
      static const char* caller = "simulation_thermodynamic_state";
      if constexpr ( ! GridHasField<GridT,field::_virial>::value )
      {
        static bool virial_warning_done = false; // once per run, for all the instances of this operator
        if( ! virial_warning_done && grid->number_of_particles() > 0 )
        {
          virial_warning_done = true;
          lout << "Warning: " << caller << ": no per-particle virial with this grid flavor, pressure and stress only have their kinetic part. "
               << "If they matter, use a flavor with the virial field, e.g. grid_flavor_full." << std::endl;
        }
      }
      m_tables.update( *species );
      const ThermoParticleFilter filter = thermo_make_filter( m_include , *groups , m_exclude , particle_groups.has_value() ? particle_groups.get_pointer() : nullptr , *exclude_groups ,
                                                              region.has_value() ? region.get_pointer() : nullptr ,
                                                              particle_regions.has_value() ? particle_regions.get_pointer() : nullptr , caller );

      ThermoSums sums = thermo_reduce_local<ThermoReduceMode::ATOMS>( *grid , m_tables , filter , parallel_execution_context() , caller );
      thermo_sums_allreduce<ThermoReduceMode::ATOMS>( &sums , 1 , *mpi );
      thermo_sums_to_state( sums , thermo_domain_volume(*domain) , *potential_energy_shift , *thermodynamic_state );
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Computes the thermodynamic state of the system (mass, momentum, kinetic and potential energies, temperature,
virial, pressure and stress) from per-particle data. Runs on the GPU when available.

The virial is summed from the virial field of the grid. Flavors without this field (e.g. grid_flavor_multimat) have no virial:
pressure and stress only have their kinetic part, and a warning is printed once.

groups: if not empty, only the members of these particle groups (see particle_group) are counted (a particle
in any of them counts once). Same conventions as exclude_groups below.
exclude_groups: particle groups (see particle_group) left out of every sum, e.g. frozen or imposed-velocity
particles. Temperature and degrees of freedom then count only the other particles. Pressure and stress keep the
whole box volume and include only the virial of the remaining particles.

region: region expression (see particle_regions); only the particles inside it are counted, with the same
conventions as exclude_groups (whole box volume for pressure and stress).

Thermostats (berendsen_thermostat, langevin_thermostat, the Nose-Hoover scale_v) do not read groups or
exclude_groups: they act on every particle, or on their own region. When the excluded particles move
(e.g. an imposed-velocity piston), give the thermostat a region that leaves them out, or freeze them
(freeze_particles), otherwise their velocities are rescaled with a temperature they do not contribute to.
example:
  simulation_thermodynamic_state: { exclude_groups: [ PISTON ] }
  simulation_thermodynamic_state: { groups: [ SAMPLE ] , exclude_groups: [ WALL ] }
  simulation_thermodynamic_state: { region: "SAMPLE and not WALL" }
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

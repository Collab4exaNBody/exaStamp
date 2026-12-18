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
#include <exaStamp/thermo_state/thermodynamic_state_subsets.h>

#include <mpi.h>
#include <cctype>

namespace exaStamp
{
  using namespace exanb;

  // Thermodynamic state of particle subsets: one per species and/or one per particle group.
  // One reduce_cell_particles pass per subset (GPU when available), one MPI_Allreduce for all subsets.
  template<
    class GridT ,
    class = AssertGridHasFields< GridT, field::_vx, field::_vy, field::_vz >
    >
  struct ThermodynamicStateSubsetsNode : public OperatorNode
  {
    using CellParticles = typename GridT::CellParticles;
    static constexpr bool is_rigid_mol = CellParticles::template HasField<field::_angmom>::value && CellParticles::template HasField<field::_orient>::value;

    ADD_SLOT( MPI_Comm           , mpi                 , INPUT , MPI_COMM_WORLD);
    ADD_SLOT( GridT              , grid                , INPUT , REQUIRED);
    ADD_SLOT( Domain             , domain              , INPUT , REQUIRED);
    ADD_SLOT( ParticleSpecies    , species             , INPUT , REQUIRED);
    ADD_SLOT( ParticleGroups     , particle_groups     , INPUT , OPTIONAL );
    ADD_SLOT( bool               , per_species         , INPUT , false , DocString{"one subset per species"} );
    ADD_SLOT( std::vector<std::string> , groups        , INPUT , std::vector<std::string>{} , DocString{"one subset per particle group (see particle_group)"} );
    ADD_SLOT( std::vector<std::string> , exclude_groups , INPUT , std::vector<std::string>{} , DocString{"particle groups left out of every subset, e.g. frozen particles"} );
    ADD_SLOT( ParticleRegions    , particle_regions    , INPUT , OPTIONAL );
    ADD_SLOT( std::vector<ParticleRegionCSG> , regions , INPUT , std::vector<ParticleRegionCSG>{} , DocString{"one subset per region expression (see particle_regions)"} );
    ADD_SLOT( ThermodynamicStateSubsets , thermodynamic_state_subsets , OUTPUT );

    ThermoTypeTables m_tables;
    ThermoGroupIdCache m_exclude;

    static constexpr ThermoReduceMode Mode = is_rigid_mol ? ThermoReduceMode::RIGIDMOL : ThermoReduceMode::ATOMS;

    // subset name usable in a file name: region expressions may contain spaces and operators
    static inline std::string subset_name( const std::string& s )
    {
      std::string n = s;
      for(auto& c : n) { if( ! std::isalnum( static_cast<unsigned char>(c) ) && c != '-' && c != '_' ) c = '_'; }
      return n;
    }

    inline void execute () override final
    {
      static const char* caller = "thermodynamic_state_subsets";
      m_tables.update( *species );
      const ParticleGroups* pgroups = particle_groups.has_value() ? particle_groups.get_pointer() : nullptr;
      const ParticleRegions* pregions = particle_regions.has_value() ? particle_regions.get_pointer() : nullptr;

      ThermoParticleFilter base = {};
      if( ! exclude_groups->empty() )
      {
        base.m_use_exclude = true;
        base.m_exclude = m_exclude.view( pgroups , *exclude_groups , caller );
      }

      // subset list: species first (summed THERMO_MAX_TYPE_SLOTS types per pass), then groups and regions (one pass each)
      std::vector<std::string> names;
      std::vector<ThermoParticleFilter> filters;
      const size_t n_species = *per_species ? species->size() : 0;
      for(size_t t=0;t<n_species;t++) { names.push_back( species->at(t).name() ); }
      for(const auto& gname : *groups)
      {
        if( pgroups == nullptr || pgroups->find(gname) == pgroups->end() )
        {
          fatal_error() << caller << ": particle group '" << gname << "' is not defined (see particle_group)" << std::endl;
        }
        ThermoParticleFilter f = base;
        f.m_use_include = true;
        f.m_include = make_particle_group_view( pgroups->at(gname) );
        names.push_back( gname );
        filters.push_back( f );
      }
      for(auto& r : *regions)
      {
        ThermoParticleFilter f = base;
        f.m_use_region = true;
        f.m_region = thermo_region_view( r , pregions , caller );
        names.push_back( subset_name( r.m_user_expr ) );
        filters.push_back( f );
      }

      std::vector<ThermoSums> sums( n_species + filters.size() );
      if( n_species > 0 )
      {
        thermo_reduce_local_per_type<Mode>( *grid , m_tables , base , n_species , sums.data() , [this](){ return parallel_execution_context(); } , caller );
      }
      for(size_t i=0;i<filters.size();i++)
      {
        sums[n_species+i] = thermo_reduce_local<Mode>( *grid , m_tables , filters[i] , parallel_execution_context() , caller );
      }
      thermo_sums_allreduce<Mode>( sums.data() , sums.size() , *mpi );

      const double volume = thermo_domain_volume( *domain );
      thermodynamic_state_subsets->m_names = names;
      thermodynamic_state_subsets->m_states.assign( sums.size() , ThermodynamicState{} );
      for(size_t i=0;i<sums.size();i++)
      {
        if constexpr ( is_rigid_mol ) thermo_sums_to_state_rigidmol( sums[i] , volume , 0.0 , thermodynamic_state_subsets->m_states[i] );
        else                          thermo_sums_to_state( sums[i] , volume , 0.0 , thermodynamic_state_subsets->m_states[i] );
      }
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Computes a thermodynamic state (same quantities as simulation_thermodynamic_state) for subsets of the particles:
one per species (per_species: true), one per particle group (groups, see particle_group) and/or one per region
expression (regions, see particle_regions). A particle in several groups or regions counts in each of them.
Runs on the GPU when available: species are summed 3 per pass, groups and regions take one pass each.
A region subset is named after its expression, characters other than letters, digits, '-' and '_' replaced by '_'.

Conventions for a subset:
- temperature: kinetic energy in the subset's own center of mass frame, N_subset-1 degrees of freedom per axis.
- pressure and stress: subset's kinetic and virial contributions over the whole box volume (partial stress), so
  that species subsets add up to the total.
- potential energy: sum of the subset particles' energies (potential_energy_shift is not applied).

Use print_thermodynamic_state_subsets / dump_thermodynamic_state_subsets for output, or the thermostate_subsets
trigger of config_thermostate.msp (set simulation_thermostate_subsets_frequency).

example:
  thermodynamic_state_subsets: { per_species: true , groups: [ PISTON , SAMPLE ] , exclude_groups: [ WALL ] }
  thermodynamic_state_subsets: { regions: [ TOP , "BOX and not TOP" ] }   # subsets TOP and BOX_and_not_TOP
)EOF";
    }
  };

  template<class GridT> using ThermodynamicStateSubsetsNodeTmpl = ThermodynamicStateSubsetsNode<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(thermodynamic_state_subsets)
  {
   OperatorNodeFactory::instance()->register_factory( "thermodynamic_state_subsets", make_grid_variant_operator< ThermodynamicStateSubsetsNodeTmpl > );
  }

}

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
#include <exanb/compute/compute_cell_particles.h>
#include <onika/memory/allocator.h>
#include <exaStamp/particle_noise.h>
#include <mpi.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <onika/physics/units.h>
#include <onika/physics/constants.h>
#include <onika/physics/units.h>
#include <onika/physics/units.h>
#include <onika/math/basic_types_yaml.h>
#include <exaStamp/particle_species/particle_specie_yaml.h>
#include <exaStamp/unit_system.h>
#include <exanb/core/domain.h>

#include <yaml-cpp/yaml.h>
#include <exaStamp/yaml_check_keys.h>
#include <string>

namespace exaStamp
{
  struct MaterialLangevin
  {
    double gamma = 0.1;
    double T = 0.0;
    double mass = 0.0;
    std::string type;
  };

}

namespace YAML
{
  template<> struct convert< exaStamp::MaterialLangevin >
  {
    static inline bool decode(const Node& node, exaStamp::MaterialLangevin& v)
    {
      using onika::physics::Quantity;
      
      if( ! node.IsMap() ) return false;
      exaStamp::check_yaml_keys( node , { "T", "gamma", "type" } , "material Langevin thermostat" );
      if( ! node["gamma"] ) return false;
      if( ! node["T"] ) return false;
      if( ! node["type"] ) return false;

      v.gamma = node["gamma"].as<Quantity>().convert();
      v.T = node["T"].as<Quantity>().convert();
      v.mass = 0.0;
      v.type = node["type"].as<std::string>();      
      return true;
    }
  };
}


namespace exaStamp
{
  using namespace exanb;

  // per species parameters, device-accessible. mass==0 for species without a thermostat
  struct MaterialLangevinParams
  {
    double mass = 0.0;
    double gamma = 0.1;
    double T = 0.0;
  };

  // F += - (m / gamma) v + sqrt( 2 k T m / (dt gamma) ) * N(0,1), with per species gamma and T
  struct MaterialLangevinForceFunctor
  {
    const MaterialLangevinParams* __restrict__ m_params = nullptr;
    ParticleNoise m_noise;
    double m_k2_dt = 0.0; // 2 k / dt

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t id, ParticleTypeInt type, double vx, double vy, double vz, double& fx, double& fy, double& fz ) const
    {
      const MaterialLangevinParams p = m_params[type];
      if( p.mass == 0.0 ) return;
      const double sigma = sqrt( m_k2_dt * p.T * p.mass / p.gamma );
      fx +=  /* Ff */ - ( p.mass / p.gamma ) * vx  +  /* Fr */ m_noise.gauss(id,0) * sigma ;
      fy +=  /* Ff */ - ( p.mass / p.gamma ) * vy  +  /* Fr */ m_noise.gauss(id,1) * sigma ;
      fz +=  /* Ff */ - ( p.mass / p.gamma ) * vz  +  /* Fr */ m_noise.gauss(id,2) * sigma ;
    }
  };
}

namespace exanb
{
  template<> struct ComputeCellParticlesTraits<exaStamp::MaterialLangevinForceFunctor>
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };
}

namespace exaStamp
{
  using namespace exanb;

  template<
    class GridT ,
    class = AssertGridHasFields< GridT, field::_id, field::_fx, field::_fy, field::_fz, field::_vx, field::_vy, field::_vz, field::_type >
    >
  class MaterialLangevinThermostat : public OperatorNode
  {
    ADD_SLOT( MPI_Comm       , mpi     , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT          , grid    , INPUT_OUTPUT);
    ADD_SLOT( Domain         , domain  , INPUT );
    ADD_SLOT( ParticleSpecies, species , INPUT , REQUIRED );
    ADD_SLOT( double         , dt      , INPUT , REQUIRED );
    ADD_SLOT( long           , timestep , INPUT , REQUIRED );
    ADD_SLOT( std::vector<MaterialLangevin> , matlangevin , INPUT , REQUIRED );
    ADD_SLOT( size_t         , seed    , INPUT , OPTIONAL , DocString{"random seed. if not set, drawn at the first call (0 with deterministic_noise)"} );
    ADD_SLOT( bool             , deterministic_noise , INPUT , false );

    ParticleNoiseSeed m_seed;
    onika::memory::CudaMMVector<MaterialLangevinParams> m_params;

  public:

    inline void execute ()  override final
    {
      const double k = onika::physics::make_quantity( onika::physics::boltzmann, "J/K" ).convert();

      ldbg << "per material langevin: dt="<<*dt<<std::endl;

      std::map< std::string ,  MaterialLangevin > map_langevin;
      for(const auto& l : *matlangevin)
      {
        map_langevin[ l.type ] = MaterialLangevin{ l.gamma, l.T };
      }

      const size_t nSpecies = species->size();
      m_params.assign( nSpecies , MaterialLangevinParams{} );
      for(size_t i=0;i<nSpecies;i++)
      {
        auto it = map_langevin.find( species->at(i).name() );
        if( it != map_langevin.end() )
        {
          m_params[i] = MaterialLangevinParams{ species->at(i).m_mass , it->second.gamma , it->second.T };
          ldbg<<"\t"<<species->at(i).name()<<" : gamma="<<m_params[i].gamma<<", T="<<m_params[i].T<<", mass="<<m_params[i].mass<<std::endl;
        }
      }

      if( grid->number_of_cells() == 0 ) return;

      const uint64_t noise_seed = m_seed.get( *mpi , seed.has_value() , seed.has_value() ? *seed : 0 , *deterministic_noise );
      MaterialLangevinForceFunctor func = { m_params.data() , make_particle_noise( noise_seed , NOISE_STREAM_MATERIAL_LANGEVIN , *timestep ) , 2.0 * k / (*dt) };
      field_accessor_tuple_from_field_set_t< FieldSet<field::_id,field::_type,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz> > cp_fields = {};
      compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
    }

    inline void yaml_initialize(const YAML::Node& node) override final
    {
      YAML::Node tmp;
      if( node.IsSequence() )
      {
        tmp["matlangevin"] = node;
      }
      else { tmp = node; }
      this->OperatorNode::yaml_initialize( tmp );
    }

    // -----------------------------------------------
    // -----------------------------------------------
    inline std::string documentation() const override final
    {
      return R"EOF(
Apply a langevin thermostat on particles.
if a single value is given as the node description, it is understood as the T parameter (temperature)

Uses formulation as in LAMMPS documentation :
=============================================
Apply a Langevin thermostat as described in (Schneider) to a group of atoms which models an interaction with a background implicit solvent. Used with fix nve, this command performs Brownian dynamics (BD), since the total force on each atom will have the form:
F = Fc + Ff + Fr
Ff = - (m / damp) v
Fr is proportional to sqrt(Kb T m / (dt damp))
Fc is the conservative force computed via the usual inter-particle interactions (pair_style, bond_style, etc).
The Ff and Fr terms are added by this fix on a per-particle basis. See the pair_style dpd/tstat command for a thermostatting option that adds similar terms on a pairwise basis to pairs of interacting particles.
Ff is a frictional drag or viscous damping term proportional to the particle’s velocity. The proportionality constant for each atom is computed as m/damp, where m is the mass of the particle and damp is the damping factor specified by the user.
Fr is a force due to solvent atoms at a temperature T randomly bumping into the particle. As derived from the fluctuation/dissipation theorem, its magnitude as shown above is proportional to sqrt(Kb T m / dt damp), where Kb is the Boltzmann constant, T is the desired temperature, m is the mass of the particle, dt is the timestep size, and damp is the damping factor. Random numbers are used to randomize the direction and magnitude of this force as described in (Dunweg), where a uniform random number is used (instead of a Gaussian random number) for speed.

exemple 1:
==========
langevin_thermostat: 500 K

exemple 2:
==========
langevin_thermostat:
  T: 800 K
  gamma: 0.25

The random force uses the stateless per-particle generator of langevin_thermostat (seed, timestep, particle id):
set 'seed' to get the same noise after a restart; deterministic_noise: true uses seed 0.

Note: do not process particles in ghost layers.
)EOF";
    }

  };

  template<class GridT> using MaterialLangevinThermostatTmpl = MaterialLangevinThermostat<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(material_thermostat)
  {
   OperatorNodeFactory::instance()->register_factory(
    "material_langevin_thermostat",
    make_grid_variant_operator< MaterialLangevinThermostatTmpl >
    );
  }

}

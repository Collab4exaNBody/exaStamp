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
#include <exaStamp/particle_species/particle_specie.h>
#include <onika/physics/units.h>
#include <onika/physics/constants.h>
#include <exanb/grid_cell_particles/particle_region.h>
#include <exaStamp/unit_system.h>
#include <exaStamp/particle_noise.h>
#include <exanb/core/domain.h>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  // F += - (m / gamma) v + sqrt( 2 k T m / (dt gamma) ) * N(0,1), for particles in the region
  struct LangevinForceFunctor
  {
    const ParticleSpecie* __restrict__ m_species = nullptr;
    ParticleRegionCSGShallowCopy m_region;
    ParticleNoise m_noise;
    double m_gamma = 0.1;
    double m_kT2_dt = 0.0; // 2 k T / dt

    ONIKA_HOST_DEVICE_FUNC inline void apply( double mass, double rx, double ry, double rz, uint64_t id,
                                              double vx, double vy, double vz, double& fx, double& fy, double& fz ) const
    {
      if( m_region.contains( Vec3d{rx,ry,rz} , id ) )
      {
        const double sigma = sqrt( m_kT2_dt * mass / m_gamma );
        fx +=  /* Ff */ - ( mass / m_gamma ) * vx  +  /* Fr */ m_noise.gauss(id,0) * sigma ;
        fy +=  /* Ff */ - ( mass / m_gamma ) * vy  +  /* Fr */ m_noise.gauss(id,1) * sigma ;
        fz +=  /* Ff */ - ( mass / m_gamma ) * vz  +  /* Fr */ m_noise.gauss(id,2) * sigma ;
      }
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double rx, double ry, double rz, uint64_t id, ParticleTypeInt type,
                                                     double vx, double vy, double vz, double& fx, double& fy, double& fz ) const
    {
      apply( m_species[type].m_mass, rx,ry,rz, id, vx,vy,vz, fx,fy,fz );
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double rx, double ry, double rz, uint64_t id,
                                                     double vx, double vy, double vz, double& fx, double& fy, double& fz ) const
    {
      apply( m_species[0].m_mass, rx,ry,rz, id, vx,vy,vz, fx,fy,fz );
    }
  };
}

namespace exanb
{
  template<> struct ComputeCellParticlesTraits<exaStamp::LangevinForceFunctor>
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
    class = AssertGridHasFields< GridT, field::_rx, field::_ry, field::_rz, field::_id, field::_fx, field::_fy, field::_fz, field::_vx, field::_vy, field::_vz >
    >
  class LangevinThermostatNode : public OperatorNode
  {
    // compile time constant indicating if grid has type field
    using has_type_field_t = typename GridT::CellParticles::template HasField < field::_type > ;
    static constexpr bool has_type_field = has_type_field_t::value;

    using TimeVec = std::vector<double>;
    using TempVec = std::vector<double>;

    ADD_SLOT( MPI_Comm       , mpi     , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT          , grid    , INPUT_OUTPUT);
    ADD_SLOT( Domain , domain    , INPUT );
    ADD_SLOT( ParticleSpecies, species , INPUT , REQUIRED );
    ADD_SLOT( double         , dt      , INPUT , REQUIRED );
    ADD_SLOT( long           , timestep     , INPUT , REQUIRED );
    ADD_SLOT( long           , max_iteration , INPUT , REQUIRED );    
    ADD_SLOT( long           , start_iteration , INPUT , 0 );    
    ADD_SLOT( ParticleRegions   , particle_regions , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG , thermostat_region           , INPUT , OPTIONAL );
    ADD_SLOT( double         , gamma   , INPUT , 0.1 );
    ADD_SLOT( size_t         , seed    , INPUT , OPTIONAL , DocString{"random seed. if not set, drawn at the first call (0 with deterministic_noise)"} );
    ADD_SLOT( double         , T       , INPUT , OPTIONAL );
    ADD_SLOT( double         , Tstart  , INPUT , OPTIONAL );
    ADD_SLOT( double         , Tstop   , INPUT , OPTIONAL );
    ADD_SLOT( TimeVec        , tserie  , INPUT , OPTIONAL );
    ADD_SLOT( TempVec        , Tserie  , INPUT , OPTIONAL );
    ADD_SLOT( bool             , deterministic_noise , INPUT , false );

    ParticleNoiseSeed m_seed;
    
    template<typename YFunc>
    static inline double interpolate( const std::vector<double>& X , double ix, YFunc yfunc )
    {
      assert( std::is_sorted( X.begin() , X.end() ) );
      size_t N = X.size();
      
      if( N == 0 )
      {
        return 0.0;
      }
      if( N == 1 )
      {
        return yfunc(0);
      }
      if( ix < X[0] )
      {
        return yfunc(0);
      }
      
      size_t k = 0;
      while( ix > X[k+1] && k<(N-2) ) { ++k; }
      
      if( ix > X[k+1] )
      {
        return yfunc(k+1);
      }

      double t = (ix - X[k]) / ( X[k+1] - X[k] );
      assert( t>=0 && t<=1.0 );

      return yfunc(k)*(1.-t) + yfunc(k+1)*t;
    }
    
  public:

    // -----------------------------------------------
    // -----------------------------------------------
    inline void execute ()  override final
    {
      const double k = onika::physics::make_quantity( onika::physics::boltzmann, "J/K" ).convert();

      if( grid->number_of_cells() == 0 ) return;

      const double gamma       = *(this->gamma);
      double dt                = *(this->dt);
      ParticleSpecies& species = *(this->species);

      // Checking definition of target temperature
      bool constant_T = T.has_value();
      bool linear_T = Tstart.has_value() && Tstop.has_value();
      bool interpolated_T = tserie.has_value() && Tserie.has_value();
      if ( (constant_T && linear_T && interpolated_T) || (constant_T && linear_T) || (constant_T && interpolated_T) || (linear_T && interpolated_T)) {
        lerr << "Multiple definition of target temperature are provided" << std::endl;
        lout << "You must define the target temperature using one of the three following solutions:" << std::endl;
        lout << "langevin_thermostat:" << std::endl;
        lout << "  T: 300 K" << std::endl;
        lout << "  gamma: 0.1 ps" << std::endl;
        lout << "langevin_thermostat:" << std::endl;
        lout << "  Tstart: 300 K" << std::endl;
        lout << "  Tstop: 300 K" << std::endl;        
        lout << "  gamma: 0.1 ps" << std::endl;
        lout << "langevin_thermostat:" << std::endl;
        lout << "  tserie: [0, 1]" << std::endl;
        lout << "  Tserie: [300, 300]" << std::endl;        
        lout << "  gamma: 0.1 ps" << std::endl;
        std::abort();
      }

      // Getting target temperature      
      double Ttarget = 0.;
      if (constant_T) {
        Ttarget = *T;
      } else if (linear_T) {
        double delta = (*timestep)-(*start_iteration);
        double frac = delta/((*max_iteration) - (*start_iteration));
        Ttarget = *Tstart + frac * ( (*Tstop)-(*Tstart) );
      } else if (interpolated_T) {
        double tcurrent = dt * (*timestep);
        const TempVec& tempvec = *Tserie;        
        Ttarget = interpolate( *tserie , tcurrent , [&tempvec](size_t i)->double { return tempvec[i]; } );
      }
      ldbg << "langevin: gamma="<<gamma<<", T="<<Ttarget<<", dt="<<dt<<std::endl;
      
      const size_t nSpecies = species.size();
      if( !has_type_field && nSpecies>1 )
      {
        fatal_error() << "There are "<<nSpecies<<" atom species but grid has no type field"<<std::endl;
      }

      ParticleRegionCSGShallowCopy prcsg;
      if( thermostat_region.has_value() && !particle_regions.has_value() )
      {
        fatal_error() << "thermostat_region is defined, but particle_regions has no value" << std::endl;
      }        
      if( thermostat_region.has_value() && thermostat_region->m_nb_operands==0 )
      {
        thermostat_region->build_from_expression_string( particle_regions->data() , particle_regions->size() );
      }
      if( thermostat_region.has_value() ) prcsg = *thermostat_region;

      const uint64_t noise_seed = m_seed.get( *mpi , seed.has_value() , seed.has_value() ? *seed : 0 , *deterministic_noise );
      LangevinForceFunctor func = { species.data() , prcsg , make_particle_noise( noise_seed , NOISE_STREAM_LANGEVIN , *timestep ) , gamma , 2.0 * k * Ttarget / dt };

      if constexpr ( has_type_field )
      {
        field_accessor_tuple_from_field_set_t< FieldSet<field::_rx,field::_ry,field::_rz,field::_id,field::_type,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz> > cp_fields = {};
        compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
      }
      else
      {
        field_accessor_tuple_from_field_set_t< FieldSet<field::_rx,field::_ry,field::_rz,field::_id,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz> > cp_fields = {};
        compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
      }
    }

    inline void yaml_initialize(const YAML::Node& node) override final
    {
      YAML::Node tmp;
      if( node.IsScalar() )
      {
        tmp["T"] = node;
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

The random force uses a stateless per-particle generator (see exaStamp/particle_noise.h): it only depends on
seed, timestep and particle id, so results do not depend on thread count, MPI decomposition or particle order.
Set 'seed' to get the same noise after a restart; deterministic_noise: true uses seed 0.

Note: do not process particles in ghost layers.
)EOF";
    }

  };

  template<class GridT> using LangevinThermostatNodeTmpl = LangevinThermostatNode<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(langevin_thermostat)
  {
   OperatorNodeFactory::instance()->register_factory(
    "langevin_thermostat",
    make_grid_variant_operator< LangevinThermostatNodeTmpl >
    );
  }

}

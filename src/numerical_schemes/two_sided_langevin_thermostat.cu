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
#include <onika/memory/allocator.h>
#include <onika/cuda/cuda_math.h>
#include <exaStamp/particle_noise.h>
#include <exanb/core/domain.h>
#include <mpi.h>

#include <cfloat>

namespace exaStamp
{
  using namespace exanb;

  // Langevin force with gamma and T interpolated between two parameter sets, depending on the signed distance
  // to the nearest plane: F += - (m / gamma) v + sqrt( 2 k T m / (dt gamma) ) * N(0,1)
  struct TwoSidedLangevinForceFunctor
  {
    const ParticleSpecie* __restrict__ m_species = nullptr;
    const Plane3d* __restrict__ m_planes = nullptr;
    unsigned int m_nb_planes = 0;
    Mat3d m_xform;
    ParticleNoise m_noise;
    double m_inv_thickness = 1.0;
    double m_Ga = 0.1;
    double m_Gb = 0.1;
    double m_Ta = 0.0;
    double m_Tb = 0.0;
    double m_k2_dt = 0.0; // 2 k / dt

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double rx, double ry, double rz, uint64_t id, ParticleTypeInt type,
                                                     double vx, double vy, double vz, double& fx, double& fy, double& fz ) const
    {
      const double mass = m_species[ type ].m_mass;
      const Vec3d r = m_xform * Vec3d{ rx, ry, rz };

      double plane_dist = DBL_MAX;
      for(unsigned int p=0;p<m_nb_planes;p++)
      {
        plane_dist = onika::cuda::min( plane_dist , dot( r , m_planes[p].N ) + m_planes[p].D );
      }
      double t = plane_dist * m_inv_thickness;
      t = ( t < -1.0 ? -1.0 : ( t > 1.0 ? 1.0 : t ) ) * 0.5 + 0.5;

      const double gamma = (1.0-t) * m_Ga + t * m_Gb;
      const double T = (1.0-t) * m_Ta + t * m_Tb;
      const double sigma = sqrt( m_k2_dt * T * mass / gamma );

      fx +=  /* Ff */ - ( mass / gamma ) * vx  +  /* Fr */ m_noise.gauss(id,0) * sigma ;
      fy +=  /* Ff */ - ( mass / gamma ) * vy  +  /* Fr */ m_noise.gauss(id,1) * sigma ;
      fz +=  /* Ff */ - ( mass / gamma ) * vz  +  /* Fr */ m_noise.gauss(id,2) * sigma ;
    }
  };
}

namespace exanb
{
  template<> struct ComputeCellParticlesTraits<exaStamp::TwoSidedLangevinForceFunctor>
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
    class = AssertGridHasFields< GridT, field::_rx, field::_ry, field::_rz, field::_id, field::_type, field::_fx, field::_fy, field::_fz, field::_vx, field::_vy, field::_vz >
    >
  class TwoSidedLangevinThermostatNode : public OperatorNode
  {
    using PlanesVector = std::vector<Plane3d>;

    ADD_SLOT( MPI_Comm       , mpi       , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT          , grid      , INPUT_OUTPUT);
    ADD_SLOT( ParticleSpecies, species   , INPUT , REQUIRED );
    ADD_SLOT( std::string    , specy     , INPUT , OPTIONAL , DocString{"unused, kept for compatibility: masses come from the particle type"} );
    ADD_SLOT( double         , gamma_a   , INPUT , 0.1 );
    ADD_SLOT( double         , T_a       , INPUT , REQUIRED );
    ADD_SLOT( double         , gamma_b   , INPUT , 0.1 );
    ADD_SLOT( double         , T_b       , INPUT , REQUIRED );
    ADD_SLOT( double         , dt        , INPUT , REQUIRED );
    ADD_SLOT( long           , timestep  , INPUT , REQUIRED );

    ADD_SLOT( PlanesVector   , planes    , INPUT , PlanesVector( { Plane3d{ Vec3d{1.0,0.0,0.0} , 0.0 } } ) );

    ADD_SLOT( double         , thickness , INPUT , 1.0 );
    ADD_SLOT( Domain         , domain    , INPUT , REQUIRED );
    ADD_SLOT( size_t         , seed      , INPUT , OPTIONAL , DocString{"random seed. if not set, drawn at the first call (0 with deterministic_noise)"} );
    ADD_SLOT( bool             , deterministic_noise , INPUT , false );

    ParticleNoiseSeed m_seed;
    onika::memory::CudaMMVector<Plane3d> m_planes;

  public:

    inline void execute ()  override final
    {
      const double k = onika::physics::make_quantity( onika::physics::boltzmann, "J/K" ).convert();

      ldbg << "langevin: gamma_a="<<*gamma_a<<", Ta="<<*T_a<<", dt="<<*dt
           << ", gamma_b="<<*gamma_b<<", Tb="<<*T_b<<", planes:";
      for(const auto& p:*planes) ldbg<<" (N="<<p.N <<" D="<<p.D<<")";
      ldbg<<std::endl;

      if( grid->number_of_cells() == 0 ) return;

      m_planes.assign( planes->begin() , planes->end() );

      const uint64_t noise_seed = m_seed.get( *mpi , seed.has_value() , seed.has_value() ? *seed : 0 , *deterministic_noise );
      TwoSidedLangevinForceFunctor func = {};
      func.m_species = species->data();
      func.m_planes = m_planes.data();
      func.m_nb_planes = m_planes.size();
      func.m_xform = domain->xform();
      func.m_noise = make_particle_noise( noise_seed , NOISE_STREAM_TWO_SIDED_LANGEVIN , *timestep );
      func.m_inv_thickness = 1.0 / (*thickness);
      func.m_Ga = *gamma_a;
      func.m_Gb = *gamma_b;
      func.m_Ta = *T_a;
      func.m_Tb = *T_b;
      func.m_k2_dt = 2.0 * k / (*dt);

      field_accessor_tuple_from_field_set_t< FieldSet<field::_rx,field::_ry,field::_rz,field::_id,field::_type,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz> > cp_fields = {};
      compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Apply a langevin thermostat on particles, with two different set of parameters.
a plane separation tells wich parameter set to use on which particles.

one set of parameters (gamma_a and T_a) is used on particles lying on the negative side of the plane,
the other set (gamma_b and T_a) is used on the positive side of the plane.

the plane is described by a normal and a distance to the origin (parameter offset), such that plane's equation is :
normal . Ri + offset = 0
where Ri is the coordinate of the Ith particle.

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

exemple :
=========
two_sided_langevin_thermostat:
  T_a: 800 K
  gamma_a: 0.25
  T_b: 500 K
  gamma_b: 0.25
  normal: [ 1.0 , 0.0 , 0.0 ]
  offset: 0.5 ang

The random force uses the stateless per-particle generator of langevin_thermostat (seed, timestep, particle id):
set 'seed' to get the same noise after a restart; deterministic_noise: true uses seed 0.

Note: do not process particles in ghost layers.
)EOF";
    }

  };

  template<class GridT> using TwoSidedLangevinThermostatNodeTmpl = TwoSidedLangevinThermostatNode<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(two_sided_langevin_thermostat)
  {
   OperatorNodeFactory::instance()->register_factory(
    "two_sided_langevin_thermostat",
    make_grid_variant_operator< TwoSidedLangevinThermostatNodeTmpl >
    );
  }

}

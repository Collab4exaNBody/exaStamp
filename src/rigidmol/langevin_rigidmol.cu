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

#include <mpi.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/compute/compute_cell_particles.h>
#include <onika/log.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <onika/physics/units.h>
#include <onika/physics/constants.h>
#include <exaStamp/unit_system.h>
#include <exaStamp/particle_noise.h>
#include <exanb/core/domain.h>

namespace exaStamp
{
  using namespace exanb;

  // Langevin thermostat on rigid molecules (exact Ornstein-Uhlenbeck update, applied to velocities):
  //   v <- alpha v + sigma N(0,1)                     with alpha = exp(-xsi dt / m)
  //   L_body <- alphaL L_body + I sigmaL N(0,1)       per principal axis, with xsir = xsi * gamma_ratio
  struct LangevinRigidMolFunctor
  {
    const ParticleSpecie* __restrict__ m_species = nullptr;
    ParticleNoise m_noise;
    double m_dt = 0.0;
    double m_kT = 0.0;
    double m_xsi = 0.0;
    double m_xsir = 0.0;

    // 3 gaussian draws, redrawn (very unlikely) while the vector is almost zero, as in the former implementation
    ONIKA_HOST_DEVICE_FUNC inline Vec3d random_vec( uint64_t id , uint64_t first ) const
    {
      Vec3d r = {0.,0.,0.};
      for(uint64_t a=0; a<16 && norm(r)<1.e-6; a++)
      {
        r = Vec3d{ m_noise.gauss(id,first+3*a) , m_noise.gauss(id,first+3*a+1) , m_noise.gauss(id,first+3*a+2) };
      }
      return r;
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t id, ParticleTypeInt t, double& vx, double& vy, double& vz, Vec3d& angmom, const Quaternion& orient ) const
    {
      const double mass = m_species[t].m_mass;
      const double alphaCM = exp( - m_xsi * m_dt / mass ) ;
      const double sigmaCM_langevin = sqrt( m_kT * (1.-alphaCM*alphaCM) / mass ) ;

      const Vec3d vec_alea_v = random_vec( id , 0 );
      vx = alphaCM * vx + sigmaCM_langevin * vec_alea_v.x;
      vy = alphaCM * vy + sigmaCM_langevin * vec_alea_v.y;
      vz = alphaCM * vz + sigmaCM_langevin * vec_alea_v.z;

      if( m_species[t].m_rigid_atom_count > 1 )
      {
        const Vec3d minert = m_species[t].m_minert;
        Vec3d alphaL = {0. , 0. , 0.};
        Vec3d sigmaL_langevin = {0. , 0. , 0.};
        if (minert.x > 0.)
        {
          alphaL.x = exp(-m_xsir * m_dt / minert.x);
          sigmaL_langevin.x = sqrt( m_kT * (1. - alphaL.x * alphaL.x) / minert.x);
        }
        if (minert.y > 0.)
        {
          alphaL.y = exp(-m_xsir * m_dt / minert.y);
          sigmaL_langevin.y = sqrt( m_kT * (1. - alphaL.y * alphaL.y) / minert.y);
        }
        if (minert.z > 0.)
        {
          alphaL.z = exp(-m_xsir * m_dt / minert.z);
          sigmaL_langevin.z = sqrt( m_kT * (1. - alphaL.z * alphaL.z) / minert.z);
        }

        const Vec3d vec_alea_L = random_vec( id , 48 );
        Mat3d mat_lab_bf;
        mat_lab_bf.m11 = orient.w*orient.w + orient.x*orient.x - orient.y*orient.y - orient.z*orient.z;
        mat_lab_bf.m22 = orient.w*orient.w - orient.x*orient.x + orient.y*orient.y - orient.z*orient.z;
        mat_lab_bf.m33 = orient.w*orient.w - orient.x*orient.x - orient.y*orient.y + orient.z*orient.z;
        mat_lab_bf.m12 = 2.0 * (orient.x*orient.y + orient.w*orient.z );
        mat_lab_bf.m21 = 2.0 * (orient.x*orient.y - orient.w*orient.z );
        mat_lab_bf.m13 = 2.0 * (orient.x*orient.z - orient.w*orient.y );
        mat_lab_bf.m31 = 2.0 * (orient.x*orient.z + orient.w*orient.y );
        mat_lab_bf.m23 = 2.0 * (orient.y*orient.z + orient.w*orient.x );
        mat_lab_bf.m32 = 2.0 * (orient.y*orient.z - orient.w*orient.x );
        Vec3d angmom_m = mat_lab_bf * angmom;
        angmom_m.x = alphaL.x * angmom_m.x + minert.x * sigmaL_langevin.x * vec_alea_L.x;
        angmom_m.y = alphaL.y * angmom_m.y + minert.y * sigmaL_langevin.y * vec_alea_L.y;
        angmom_m.z = alphaL.z * angmom_m.z + minert.z * sigmaL_langevin.z * vec_alea_L.z;
        angmom = transpose(mat_lab_bf) * angmom_m;
      }
    }
  };
}

namespace exanb
{
  template<> struct ComputeCellParticlesTraits<exaStamp::LangevinRigidMolFunctor>
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };
}

namespace exaStamp
{
  using namespace exanb;

  template<
    class GridT,
    class = AssertGridHasFields< GridT, field::_id, field::_vx, field::_vy, field::_vz, field::_angmom, field::_orient, field::_type >
    >
  class LangevinRigidMol : public OperatorNode
  {
    ADD_SLOT( MPI_Comm        , mpi            , INPUT , MPI_COMM_WORLD  );
    ADD_SLOT( GridT           , grid           , INPUT_OUTPUT );
    ADD_SLOT( Domain          , domain         , INPUT );
    ADD_SLOT( ParticleSpecies , species        , INPUT_OUTPUT );
    ADD_SLOT( double          , dt             , INPUT );
    ADD_SLOT( double          , T              , INPUT , REQUIRED );
    ADD_SLOT( double          , gamma       , INPUT , 1.0 );
    ADD_SLOT( double          , gamma_ratio , INPUT , 1.e-2 );
    ADD_SLOT( double          , time_nve,        INPUT , 1e30 );
    ADD_SLOT( long            , timestep       , INPUT , REQUIRED );
    ADD_SLOT( size_t          , seed           , INPUT , OPTIONAL , DocString{"random seed. if not set, drawn at the first call (0 with deterministic_noise)"} );
    ADD_SLOT( bool            , deterministic_noise , INPUT , false );

    ParticleNoiseSeed m_seed;

  public:
    inline void execute () override final
    {
      static constexpr double k = EXASTAMP_CONST_QUANTITY( onika::physics::boltzmann * J / K );

      const double dt = *(this->dt);
      const double curtime = dt * (*timestep);

      if( curtime >= *time_nve )
      {
        ldbg<<" ###### NVE #######"<<std::endl<<std::flush;
        return;
      }
      ldbg<<" ###### Langevin #######"<<std::endl<<std::flush;

      const uint64_t noise_seed = m_seed.get( *mpi , seed.has_value() , seed.has_value() ? *seed : 0 , *deterministic_noise );
      if( grid->number_of_cells() == 0 ) return;

      LangevinRigidMolFunctor func = {};
      func.m_species = species->data();
      func.m_noise = make_particle_noise( noise_seed , NOISE_STREAM_LANGEVIN_RIGIDMOL , *timestep );
      func.m_dt = dt;
      func.m_kT = k * (*T);
      func.m_xsi = *gamma;
      func.m_xsir = (*gamma) * (*gamma_ratio);

      field_accessor_tuple_from_field_set_t< FieldSet<field::_id,field::_type,field::_vx,field::_vy,field::_vz,field::_angmom,field::_orient> > cp_fields = {};
      compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
    }

  };

  template<class GridT> using LangevinRigidMolTmpl = LangevinRigidMol<GridT>;

  ONIKA_AUTORUN_INIT(langevin_thermostat_rigidmol)
  {
    OperatorNodeFactory::instance()->register_factory("langevin_thermostat_rigidmol", make_grid_variant_operator< LangevinRigidMolTmpl >);
  }

}

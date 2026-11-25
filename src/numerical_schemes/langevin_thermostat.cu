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

#include <memory>
#include <random>
#include <cmath>

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/physics/units.h>
#include <onika/physics/constants.h>
#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/domain.h>
#include <exanb/compute/compute_cell_particles.h>
#include <exanb/grid_cell_particles/particle_region.h>
#include <exanb/grid_cell_particles/particle_random_selection.h> // splitmix64
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/unit_system.h>

namespace exaStamp
{
  using namespace exanb;

  // Stateless Langevin noise : 3 standard normal draws that only depend on (particle id, time step, seed). Same
  // draws whatever the number of threads, MPI processes or the cell an atom lives in, on CPU and GPU.
  // Box-Muller in single precision : 2 hashes give 4 uniforms, 3 of the 4 gaussians are used. Single precision is
  // enough for a noise and avoids double precision log/cos on GPUs with slow FP64.
  ONIKA_HOST_DEVICE_FUNC inline void langevin_gauss3( uint64_t p_id, uint64_t step, uint64_t seed, float& g0, float& g1, float& g2 )
  {
    const uint64_t key = splitmix64( p_id ^ splitmix64( seed ^ splitmix64( step ) ) );
    const uint64_t h1 = splitmix64( key );
    const uint64_t h2 = splitmix64( key + 1 );
    constexpr float inv24 = 1.0f / 16777216.0f;
    // u in ]0,1] for the log, v in [0,1[ for the angle
    const float u1 = float( ( h1 >> 40 ) + 1 ) * inv24;
    const float v1 = float( ( h1 >>  8 ) & 0xFFFFFF ) * inv24;
    const float u2 = float( ( h2 >> 40 ) + 1 ) * inv24;
    const float v2 = float( ( h2 >>  8 ) & 0xFFFFFF ) * inv24;
    constexpr float two_pi = 6.283185307179586f;
    const float r1 = sqrtf( -2.0f * logf( u1 ) );
    const float r2 = sqrtf( -2.0f * logf( u2 ) );
    g0 = r1 * cosf( two_pi * v1 );
    g1 = r1 * sinf( two_pi * v1 );
    g2 = r2 * cosf( two_pi * v2 );
  }

  // per particle : f += - (m/gamma) v + sqrt( 2 kB T m / (dt gamma) ) g , coefficients precomputed per species
  template<class CellsT, bool HasTypeField, bool HasIdField, bool HasRegion>
  struct LangevinThermostatFunctor
  {
    CellsT m_cells;
    const double * __restrict__ m_coefs = nullptr; // [ 2*type ] = m/gamma , [ 2*type+1 ] = noise amplitude
    ParticleRegionCSGShallowCopy m_region;
    uint64_t m_step = 0;
    uint64_t m_seed = 0;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t cell_i, unsigned int p_i,
                                                     double rx, double ry, double rz,
                                                     double vx, double vy, double vz,
                                                     double& fx, double& fy, double& fz ) const
    {
      uint64_t p_id = ( uint64_t(cell_i) << 32 ) | uint64_t(p_i);
      if constexpr ( HasIdField ) { p_id = m_cells[cell_i][field::id][p_i]; }
      if constexpr ( HasRegion ) { if( ! m_region.contains( Vec3d{rx,ry,rz} , p_id ) ) return; }
      else { (void) rx; (void) ry; (void) rz; }
      unsigned int t = 0;
      if constexpr ( HasTypeField ) { t = m_cells[cell_i][field::type][p_i]; }
      const double friction = m_coefs[2*t];
      const double amplitude = m_coefs[2*t+1];
      float g0, g1, g2;
      langevin_gauss3( p_id, m_step, m_seed, g0, g1, g2 );
      fx += amplitude * double(g0) - friction * vx;
      fy += amplitude * double(g1) - friction * vy;
      fz += amplitude * double(g2) - friction * vz;
    }
  };
}

namespace exanb
{
  template<class CellsT, bool HasTypeField, bool HasIdField, bool HasRegion>
  struct ComputeCellParticlesTraits< exaStamp::LangevinThermostatFunctor<CellsT,HasTypeField,HasIdField,HasRegion> >
  {
    static inline constexpr bool CudaCompatible = true;
  };
}

namespace exaStamp
{
  template<
    class GridT ,
    class = AssertGridHasFields< GridT, field::_vx, field::_vy, field::_vz, field::_fx, field::_fy, field::_fz >
    >
  class LangevinThermostatNode : public OperatorNode
  {
    static constexpr bool has_type_field = GridT::CellParticles::template HasField < field::_type >::value;
    static constexpr bool has_id_field = GridT::CellParticles::template HasField < field::_id >::value;

    using TimeVec = std::vector<double>;
    using TempVec = std::vector<double>;

    ADD_SLOT( GridT          , grid    , INPUT_OUTPUT);
    ADD_SLOT( ParticleSpecies, species , INPUT , REQUIRED );
    ADD_SLOT( double         , dt      , INPUT , REQUIRED );
    ADD_SLOT( long           , timestep     , INPUT , REQUIRED );
    ADD_SLOT( long           , max_iteration , INPUT , REQUIRED );
    ADD_SLOT( long           , start_iteration , INPUT , 0 );
    ADD_SLOT( ParticleRegions   , particle_regions , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG , thermostat_region           , INPUT , OPTIONAL );
    ADD_SLOT( double         , gamma   , INPUT , 0.1 , DocString{"Damping time : friction force is -(m/gamma) v"} );
    ADD_SLOT( size_t         , seed    , INPUT , OPTIONAL , DocString{"Noise seed. Default : 0 with deterministic_noise, random otherwise"} );
    ADD_SLOT( double         , T       , INPUT , OPTIONAL );
    ADD_SLOT( double         , Tstart  , INPUT , OPTIONAL );
    ADD_SLOT( double         , Tstop   , INPUT , OPTIONAL );
    ADD_SLOT( TimeVec        , tserie  , INPUT , OPTIONAL );
    ADD_SLOT( TempVec        , Tserie  , INPUT , OPTIONAL );
    ADD_SLOT( bool           , deterministic_noise , INPUT , false , DocString{"Reproducible noise (fixed default seed)"} );

    onika::memory::CudaMMVector<double> m_coefs;
    bool m_random_seed_drawn = false;
    uint64_t m_random_seed = 0;

    template<typename YFunc>
    static inline double interpolate( const std::vector<double>& X , double ix, YFunc yfunc )
    {
      assert( std::is_sorted( X.begin() , X.end() ) );
      size_t N = X.size();
      if( N == 0 ) return 0.0;
      if( N == 1 ) return yfunc(0);
      if( ix < X[0] ) return yfunc(0);
      size_t k = 0;
      while( ix > X[k+1] && k<(N-2) ) { ++k; }
      if( ix > X[k+1] ) return yfunc(k+1);
      double t = (ix - X[k]) / ( X[k+1] - X[k] );
      assert( t>=0 && t<=1.0 );
      return yfunc(k)*(1.-t) + yfunc(k+1)*t;
    }

    template<bool HasRegion>
    inline void run( const ParticleRegionCSGShallowCopy& prcsg , uint64_t seed_value )
    {
      auto cells = grid->cells_accessor();
      LangevinThermostatFunctor<decltype(cells),has_type_field,has_id_field,HasRegion> func = {
        cells, m_coefs.data(), prcsg, uint64_t(*timestep), seed_value };
      compute_cell_particles( *grid , false , func ,
        FieldSet<field::_rx,field::_ry,field::_rz,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz>{} ,
        parallel_execution_context() );
    }

  public:

    // -----------------------------------------------
    // -----------------------------------------------
    inline void execute ()  override final
    {
      const double k = onika::physics::make_quantity( onika::physics::boltzmann, "J/K" ).convert();

      if( grid->number_of_cells() == 0 ) return;

      const double gamma = *(this->gamma);
      const double dt    = *(this->dt);
      const ParticleSpecies& species = *(this->species);

      // Checking definition of target temperature
      const bool constant_T = T.has_value();
      const bool linear_T = Tstart.has_value() && Tstop.has_value();
      const bool interpolated_T = tserie.has_value() && Tserie.has_value();
      if( int(constant_T) + int(linear_T) + int(interpolated_T) > 1 )
      {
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
      m_coefs.resize( 2 * nSpecies );
      for(size_t i=0;i<nSpecies;i++)
      {
        const double mass = species[i].m_mass;
        m_coefs[2*i]   = mass / gamma;
        m_coefs[2*i+1] = std::sqrt( 2.0 * k * Ttarget * mass / ( dt * gamma ) );
      }

      uint64_t seed_value = 0;
      if( seed.has_value() ) { seed_value = *seed; }
      else if( ! *deterministic_noise )
      {
        if( ! m_random_seed_drawn )
        {
          std::random_device rd;
          m_random_seed = ( uint64_t(rd()) << 32 ) ^ uint64_t(rd());
          m_random_seed_drawn = true;
        }
        seed_value = m_random_seed;
      }

      if( thermostat_region.has_value() )
      {
        if( !particle_regions.has_value() )
        {
          fatal_error() << "thermostat_region is defined, but particle_regions has no value" << std::endl;
        }
        if( thermostat_region->m_nb_operands==0 )
        {
          thermostat_region->build_from_expression_string( particle_regions->data() , particle_regions->size() );
        }
        ParticleRegionCSGShallowCopy prcsg = *thermostat_region;
        run<true>( prcsg , seed_value );
      }
      else
      {
        run<false>( ParticleRegionCSGShallowCopy{} , seed_value );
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
Apply a Langevin thermostat on particles.
If a single value is given as the node description, it is understood as the T parameter (temperature).

Each particle receives F = Fc + Ff + Fr, with
  Ff = - (m / gamma) v                              (friction, gamma is a damping time)
  Fr = sqrt( 2 kB T m / (dt gamma) ) g              (g : 3 independent standard normal draws)
The target temperature is constant (T), linear in time steps (Tstart, Tstop) or interpolated in time (tserie, Tserie).
The random draws only depend on the particle id, the time step and the seed : the trajectory does not depend on the
number of threads or MPI processes, and the operator runs on GPU. With deterministic_noise, the default seed is 0;
otherwise a random seed is drawn at the first call. A thermostat_region restricts the thermostat to a region.

Example 1:
==========
langevin_thermostat: 500 K

Example 2:
==========
langevin_thermostat:
  T: 800 K
  gamma: 0.25 ps

Note: particles in ghost layers are not processed.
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

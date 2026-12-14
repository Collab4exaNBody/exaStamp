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

#pragma once

#include <exanb/grid_cell_particles/particle_random_selection.h> // splitmix64, particle_random_key
#include <onika/cuda/cuda.h>
#include <onika/log.h>
#include <cstdint>
#include <cmath>
#include <random>
#include <mpi.h>

namespace exaStamp
{

  /*
   * Stateless per-particle noise for stochastic thermostats, usable on CPU and GPU.
   * A draw only depends on (seed, stream, timestep, particle id, draw index): it does not depend on
   * thread count, scheduling, MPI decomposition or particle order, and a restarted run with the same
   * seed draws the same noise as a continuous one.
   * The stream separates operators that may draw for the same particle at the same timestep.
   */
  enum ParticleNoiseStream : uint64_t
  {
    NOISE_STREAM_LANGEVIN = 1,
    NOISE_STREAM_TWO_SIDED_LANGEVIN = 2,
    NOISE_STREAM_MATERIAL_LANGEVIN = 3,
    NOISE_STREAM_LANGEVIN_RIGIDMOL = 4
  };

  struct ParticleNoise
  {
    uint64_t m_key = 0;

    // uniform in [0,1)
    ONIKA_HOST_DEVICE_FUNC inline double uniform( uint64_t id , uint64_t draw ) const
    {
      return exanb::particle_random_key( id , m_key + draw );
    }

    // standard normal (Box-Muller, cos branch), draw k uses uniform draws 2k and 2k+1
    ONIKA_HOST_DEVICE_FUNC inline double gauss( uint64_t id , uint64_t k ) const
    {
      const double u1 = uniform( id , 2*k );
      const double u2 = uniform( id , 2*k+1 );
      const double r = sqrt( -2.0 * log( u1 > 1.e-300 ? u1 : 1.e-300 ) );
      return r * cos( 2.0 * M_PI * u2 );
    }
  };

  inline ParticleNoise make_particle_noise( uint64_t seed , uint64_t stream , uint64_t timestep )
  {
    using exanb::splitmix64;
    return ParticleNoise{ splitmix64( splitmix64( seed ^ splitmix64(stream) ) ^ timestep ) };
  }

  // Seed of a stochastic operator: the user's seed if given, 0 with deterministic_noise, otherwise drawn once
  // (rank 0, broadcast to all ranks) and kept for the rest of the run. Set a seed to get the same noise when
  // a run is restarted.
  struct ParticleNoiseSeed
  {
    bool m_initialized = false;
    uint64_t m_seed = 0;

    inline uint64_t get( MPI_Comm comm , bool has_user_seed , uint64_t user_seed , bool deterministic )
    {
      if( has_user_seed ) return user_seed;
      if( deterministic ) return 0;
      if( ! m_initialized )
      {
        int rank = 0;
        MPI_Comm_rank( comm , &rank );
        unsigned long long s = 0;
        if( rank == 0 )
        {
          std::random_device rd;
          s = ( static_cast<unsigned long long>( rd() ) << 32 ) ^ rd();
        }
        MPI_Bcast( &s , 1 , MPI_UNSIGNED_LONG_LONG , 0 , comm );
        m_seed = s;
        m_initialized = true;
        onika::ldbg << "particle noise: random seed " << m_seed << std::endl;
      }
      return m_seed;
    }
  };

}

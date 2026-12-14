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

// GPU-compatible particle kernels shared by the FIRE and conjugate gradient minimizers.
// Each one either updates particle fields (compute_cell_particles) or reduces over particles (reduce_cell_particles).
// The force fields fx,fy,fz alias ax,ay,az; for CG, vx,vy,vz hold the search direction.

#include <exanb/compute/compute_cell_particles.h>
#include <exanb/compute/reduce_cell_particles.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_math.h>
#include <onika/math/basic_types.h>
#include <onika/memory/allocator.h>

namespace exaStamp
{
  using namespace exanb;

  // sum and max of two per-particle quantities
  struct MinimizerSumMax
  {
    double sum_a = 0.0;
    double sum_b = 0.0;
    double max = 0.0;
  };

  ONIKA_HOST_DEVICE_FUNC inline void minimizer_atomic_accumulate( MinimizerSumMax& global , const MinimizerSumMax& local )
  {
    ONIKA_CU_ATOMIC_ADD( global.sum_a , local.sum_a );
    ONIKA_CU_ATOMIC_ADD( global.sum_b , local.sum_b );
    ONIKA_CU_ATOMIC_MAX( global.max , local.max );
  }

  // sum_a = sum F.v , sum_b = sum |F|^2 , max unused
  struct FIREPowerReduce
  {
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& local, double fx, double fy, double fz, double vx, double vy, double vz, reduce_thread_local_t={} ) const
    {
      local.sum_a += fx*vx + fy*vy + fz*vz;
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& global, const MinimizerSumMax& local, reduce_thread_block_t ) const { minimizer_atomic_accumulate(global,local); }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& global, const MinimizerSumMax& local, reduce_global_t ) const { minimizer_atomic_accumulate(global,local); }
  };

  // sum_a = sum |F|^2 , sum_b = sum |v|^2
  struct FIRENormsReduce
  {
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& local, double fx, double fy, double fz, double vx, double vy, double vz, reduce_thread_local_t={} ) const
    {
      local.sum_a += fx*fx + fy*fy + fz*fz;
      local.sum_b += vx*vx + vy*vy + vz*vz;
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& global, const MinimizerSumMax& local, reduce_thread_block_t ) const { minimizer_atomic_accumulate(global,local); }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& global, const MinimizerSumMax& local, reduce_global_t ) const { minimizer_atomic_accumulate(global,local); }
  };

  // sum_a = sum |F|^2 , max = max |F|
  struct CGForceStatsReduce
  {
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& local, double fx, double fy, double fz, reduce_thread_local_t={} ) const
    {
      const double f2 = fx*fx + fy*fy + fz*fz;
      local.sum_a += f2;
      local.max = onika::cuda::max( local.max , sqrt(f2) );
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& global, const MinimizerSumMax& local, reduce_thread_block_t ) const { minimizer_atomic_accumulate(global,local); }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& global, const MinimizerSumMax& local, reduce_global_t ) const { minimizer_atomic_accumulate(global,local); }
  };

  // sum_a = sum F.h , max = max |h| (h stored in v)
  struct CGDirectionReduce
  {
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& local, double fx, double fy, double fz, double hx, double hy, double hz, reduce_thread_local_t={} ) const
    {
      local.sum_a += fx*hx + fy*hy + fz*hz;
      local.max = onika::cuda::max( local.max , sqrt( hx*hx + hy*hy + hz*hz ) );
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& global, const MinimizerSumMax& local, reduce_thread_block_t ) const { minimizer_atomic_accumulate(global,local); }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( MinimizerSumMax& global, const MinimizerSumMax& local, reduce_global_t ) const { minimizer_atomic_accumulate(global,local); }
  };

  // v <- (1-alpha) v + alpha F scale
  struct FIREVelocityMixFunctor
  {
    double m_one_minus_alpha = 1.0;
    double m_alpha = 0.0;
    double m_scale = 0.0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double fx, double fy, double fz, double& vx, double& vy, double& vz ) const
    {
      vx = m_one_minus_alpha * vx + m_alpha * fx * m_scale;
      vy = m_one_minus_alpha * vy + m_alpha * fy * m_scale;
      vz = m_one_minus_alpha * vz + m_alpha * fz * m_scale;
    }
  };

  // v <- 0
  struct FIREZeroVelocityFunctor
  {
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double& vx, double& vy, double& vz ) const
    {
      vx = 0.0; vy = 0.0; vz = 0.0;
    }
  };

  // h <- F + beta h (h stored in v)
  struct CGDirectionUpdateFunctor
  {
    double m_beta = 0.0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double fx, double fy, double fz, double& hx, double& hy, double& hz ) const
    {
      hx = fx + m_beta * hx;
      hy = fy + m_beta * hy;
      hz = fz + m_beta * hz;
    }
  };

  // r <- r + inv_xform ( scale h ) (h stored in v, r in grid coordinates)
  struct CGTrialStepFunctor
  {
    Mat3d m_inv_xform;
    double m_scale = 0.0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double& rx, double& ry, double& rz, double hx, double hy, double hz ) const
    {
      const Vec3d d = m_inv_xform * ( Vec3d{ hx, hy, hz } * m_scale );
      rx += d.x;
      ry += d.y;
      rz += d.z;
    }
  };

  // positions saved by cg_backup_r and put back by cg_restore_r (device-accessible, grid coordinates)
  struct CGPositionBackup
  {
    onika::memory::CudaMMVector<size_t> m_cell_offset;
    onika::memory::CudaMMVector<double> m_x;
    onika::memory::CudaMMVector<double> m_y;
    onika::memory::CudaMMVector<double> m_z;
  };

  // copy of the 3 position fields to 3 flat device-accessible arrays, indexed by cell offset + particle index
  struct PositionCopyFunctor
  {
    const size_t * __restrict__ m_cell_offset = nullptr;
    double * __restrict__ m_x = nullptr;
    double * __restrict__ m_y = nullptr;
    double * __restrict__ m_z = nullptr;
    bool m_restore = false;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t cell, unsigned int p, double& rx, double& ry, double& rz ) const
    {
      const size_t k = m_cell_offset[cell] + p;
      if( m_restore ) { rx = m_x[k]; ry = m_y[k]; rz = m_z[k]; }
      else { m_x[k] = rx; m_y[k] = ry; m_z[k] = rz; }
    }
  };

}

namespace exanb
{
# define EXASTAMP_MINIMIZER_REDUCE_TRAITS(F) \
  template<> struct ReduceCellParticlesTraits<exaStamp::F> { \
    static inline constexpr bool CudaCompatible = true; \
    static inline constexpr bool RequiresBlockSynchronousCall = false; \
    static inline constexpr bool RequiresCellParticleIndex = false; }
  EXASTAMP_MINIMIZER_REDUCE_TRAITS(FIREPowerReduce);
  EXASTAMP_MINIMIZER_REDUCE_TRAITS(FIRENormsReduce);
  EXASTAMP_MINIMIZER_REDUCE_TRAITS(CGForceStatsReduce);
  EXASTAMP_MINIMIZER_REDUCE_TRAITS(CGDirectionReduce);
# undef EXASTAMP_MINIMIZER_REDUCE_TRAITS

# define EXASTAMP_MINIMIZER_COMPUTE_TRAITS(F) \
  template<> struct ComputeCellParticlesTraits<exaStamp::F> { \
    static inline constexpr bool RequiresBlockSynchronousCall = false; \
    static inline constexpr bool CudaCompatible = true; }
  EXASTAMP_MINIMIZER_COMPUTE_TRAITS(FIREVelocityMixFunctor);
  EXASTAMP_MINIMIZER_COMPUTE_TRAITS(FIREZeroVelocityFunctor);
  EXASTAMP_MINIMIZER_COMPUTE_TRAITS(CGDirectionUpdateFunctor);
  EXASTAMP_MINIMIZER_COMPUTE_TRAITS(CGTrialStepFunctor);
  EXASTAMP_MINIMIZER_COMPUTE_TRAITS(PositionCopyFunctor);
# undef EXASTAMP_MINIMIZER_COMPUTE_TRAITS
}

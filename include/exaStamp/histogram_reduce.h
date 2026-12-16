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

// Histogram of one per-particle quantity (a field or a field combiner such as |v|), shared by the histogram_*
// operators. The value interval comes from a min/max reduction (reduce_cell_particles, GPU when the device has
// double atomic min/max) unless given, and the bins are counted with compute_cell_particles and atomic adds
// (GPU when available).

#include <exanb/compute/reduce_cell_particles.h>
#include <exanb/compute/compute_cell_particles.h>
#include <exanb/core/histogram.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/stl_adaptors.h>
#include <onika/cuda/cuda_math.h>
#include <onika/flat_tuple.h>
#include <onika/memory/allocator.h>

#include <mpi.h>
#include <algorithm>
#include <limits>

namespace exaStamp
{
  using namespace exanb;

  struct HistogramMinMaxFunctor
  {
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( onika::cuda::pair<double,double>& mm , double value , reduce_thread_local_t={} ) const
    {
      mm.first = onika::cuda::min( mm.first , value );
      mm.second = onika::cuda::max( mm.second , value );
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( onika::cuda::pair<double,double>& mm , const onika::cuda::pair<double,double>& value , reduce_thread_block_t ) const
    {
      ONIKA_CU_ATOMIC_MIN( mm.first , value.first );
      ONIKA_CU_ATOMIC_MAX( mm.second , value.second );
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( onika::cuda::pair<double,double>& mm , const onika::cuda::pair<double,double>& value , reduce_global_t ) const
    {
      ONIKA_CU_ATOMIC_MIN( mm.first , value.first );
      ONIKA_CU_ATOMIC_MAX( mm.second , value.second );
    }
  };

  // same binning as the former OpenMP loop: bin = floor( (x-min) * n / (max-min) ), clamped to [0,n-1]
  struct HistogramBinFunctor
  {
    double m_min = 0.0;
    double m_max = 1.0;
    long m_n = 1;
    double * __restrict__ m_bins = nullptr;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double value ) const
    {
      long bin = 0;
      if( m_max > m_min )
      {
        const double x = ( ( value - m_min ) * m_n ) / ( m_max - m_min );
        if( x >= m_n ) bin = m_n - 1;
        else if( x > 0.0 ) bin = static_cast<long>( x );
      }
      ONIKA_CU_ATOMIC_ADD( m_bins[bin] , 1.0 );
    }
  };
}

namespace exanb
{
  template<> struct ReduceCellParticlesTraits<exaStamp::HistogramMinMaxFunctor>
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool RequiresCellParticleIndex = false;
#   ifdef ONIKA_HAS_GPU_ATOMIC_MIN_MAX_DOUBLE
    static inline constexpr bool CudaCompatible = true;
#   else
    static inline constexpr bool CudaCompatible = false;
#   endif
  };

  template<> struct ComputeCellParticlesTraits<exaStamp::HistogramBinFunctor>
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };
}

namespace exaStamp
{
  // Histogram of the quantity read through accessor (a FieldId or a FieldCombiner) over the local particles
  // (ghosts included if ghost is true), summed over all ranks. hist_min/hist_max, if not null, replace the
  // computed bounds. bins is a device accessible scratch buffer.
  template<class GridT, class AccessorT>
  inline void particle_histogram( MPI_Comm comm , GridT& grid , bool ghost , const AccessorT& accessor , size_t samples ,
                                  const double* hist_min , const double* hist_max , onika::memory::CudaMMVector<double>& bins ,
                                  Histogram<>& histogram , onika::parallel::ParallelExecutionContext* min_max_ctx ,
                                  onika::parallel::ParallelExecutionContext* bin_ctx )
  {
    const auto cp_fields = onika::make_flat_tuple( accessor );

    double min_val = 0.0;
    double max_val = 0.0;
    if( hist_min != nullptr && hist_max != nullptr )
    {
      min_val = *hist_min;
      max_val = *hist_max;
    }
    else
    {
      onika::cuda::pair<double,double> mm = { std::numeric_limits<double>::max() , std::numeric_limits<double>::lowest() };
      if( grid.number_of_cells() > 0 )
      {
        reduce_cell_particles( grid , ghost , HistogramMinMaxFunctor{} , mm , cp_fields , min_max_ctx , {} );
      }
      double tmp[2] = { - mm.first , mm.second };
      MPI_Allreduce( MPI_IN_PLACE , tmp , 2 , MPI_DOUBLE , MPI_MAX , comm );
      min_val = - tmp[0];
      max_val = tmp[1];
      // a single bound may be provided while the other is computed
      if( hist_min != nullptr ) { min_val = *hist_min; }
      if( hist_max != nullptr ) { max_val = *hist_max; }
    }

    const size_t n = std::max( samples , size_t(1) );
    bins.assign( n , 0.0 );
    if( grid.number_of_cells() > 0 )
    {
      HistogramBinFunctor func = { min_val , max_val , static_cast<long>(n) , bins.data() };
      compute_cell_particles( grid , ghost , func , cp_fields , bin_ctx );
    }

    histogram.m_min_val = min_val;
    histogram.m_max_val = max_val;
    histogram.m_data.assign( bins.begin() , bins.end() );
    MPI_Allreduce( MPI_IN_PLACE , histogram.m_data.data() , int(n) , MPI_DOUBLE , MPI_SUM , comm );
  }
}

/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements.  See the NOTICE file
distributed with this work for additional information
regarding copyright ownership.  The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License.  You may obtain a copy of the License at

  http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied.  See the License for the
specific language governing permissions and limitations
under the License.
*/

// snap_force_optim, option force_lane_block: launch of the force kernel with the 7 groups of rows of 64 atoms in one
// block (SnapOptimForceLaneBlockFunctor, 448 threads per block).
// A source file of its own because onika declares the launch bounds of every kernel of a file with the build setting
// ONIKA_CU_MAX_THREADS_PER_BLOCK (128 by default) and limits the block size to it: the setting is raised here, for
// this kernel only. Raising it for the other kernels of snap_force_optim slows them down (the compiler generates
// code for the declared maximum), so they stay in snap_force_optim.cu with the build setting.
#if !defined(ONIKA_CU_MAX_THREADS_PER_BLOCK) || ( ONIKA_CU_MAX_THREADS_PER_BLOCK < 448 )
#undef ONIKA_CU_MAX_THREADS_PER_BLOCK
#define ONIKA_CU_MAX_THREADS_PER_BLOCK 448
#endif
// NVIDIA: the registers of a block are limited to 64K, 146 per thread with 448 threads. Without launch bounds (default of
// onika) nvcc uses 252 and the driver refuses the launch.
#if defined(ONIKA_CUDA_VERSION) && ! defined(ONIKA_HIP_VERSION)
#undef ONIKA_CU_ENABLE_KERNEL_BOUNDS
#define ONIKA_CU_ENABLE_KERNEL_BOUNDS 1
#undef ONIKA_CU_MIN_BLOCKS_PER_SM
#define ONIKA_CU_MIN_BLOCKS_PER_SM 1
#endif

#include <onika/log.h>
#include <onika/cuda/cuda.h>
#include <onika/math/basic_types.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/block_parallel_for.h>
#include <onika/parallel/parallel_execution_context.h>

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/grid_fields.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>

#include <md/snap/snap_params.h>
#include <md/snap/snap_config.h>
#include <md/snap/sna.h>

#include "snap_optim_tables.h"
#include "snap_optim_kernels.h"

namespace exaStamp
{
  namespace snap_optim
  {
    template<class RealT, int TwoJ, bool HasXForm, bool HasVirial>
    void snap_optim_force_lane_block_launch( onika::parallel::ParallelExecutionContext * pec, size_t nowned, const SnapOptimForceLaneFunctor<RealT,TwoJ,HasXForm,HasVirial> & f )
    {
      using namespace onika::parallel;
      using Func = SnapOptimForceLaneBlockFunctor<RealT,TwoJ,HasXForm,HasVirial>;
      static_assert( Func::BlockThreads <= ONIKA_CU_MAX_THREADS_PER_BLOCK );
      ParallelExecutionSpace<1> blocks = { {0} , { Func::blocks( nowned ) } };
      BlockParallelForOptions opts = {};
      opts.max_block_size = Func::BlockThreads;
      // onika limits the block to min( max_block_size , the bound of this file , the run time setting gpu_block_size ).
      // The run time setting (128 by default) is global and is left alone: the block size of this launch is set in
      // its own execution context, between the creation of the launch and its execution (end of the scope below).
#     if defined(ONIKA_CUDA_VERSION) && ! defined(ONIKA_HIP_VERSION)
      (void) cudaGetLastError();
#     endif
      {
        auto launch = block_parallel_for( blocks, Func{ f }, pec, opts );
        if( pec->m_execution_target == ParallelExecutionContext::EXECUTION_TARGET_CUDA )
        {
          pec->m_block_threads = Func::BlockThreads;
          pec->m_block_size = onikaDim3_t{ Func::BlockThreads , 1 , 1 };
        }
      }
#     if defined(ONIKA_CUDA_VERSION) && ! defined(ONIKA_HIP_VERSION)
      // a refused launch is not reported by onika: the forces would be missing, without any message
      const auto err = cudaGetLastError();
      if( err != cudaSuccess ) onika::fatal_error() << "snap_force_optim: force_lane_block: kernel not launched: " << cudaGetErrorString( err ) << std::endl;
#     endif
    }

    template void snap_optim_force_lane_block_launch<double,8,false,false>( onika::parallel::ParallelExecutionContext * , size_t , const SnapOptimForceLaneFunctor<double,8,false,false> & );
    template void snap_optim_force_lane_block_launch<double,8,false,true >( onika::parallel::ParallelExecutionContext * , size_t , const SnapOptimForceLaneFunctor<double,8,false,true > & );
    template void snap_optim_force_lane_block_launch<double,8,true ,false>( onika::parallel::ParallelExecutionContext * , size_t , const SnapOptimForceLaneFunctor<double,8,true ,false> & );
    template void snap_optim_force_lane_block_launch<double,8,true ,true >( onika::parallel::ParallelExecutionContext * , size_t , const SnapOptimForceLaneFunctor<double,8,true ,true > & );
  }
}

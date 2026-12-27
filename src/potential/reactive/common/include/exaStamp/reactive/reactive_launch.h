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

// Launcher of the reactive potentials' staged kernels: flat(n, f, tag) runs f(0 .. n-1), a thread per item, through
// onika (GPU, else OpenMP) with the execution contexts of the calling operator. Same as mlip_utils::OnikaLauncher,
// kept here so that the reactive potentials do not depend on the MLIP plugins.
// Every functor launched by flat() is wrapped in DeviceKernel, declared CUDA compatible once for all: the functors must
// be ONIKA_HOST_DEVICE_FUNC and only touch device accessible memory (CudaMMVector, grid cells, chunk neighbors).

#include <onika/parallel/parallel_for.h>
#include <onika/parallel/block_parallel_for.h>
#include <onika/cuda/cuda_context.h>
#include <onika/cuda/cuda_error.h>
#include <onika/memory/allocator.h>
#include <onika/scg/operator.h>

#include <algorithm>
#include <cstddef>
#include <memory>
#include <vector>

namespace exaStamp
{
  namespace reactive
  {
    // Small arrays exchanged between the host and the kernels at every launch (reduction results, scan block sums):
    // device memory and explicit copies when the kernels run on a GPU (managed memory would migrate its page at every
    // launch, and device atomics on host-resident memory go through the bus), plain host memory otherwise.
    template<class T>
    struct DeviceArray
    {
      std::shared_ptr<T> m_dev;
      std::vector<T> m_host;      // host values (the data itself without GPU, a mirror with GPU)
      size_t m_n = 0;
      bool m_gpu = false;

      inline void resize( size_t n, bool gpu )
      {
        if( n <= m_n && gpu == m_gpu ) return;
        m_n = std::max( n , m_n ); m_gpu = gpu;
        m_host.assign( m_n, T{} );
        m_dev.reset();
#       ifdef ONIKA_CUDA_VERSION
        if( gpu )
        {
          T* p = nullptr;
          ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MALLOC( &p, m_n * sizeof(T) ) );
          m_dev.reset( p, [](T* q){ ONIKA_CU_CHECK_ERRORS( ONIKA_CU_FREE( q ) ); } );
        }
#       endif
      }
      inline T* data() { return m_gpu ? m_dev.get() : m_host.data(); }   // for the kernels
      inline T* host() { return m_host.data(); }
      inline void to_host( size_t n )
      {
#       ifdef ONIKA_CUDA_VERSION
        if( m_gpu && n > 0 ) { ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( m_host.data(), m_dev.get(), n * sizeof(T) ) ); ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() ); }
#       endif
      }
      inline void to_device( size_t n )
      {
#       ifdef ONIKA_CUDA_VERSION
        if( m_gpu && n > 0 ) { ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( m_dev.get(), m_host.data(), n * sizeof(T) ) ); ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() ); }
#       endif
      }
    };

    // Grows a work array (never shrinks) with 1/8 headroom, so that small fluctuations of a count (bonds, matrix
    // entries) do not reallocate at every step. With a GPU and managed memory (not unified), the grown array is then
    // prefetched to the device in bulk: resize() initialises the new elements on the host, and the kernels would
    // otherwise migrate the pages one GPU fault at a time (seconds for the GBs of the QEq pattern on MI250X).
    template<class T>
    static inline void grow_device( onika::memory::CudaMMVector<T>& v, size_t n )
    {
      if( v.size() >= n ) return;
      {
        onika::memory::ManagedOwnRangeScope own_range;   // a block of the managed memory pool of onika cannot be prefetched
        v.resize( n + n / 8 );
      }
#     ifdef ONIKA_CUDA_VERSION
      auto* ctx = onika::scg::OperatorNode::global_cuda_ctx();
      if( ctx != nullptr && ctx->has_devices() && ! onika::memory::GenericHostAllocator::unified_memory() && v.data() != nullptr )
      {
        if( ONIKA_CU_MEM_PREFETCH( v.data(), v.size() * sizeof(T), 0, 0 ) != onikaSuccess )
        {
#         if defined(ONIKA_HIP_VERSION)
          (void) hipGetLastError();   // not managed memory: nothing to move
#         else
          (void) cudaGetLastError();
#         endif
        }
        ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() );   // onika streams do not wait for the null stream
      }
#     endif
    }

    template<class F>
    struct DeviceKernel
    {
      F f;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const { f( i ); }
    };

    template<class OpT>
    struct OnikaLauncher
    {
      OpT* op = nullptr;
      // true if the kernels of this operator run on a GPU (queries a context, then releases it as a finished launch would)
      inline bool gpu() const
      {
        auto* pec = op->parallel_execution_context("gpu_query");
        const bool g = pec->has_gpu_context() && pec->gpu_context()->has_devices();
        if( pec->m_finalize.m_func != nullptr ) ( * pec->m_finalize.m_func )( pec , pec->m_finalize.m_data );
        return g;
      }
      template<class F> inline void flat(size_t n, const F& f, const char* tag) const
      {
        if( n > 0 ) onika::parallel::parallel_for( n , DeviceKernel<F>{ f } , op->parallel_execution_context(tag) );
      }
      template<class F> inline void block(size_t n, const F& f, const char* tag) const
      {
        if( n > 0 ) onika::parallel::block_parallel_for( n , f , op->parallel_execution_context(tag) );
      }
    };
  }
}

namespace onika
{
  namespace parallel
  {
    template<class F> struct ParallelForFunctorTraits< exaStamp::reactive::DeviceKernel<F> >
    {
      static inline constexpr bool CudaCompatible = true;
    };
  }
}

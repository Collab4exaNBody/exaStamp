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

#pragma once

/*
 * Bulk prefetch of particle cells to the GPU, for managed memory that migrates page by page (discrete GPUs).
 *
 * After a CPU pass over the particles, the pages of the cells are in host memory, and the next GPU kernel brings them back
 * fault by fault, far below the bandwidth of the link. Here they are sent with a few large copies.
 */

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_context.h>
#include <onika/memory/allocator.h>

#include <vector>
#include <utility>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstddef>

namespace exaStamp
{

  struct GpuPrefetchStats
  {
    double ms = 0.0;
    size_t calls = 0;     // prefetch calls, refused ones included
    size_t bytes = 0;
    size_t skipped = 0;   // allocations left to page faults (not managed memory, or too many calls)
  };

  // prefetch to the GPU of this MPI process
  static inline bool gpu_prefetch_range( uintptr_t begin , uintptr_t end )
  {
#   if defined(ONIKA_CUDA_VERSION) && defined(ONIKA_HIP_VERSION)
    if( ONIKA_CU_MEM_PREFETCH( begin , end - begin , 0 , 0 ) == hipSuccess ) return true;   // refused for pooled managed memory
    (void) hipGetLastError();    // clears the sticky error
    return false;
#   elif defined(ONIKA_CUDA_VERSION)
    int dev = 0;
    if( cudaGetDevice( &dev ) == cudaSuccess )
    {
#     if CUDART_VERSION >= 13000
      cudaMemLocation location = {};
      location.type = cudaMemLocationTypeDevice;
      location.id = dev;
      if( cudaMemPrefetchAsync( reinterpret_cast<const void*>(begin) , end - begin , location , 0 , 0 ) == cudaSuccess ) return true;
#     else
      if( cudaMemPrefetchAsync( reinterpret_cast<const void*>(begin) , end - begin , dev , 0 ) == cudaSuccess ) return true;
#     endif
    }
    (void) cudaGetLastError();   // clears the sticky error
    return false;
#   else
    return false;
#   endif
  }

  // memory ranges to send together
  struct GpuPrefetchList
  {
    using Range = std::pair<uintptr_t,uintptr_t>;
    std::vector<Range> m_ranges;

    inline void add( const void* p , size_t bytes )
    {
      if( p != nullptr && bytes > 0 ) m_ranges.push_back( { reinterpret_cast<uintptr_t>(p) , reinterpret_cast<uintptr_t>(p) + bytes } );
    }

    template<class CellT>
    inline void add_cells( const CellT* cells , size_t n_cells )
    {
      m_ranges.reserve( m_ranges.size() + n_cells + 1 );
      for(size_t c=0;c<n_cells;c++) { if( cells[c].capacity() > 0 ) add( cells[c].storage_ptr() , cells[c].storage_size() ); }
      add( cells , n_cells * sizeof(CellT) );
    }

    // Sends the ranges and waits for the end of the copies (onika streams are non-blocking).
    // CUDA: a call costs about 50 us whatever its size, and is refused if it covers more than one allocation. One call per cell
    // would thus cost far more than the page faults (65536 cells: 3.6 s). With the memory pool of onika
    // (gpu_memory: pool), many cells share one allocation: ranges closer than MAX_GAP go in one call, cut in two
    // when it is refused. MAX_CALLS bounds the cost in the other cases (no pool): what is left migrates on page faults.
    inline GpuPrefetchStats prefetch()
    {
      static constexpr uintptr_t MAX_GAP = 1u << 20;
      static constexpr size_t MAX_CALLS = 256;
      const auto t0 = std::chrono::high_resolution_clock::now();
      GpuPrefetchStats st;
      std::sort( m_ranges.begin() , m_ranges.end() );
      size_t i = 0;
      while( i < m_ranges.size() )
      {
        uintptr_t e = m_ranges[i].second;
        size_t j = i + 1;
        while( j < m_ranges.size() && m_ranges[j].first <= e + MAX_GAP ) { e = std::max( e , m_ranges[j].second ); ++ j; }
        send( i , j , MAX_CALLS , st );
        i = j;
      }
      m_ranges.clear();
      ONIKA_CU_DEVICE_SYNCHRONIZE();
      st.ms = std::chrono::duration<double,std::milli>( std::chrono::high_resolution_clock::now() - t0 ).count();
      return st;
    }

    // ranges i to j-1 (sorted) in one call, or in two halves if it is refused
    inline void send( size_t i , size_t j , size_t max_calls , GpuPrefetchStats& st )
    {
      if( st.calls >= max_calls ) { st.skipped += j - i; return; }
      uintptr_t e = m_ranges[i].second;
      for(size_t k=i+1;k<j;k++) e = std::max( e , m_ranges[k].second );
      ++ st.calls;
      if( gpu_prefetch_range( m_ranges[i].first , e ) ) { st.bytes += e - m_ranges[i].first; return; }
      if( j == i + 1 ) { ++ st.skipped; return; }   // not managed memory
      const size_t m = i + ( j - i ) / 2;
      send( i , m , max_calls , st );
      send( m , j , max_calls , st );
    }
  };

}

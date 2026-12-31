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

// =====================================================================================================
// ELL (fixed-width, transposed) neighbor lists decoded from exanb::GridChunkNeighbors, for GPU pair kernels.
//
// exaStamp copy of exaNBody branch hip-optim-lj src/particle_neighbors/include/exanb/particle_neighbors/
// chunk_neighbors_ell.h (commit 206a4c9), so that exaStamp can use it with released exaNBody (v2.2.0).
// Differences with the exaNBody version:
//  - rebuild detection: exaNBody v2.2.0 has no GridChunkNeighbors::m_build_id. The caller passes the value of
//    the exaStamp slot 'chunk_neighbors_build_id', incremented by operator chunk_neighbors_build_counter right
//    after the list builder (data/config/config_move_particles.msp, update_particle_neighbors). Without that
//    slot (nullptr), the ELL list is rebuilt at every call: slower, never stale.
//  - streams written by chunk_neighbors_gpu (slot chunk_neighbors_on_gpu) are already on the device: they are
//    decoded in place, without the copy through pinned host memory (which would pull the pages back to the host).
// Remove this copy once exaNBody has the ELL lists and m_build_id.
//
// The compressed chunk neighbor stream is decoded only when the lists are rebuilt, into
// nbh[j*stride+i] = index of the j-th neighbor of particle i, where particle indices are the grid's particle
// offsets (grid.cell_particle_offset_data()[cell] + p, ghosts included). The decode keeps the stream order, so a
// kernel looping j = 0..count-1 visits the neighbors in the same order as compute_cell_particle_pairs.
// Consecutive threads of a block (consecutive particles of a cell) read consecutive addresses.
// Suited to full lists (no symmetry) without pair weights, chunk size 1 (GPU default).
// =====================================================================================================

#include <onika/log.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_error.h>
#include <onika/cuda/cuda_context.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/block_parallel_for.h>
#include <onika/parallel/parallel_for.h>
#include <onika/parallel/parallel_execution_context.h>
#include <onika/math/basic_types.h>
#include <exanb/core/grid_algorithm.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>

#include <chrono>
#include <cstdint>
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <vector>

namespace exaStamp
{
  using exanb::IJK;
  using exanb::GridChunkNeighbors;

  // ELL buffer memory: device memory (hipMalloc, cudaMalloc) when the buffer is used by GPU kernels. Managed memory
  // (hipMallocManaged) on MI300A is mapped with small pages: the GPU kernels that gather from it (ELL lists,
  // packed positions) ran up to 100x slower than on device memory (TLB misses). Environment variable
  // EXASTAMP_ELL_MEMORY=managed restores managed memory (A/B tests), which is also used when device memory is
  // exhausted. Without GPU (on_gpu false): managed memory, as before (host accessible). Grow only, never initialized
  // on the host.
  inline bool ell_use_device_memory()
  {
    static const bool dev = [](){ const char* e = std::getenv("EXASTAMP_ELL_MEMORY"); return ! ( e != nullptr && std::strcmp(e,"managed") == 0 ); }();
    return dev;
  }

  template<class T>
  struct EllBuffer
  {
    T * m_ptr = nullptr;
    size_t m_capacity = 0;
    size_t m_nb_alloc = 0;   // number of (re)allocations, for diagnostics
    bool m_device = false;   // m_ptr in device memory: not accessible from the host
    EllBuffer() = default;
    EllBuffer(const EllBuffer&) = delete;
    EllBuffer& operator = (const EllBuffer&) = delete;
    ~EllBuffer() { release(); }
    inline void release()
    {
      if( m_ptr != nullptr )
      {
#       ifdef ONIKA_CUDA_VERSION
        if( m_device ) { (void) ONIKA_CU_FREE( m_ptr ); }
        else
#       endif
        onika::memory::CudaManagedAllocator<T>{}.deallocate( m_ptr , m_capacity );
      }
      m_ptr = nullptr; m_capacity = 0; m_device = false;
    }
    inline void reserve( size_t n , bool on_gpu )
    {
      if( n <= m_capacity ) return;
      release();
      ++ m_nb_alloc;
      m_capacity = n + n / 16;
#     ifdef ONIKA_CUDA_VERSION
      if( on_gpu && ell_use_device_memory() )
      {
        void * p = nullptr;
        if( ONIKA_CU_MALLOC( &p , m_capacity * sizeof(T) ) == onikaSuccess ) { m_ptr = static_cast<T*>(p); m_device = true; return; }
        // out of device memory: fall back to managed memory
#       ifdef ONIKA_HIP_VERSION
        (void) hipGetLastError();
#       else
        (void) cudaGetLastError();
#       endif
      }
#     endif
      m_ptr = onika::memory::CudaManagedAllocator<T>{}.allocate( m_capacity );
#     ifdef ONIKA_HIP_VERSION
      // only a hint: where it is refused (driver, or block of a pooled range), pages are placed at first GPU touch
      if( on_gpu && ONIKA_CU_MEM_PREFETCH( m_ptr , m_capacity * sizeof(T) , 0 , 0 ) == hipSuccess )
      {
        ONIKA_CU_CHECK_ERRORS( hipStreamSynchronize( 0 ) );
      }
      else
      {
        (void) hipGetLastError();   // do not leave the refused prefetch as the last error
      }
#     else
      (void) on_gpu;
#     endif
    }
    inline T * data() const { return m_ptr; }
    inline size_t capacity() const { return m_capacity; }
  };

  // decode the chunk neighbor stream of a cell into the ELL list: block = cell, one thread per particle.
  // Each particle's part of the stream starts at the per-particle offset table of the stream
  // (chunk_neighbors config build_particle_offset: true). Without that table, one thread walks the whole cell's stream.
  template<class CellsT>
  struct EllDecodeFunctor
  {
    CellsT m_cells;
    const size_t * m_offset = nullptr;
    const uint16_t * const * m_streams = nullptr;
    IJK m_dims = {0,0,0};
    uint32_t * m_nbh = nullptr;    // [width][stride]
    uint32_t * m_count = nullptr;  // [stride]
    size_t m_stride = 0;
    unsigned int m_width = 0;
    unsigned int * m_overflow = nullptr;
    IJK m_lo = {0,0,0};            // decoded cells: m_lo + [0, m_box) in each direction, 1D index i fastest
    IJK m_box = {0,0,0};

    // decodes the neighbors of particle i (in cell_a) starting at stream, returns the end of its part of the stream
    ONIKA_HOST_DEVICE_FUNC inline const uint16_t * decode_particle( size_t cell_a, size_t i, const uint16_t * __restrict__ stream ) const
    {
      unsigned int n = 0;
      unsigned int cell_groups = *(stream++);
      for(; cell_groups>0 ; --cell_groups)
      {
        const uint16_t cell_b_enc = *(stream++);
        const unsigned int nchunks = *(stream++);
        const int rel_i = int( cell_b_enc & 31 ) - 16;
        const int rel_j = int( (cell_b_enc>>5) & 31 ) - 16;
        const int rel_k = int( (cell_b_enc>>10) & 31 ) - 16;
        const size_t cell_b = cell_a + ( ( ( rel_k * int(m_dims.j) ) + rel_j ) * int(m_dims.i) + rel_i );
        const size_t base_b = m_offset[cell_b];
        for(unsigned int c=0;c<nchunks;c++)
        {
          const unsigned int p_b = *(stream++);   // chunk size is always 1
          if( n < m_width ) m_nbh[ size_t(n) * m_stride + i ] = static_cast<uint32_t>( base_b + p_b );
          ++ n;
        }
      }
      if( n > m_width ) { ONIKA_CU_ATOMIC_ADD( *m_overflow , 1u ); n = m_width; }
      m_count[i] = n;
      return stream;
    }

    // a 1D launch (one block per cell): onika keeps 1D blocks within ONIKA_CU_MAX_THREADS_PER_BLOCK, while 3D blocks
    // take the configured gpu_block_dims (256 threads here). Plugins compiled with a 128-thread launch bound (ReaxFF)
    // instantiate this kernel too: a 3D launch there exceeds the bound (undefined behavior, memory faults seen).
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t idx ) const
    {
      const IJK c = exanb::grid_index_to_ijk( m_box , idx );
      const size_t cell_a = exanb::grid_ijk_to_index( m_dims , IJK{ m_lo.i + c.i , m_lo.j + c.j , m_lo.k + c.k } );
      const unsigned int np = m_cells[cell_a].size();
      if( np == 0 ) return;
      const auto sinfo = exanb::chunknbh_stream_info( m_streams[cell_a] , np );
      const size_t base_a = m_offset[cell_a];
      if( sinfo.stream == nullptr )
      {
        for(unsigned int p=ONIKA_CU_THREAD_IDX; p<np; p+=ONIKA_CU_BLOCK_SIZE) m_count[base_a+p] = 0;
      }
      else if( sinfo.offset != nullptr )
      {
        // particle 0 starts at the stream base, particle p>0 at base + offset[p] + shift (as compute_cell_particle_pairs)
        for(unsigned int p=ONIKA_CU_THREAD_IDX; p<np; p+=ONIKA_CU_BLOCK_SIZE)
        {
          decode_particle( cell_a , base_a + p , ( p == 0 ) ? sinfo.stream : ( sinfo.stream + sinfo.offset[p] + sinfo.shift ) );
        }
      }
      else if( ONIKA_CU_THREAD_IDX == 0 )
      {
        const uint16_t * stream = sinfo.stream;
        for(unsigned int p=0; p<np; p++) stream = decode_particle( cell_a , base_a + p , stream );
      }
    }
  };

  // copy of an array read by kernels into an EllBuffer (device memory on GPU)
  template<class T>
  struct EllCopyFunctor
  {
    const T * m_src = nullptr;
    T * m_dst = nullptr;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const { m_dst[i] = m_src[i]; }
  };

  // neighbors of an ELL list within a shorter distance, same order. Block = cell, one thread per particle.
  template<class PosT, class XFormT>
  struct EllShortListFunctor
  {
    const size_t * m_offset = nullptr;
    const PosT * m_pos = nullptr;          // positions by particle index: x, y, z
    const uint32_t * m_nbh = nullptr;
    const uint32_t * m_count = nullptr;
    size_t m_stride = 0;
    double m_dist2 = 0.0;
    XFormT m_xform = {};
    uint32_t * m_out_nbh = nullptr;
    uint32_t * m_out_count = nullptr;
    unsigned int m_out_width = 0;
    unsigned int * m_out_max = nullptr;    // largest count, the list is written again if it exceeds m_out_width
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t cell ) const
    {
      const size_t base = m_offset[cell];
      const unsigned int np = m_offset[cell+1] - base;
      for(unsigned int p=ONIKA_CU_THREAD_IDX; p<np; p+=ONIKA_CU_BLOCK_SIZE)
      {
        const size_t i = base + p;
        const PosT a = m_pos[i];
        const unsigned int nn = m_count[i];
        unsigned int n = 0;
        for(unsigned int j=0;j<nn;j++)
        {
          const uint32_t jb = m_nbh[ size_t(j) * m_stride + i ];
          const PosT b = m_pos[jb];
          const exanb::Vec3d dr = m_xform.transformCoord( exanb::Vec3d{ b.x - a.x , b.y - a.y , b.z - a.z } );
          if( dr.x*dr.x + dr.y*dr.y + dr.z*dr.z <= m_dist2 )
          {
            if( n < m_out_width ) m_out_nbh[ size_t(n) * m_stride + i ] = jb;
            ++ n;
          }
        }
        m_out_count[i] = n;
        ONIKA_CU_ATOMIC_MAX( *m_out_max , n );
      }
    }
  };

}

// GPU compatibility of the functor: must be declared before block_parallel_for is instantiated
namespace onika
{
  namespace parallel
  {
    template<class CellsT> struct BlockParallelForFunctorTraits< exaStamp::EllDecodeFunctor<CellsT> > { static inline constexpr bool CudaCompatible = true; };
    template<class T> struct ParallelForFunctorTraits< exaStamp::EllCopyFunctor<T> > { static inline constexpr bool CudaCompatible = true; };
    template<class PosT, class XFormT> struct BlockParallelForFunctorTraits< exaStamp::EllShortListFunctor<PosT,XFormT> > { static inline constexpr bool CudaCompatible = true; };
  }
}

namespace exaStamp
{

  // Plain device memory (not managed), grow only. Without GPU support it is never allocated.
  struct EllDeviceBytes
  {
    uint8_t * m_ptr = nullptr;
    size_t m_capacity = 0;
    size_t m_nb_alloc = 0;
    EllDeviceBytes() = default;
    EllDeviceBytes(const EllDeviceBytes&) = delete;
    EllDeviceBytes& operator = (const EllDeviceBytes&) = delete;
    ~EllDeviceBytes() { release(); }
    inline void release()
    {
#     ifdef ONIKA_CUDA_VERSION
      if( m_ptr != nullptr ) ONIKA_CU_CHECK_ERRORS( ONIKA_CU_FREE( m_ptr ) );
#     endif
      m_ptr = nullptr; m_capacity = 0;
    }
    inline void reserve( size_t n )
    {
      if( n <= m_capacity ) return;
      release();
      ++ m_nb_alloc;
      m_capacity = n + n / 16;
#     ifdef ONIKA_CUDA_VERSION
      void * p = nullptr;
      ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MALLOC( &p , m_capacity ) );
      m_ptr = static_cast<uint8_t*>( p );
#     endif
    }
  };

  // Pinned (page-locked) host memory, grow only : the source of fast host to GPU DMA copies. Without GPU support,
  // plain host memory (never used).
  struct EllPinnedBytes
  {
    uint8_t * m_ptr = nullptr;
    size_t m_capacity = 0;
    EllPinnedBytes() = default;
    EllPinnedBytes(const EllPinnedBytes&) = delete;
    EllPinnedBytes& operator = (const EllPinnedBytes&) = delete;
    ~EllPinnedBytes() { release(); }
    inline void release()
    {
      if( m_ptr != nullptr )
      {
#       if defined(ONIKA_HIP_VERSION)
        ONIKA_CU_CHECK_ERRORS( hipHostFree( m_ptr ) );
#       elif defined(ONIKA_CUDA_VERSION)
        ONIKA_CU_CHECK_ERRORS( cudaFreeHost( m_ptr ) );
#       else
        std::free( m_ptr );
#       endif
      }
      m_ptr = nullptr; m_capacity = 0;
    }
    inline void reserve( size_t n )
    {
      if( n <= m_capacity ) return;
      release();
      m_capacity = n + n / 16;
      void * p = nullptr;
#     if defined(ONIKA_HIP_VERSION)
      ONIKA_CU_CHECK_ERRORS( hipHostMalloc( &p , m_capacity , hipHostMallocDefault ) );
#     elif defined(ONIKA_CUDA_VERSION)
      ONIKA_CU_CHECK_ERRORS( cudaMallocHost( &p , m_capacity ) );
#     else
      p = std::malloc( m_capacity );
#     endif
      m_ptr = static_cast<uint8_t*>( p );
    }
  };

  // Device copy of chunk neighbor streams written on the host (CPU list builder), in managed memory: read by the
  // GPU, they would migrate page by page (on faults or by prefetch), at ~1.5-2 GB/s on MI250X, and back to the host
  // at the next build. A copy from managed memory is no faster (0.5 GB/s on MI250X: not a direct DMA). So the host
  // threads first copy the streams into a pinned buffer (host memory speed), then one DMA moves it to the device
  // (host-GPU link speed); the managed pages stay on the host. The stream pool is copied as a whole (offsets kept),
  // the few cell streams allocated outside of it are appended; the per cell pointer table is rebased on the device copy.
  struct EllStreamCopy
  {
    EllDeviceBytes m_data;
    EllDeviceBytes m_table;
    EllPinnedBytes m_staging;
    std::vector<const uint16_t *> m_host_table;
    size_t m_bytes = 0;    // bytes copied by the last stage()
    size_t m_n_dyn = 0;    // cell streams outside of the pool in the last stage()
    double m_host_ms = 0.; // last stage() : copy to the pinned buffer
    double m_dma_ms = 0.;  // last stage() : DMA to the device (and pointer table)

    // parallel memcpy (host threads), by blocks of 1 MiB
    static inline void parallel_copy( uint8_t * dst , const uint8_t * src , size_t bytes )
    {
      static constexpr size_t B = size_t(1) << 20;
      const ssize_t nb = ( bytes + B - 1 ) / B;
#     pragma omp parallel for schedule(static)
      for(ssize_t i=0;i<nb;i++)
      {
        const size_t o = size_t(i) * B;
        std::memcpy( dst + o , src + o , std::min( B , bytes - o ) );
      }
    }

    inline const uint16_t * const * stage( const GridChunkNeighbors& cn )
    {
      static constexpr size_t AL = 256;
      auto align = []( size_t x ) { return ( x + AL - 1 ) / AL * AL; };
      cn.require_streams();
      const auto& pool = cn.m_fixed_stream_pool;
      const size_t n = cn.m_cell_stream.size();
      const size_t pool_bytes = align( pool.capacity() > 0 ? pool.memory_bytes() : 0 );
      size_t dyn_bytes = 0;
      m_n_dyn = 0;
      for(size_t c=0;c<n;c++)
      {
        const uint16_t * st = cn.m_cell_stream[c];
        if( st != nullptr && ! pool.contains( st ) ) { dyn_bytes += align( cn.m_cell_stream_size[c] ); ++ m_n_dyn; }
      }
      m_bytes = pool_bytes + dyn_bytes;
      m_data.reserve( m_bytes );
      m_table.reserve( n * sizeof(const uint16_t *) );
      m_host_table.assign( n , nullptr );
#     ifdef ONIKA_CUDA_VERSION
      using ms_t = std::chrono::duration<double,std::milli>;
      const auto t0 = std::chrono::steady_clock::now();
      m_staging.reserve( m_bytes );
      if( pool_bytes > 0 ) parallel_copy( m_staging.m_ptr , pool.base_ptr() , pool.memory_bytes() );
      size_t off = pool_bytes;
      for(size_t c=0;c<n;c++)
      {
        const uint16_t * st = cn.m_cell_stream[c];
        if( st == nullptr ) continue;
        if( pool.contains( st ) )
        {
          m_host_table[c] = reinterpret_cast<const uint16_t *>( m_data.m_ptr + ( reinterpret_cast<const uint8_t *>(st) - pool.base_ptr() ) );
        }
        else
        {
          const size_t sz = cn.m_cell_stream_size[c];
          std::memcpy( m_staging.m_ptr + off , st , sz );
          m_host_table[c] = reinterpret_cast<const uint16_t *>( m_data.m_ptr + off );
          off += align( sz );
        }
      }
      const auto t1 = std::chrono::steady_clock::now();
      if( m_bytes > 0 ) ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( m_data.m_ptr , m_staging.m_ptr , m_bytes , 0 ) );
      if( n > 0 ) ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( m_table.m_ptr , m_host_table.data() , n * sizeof(const uint16_t *) , 0 ) );
      ONIKA_CU_CHECK_ERRORS( ONIKA_CU_STREAM_SYNCHRONIZE( 0 ) );
      const auto t2 = std::chrono::steady_clock::now();
      m_host_ms = ms_t(t1-t0).count();
      m_dma_ms = ms_t(t2-t1).count();
#     endif
      return reinterpret_cast<const uint16_t * const *>( m_table.m_ptr );
    }
  };

  // copies n elements of src into dst (device memory on GPU), returns the copy
  template<class T>
  inline const T * ell_copy( EllBuffer<T>& dst, const T * src, size_t n, bool on_gpu, onika::parallel::ParallelExecutionContext * pec )
  {
    dst.reserve( n , on_gpu );
    onika::parallel::parallel_for( n , EllCopyFunctor<T>{ src , dst.data() } , pec );
    return dst.data();
  }

  // A counter updated by a kernel (largest count of a list build). On GPU it is a device memory word, set and read by
  // the host with one small copy each: a kernel that updates a managed memory word once per particle is slow.
  inline void ell_word_set( EllBuffer<unsigned int>& b , unsigned int v )
  {
#   if defined(ONIKA_HIP_VERSION)
    if( b.m_device ) { ONIKA_CU_CHECK_ERRORS( hipMemcpy( b.m_ptr , &v , sizeof(unsigned int) , hipMemcpyHostToDevice ) ); return; }
#   elif defined(ONIKA_CUDA_VERSION)
    if( b.m_device ) { ONIKA_CU_CHECK_ERRORS( cudaMemcpy( b.m_ptr , &v , sizeof(unsigned int) , cudaMemcpyHostToDevice ) ); return; }
#   endif
    b.m_ptr[0] = v;
  }
  inline unsigned int ell_word_get( const EllBuffer<unsigned int>& b )
  {
#   if defined(ONIKA_HIP_VERSION)
    if( b.m_device ) { unsigned int v = 0; ONIKA_CU_CHECK_ERRORS( hipMemcpy( &v , b.m_ptr , sizeof(unsigned int) , hipMemcpyDeviceToHost ) ); return v; }
#   elif defined(ONIKA_CUDA_VERSION)
    if( b.m_device ) { unsigned int v = 0; ONIKA_CU_CHECK_ERRORS( cudaMemcpy( &v , b.m_ptr , sizeof(unsigned int) , cudaMemcpyDeviceToHost ) ); return v; }
#   endif
    return b.m_ptr[0];
  }

  // Part of the shared list within a shorter distance, see EllNeighbors::short_list. Same stride as the shared list.
  struct EllShortList
  {
    EllBuffer<uint32_t> m_nbh;
    EllBuffer<uint32_t> m_count;
    EllBuffer<unsigned int> m_max;
    unsigned int m_last_max = 0;
    size_t m_nb_particles = 0;
    uint64_t m_build_id = std::numeric_limits<uint64_t>::max();
    inline const uint32_t * nbh() const { return m_nbh.data(); }
    inline const uint32_t * count() const { return m_count.data(); }
  };

  // ELL list state. Only particles of the cells [gl, dims-gl) get a count; ghosts are only neighbors.
  struct EllNeighbors
  {
    EllBuffer<uint32_t> m_nbh;
    EllBuffer<uint32_t> m_count;
    EllBuffer<unsigned int> m_overflow;
    EllStreamCopy m_streams;     // device copy of host-written chunk neighbor streams
    uint64_t m_build_id = std::numeric_limits<uint64_t>::max();
    const void * m_chunk_neighbors = nullptr;   // the lists the ELL list was decoded from
    size_t m_ncells = 0;
    size_t m_stride = 0;
    unsigned int m_width = 0;
    ssize_t m_gl = -1;
    uint64_t m_nb_builds = 0;
    // direct build (operator chunk_neighbors_ell): the list is written by the neighbor builder itself, the chunk
    // neighbor streams are left empty. m_direct_pending: built, not yet seen by a consumer (which adopts the
    // chunk_neighbors_build_id value incremented after the builder ran).
    bool m_direct = false;
    bool m_direct_pending = false;
    std::map< double , EllShortList > m_short_lists;   // by distance

    inline const uint32_t * nbh() const { return m_nbh.data(); }
    inline const uint32_t * count() const { return m_count.data(); }
    inline size_t stride() const { return m_stride; }
    inline unsigned int width() const { return m_width; }

    // Neighbors within dist (cutoff + skin) of every particle, for kernels whose cutoff is much shorter than the longest
    // one of the simulation (EAM with long range Coulomb). Built from this list at the first call after a neighbor list
    // rebuild, so with the positions of the rebuild: the caller must run at each evaluation of the forces. The list
    // must hold the ghosts' neighbors (update called with gl=0) and have a build id.
    template<class PosT, class XFormT, class MakePecT>
    inline const EllShortList & short_list( double dist, const size_t * offset, size_t nall, const PosT * pos, const XFormT& xform, bool on_gpu, MakePecT && make_pec )
    {
      EllShortList & sl = m_short_lists[dist];
      if( sl.m_build_id == m_build_id && sl.m_nb_particles == nall ) return sl;
      sl.m_max.reserve( 1 , on_gpu );
      sl.m_count.reserve( m_stride , on_gpu );
      unsigned int width = sl.m_last_max + sl.m_last_max / 16 + 1;
      for(int pass=0;pass<2;pass++)
      {
        sl.m_nbh.reserve( m_stride * size_t(width) , on_gpu );
        ell_word_set( sl.m_max , 0 );
        onika::parallel::block_parallel_for( m_ncells , EllShortListFunctor<PosT,XFormT>{ offset, pos, nbh(), count(), m_stride, dist*dist, xform,
                                             sl.m_nbh.data(), sl.m_count.data(), width, sl.m_max.data() } , make_pec() );
        sl.m_last_max = ell_word_get( sl.m_max );
        if( sl.m_last_max <= width ) break;
        width = sl.m_last_max;
      }
      sl.m_build_id = m_build_id;
      sl.m_nb_particles = nall;
      onika::ldbg << "ELL short list: distance "<<dist<<", max "<<sl.m_last_max<<" neighbors of "<<m_width<<std::endl;
      return sl;
    }

    // Rebuilds the ELL list if the chunk neighbor lists changed (build id, cell count or list object), and in that
    // case first refreshes the grid's particle offsets, which the ELL indices refer to (the particle layout only
    // changes together with the neighbor lists). Returns true if it rebuilt.
    // build_id: value of slot chunk_neighbors_build_id, or nullptr if absent (then it always rebuilds).
    // streams_on_gpu: the streams were written by the GPU (chunk_neighbors_gpu), decode them in place.
    // gl: ghost layers excluded from the build (0 to build ghost cells' lists as well).
    // make_pec: callable returning the ParallelExecutionContext* of the build, only called when it rebuilds (an
    // operator's parallel_execution_context() that no parallel operation consumes is reported as a leak).
    template<class GridT, class MakePecT>
    inline bool update( GridT& grid, const GridChunkNeighbors& chunk_neighbors, const uint64_t * build_id, bool streams_on_gpu,
                        ssize_t gl, bool on_gpu, MakePecT && make_pec, const char* caller )
    {
      using onika::parallel::block_parallel_for;

      const size_t ncells = grid.number_of_cells();
      if( m_direct_pending && ncells == m_ncells && m_chunk_neighbors == static_cast<const void*>( &chunk_neighbors ) )
      {
        m_build_id = ( build_id != nullptr ) ? *build_id : std::numeric_limits<uint64_t>::max();
        m_direct_pending = false;
      }
      // a list built with fewer excluded ghost layers (m_gl <= gl) holds every list this caller reads
      const bool rebuild = ( build_id == nullptr && ! m_direct ) || ( build_id != nullptr && *build_id != m_build_id ) || ( ncells != m_ncells ) || ( gl < m_gl )
                        || ( m_chunk_neighbors != static_cast<const void*>( &chunk_neighbors ) );
      if( ! rebuild ) return false;
      if( m_direct )
      {
        onika::fatal_error() << caller << ": the ELL list was built by chunk_neighbors_ell and is out of date for this caller (gl "<<gl<<" < "<<m_gl
                             <<", or cell count / build id changed), and there are no chunk neighbor streams to rebuild it from" << std::endl;
      }
      const auto t0 = std::chrono::steady_clock::now();

      if( chunk_neighbors.m_chunk_size != 1 )
      {
        onika::fatal_error() << caller << ": ELL lists need chunk size 1, got "<<chunk_neighbors.m_chunk_size << std::endl;
      }
      grid.rebuild_particle_offsets();
      const size_t nall = grid.number_of_particles();
      const IJK dims = grid.dimension();
      auto cells = grid.cells();
      using CellsT = decltype(cells);

      m_width = chunk_neighbors.m_max_neighbors;
      m_stride = nall;
      // no initialization needed: the build kernel writes the count of every particle it processes and
      // only the first count entries of a particle are ever read
      m_nbh.reserve( m_stride * size_t(m_width) , on_gpu );
      m_count.reserve( m_stride , on_gpu );
      m_overflow.reserve( 1 , false );
      m_overflow.data()[0] = 0;
      if( on_gpu ) grid.check_cells_are_gpu_addressable();
      const bool stage = on_gpu && ! streams_on_gpu;
      const uint16_t * const * streams = stage ? m_streams.stage( chunk_neighbors ) : chunk_neighbors.data();
      const auto t1 = std::chrono::steady_clock::now();
      const IJK box = { dims.i - 2*gl , dims.j - 2*gl , dims.k - 2*gl };
      const size_t n_build_cells = ( box.i > 0 && box.j > 0 && box.k > 0 ) ? size_t(box.i) * box.j * box.k : 0;
      block_parallel_for( n_build_cells,
                          EllDecodeFunctor<CellsT>{ cells, grid.cell_particle_offset_data(), streams, dims,
                                                    m_nbh.data(), m_count.data(), m_stride, m_width, m_overflow.data(),
                                                    IJK{gl,gl,gl}, box },
                          make_pec() );
      if( m_overflow.data()[0] != 0 )
      {
        onika::fatal_error() << caller << ": "<<m_overflow.data()[0]<<" particles have more than m_max_neighbors="<<m_width<<" neighbors" << std::endl;
      }
      m_build_id = ( build_id != nullptr ) ? *build_id : std::numeric_limits<uint64_t>::max();
      m_chunk_neighbors = &chunk_neighbors;
      m_ncells = ncells;
      m_gl = gl;
      ++ m_nb_builds;
      using ms_t = std::chrono::duration<double,std::milli>;
      const auto t2 = std::chrono::steady_clock::now();
      onika::ldbg << caller << ": ELL list rebuilt (#"<<m_nb_builds<<"), "<<nall<<" particles x "<<m_width<<" neighbors max ("
           << (m_stride*m_width*sizeof(uint32_t))/(1024*1024) <<" MiB), "<<ms_t(t2-t0).count()<<" ms (";
      if( stage ) onika::ldbg << "copy of the streams to the GPU "<<ms_t(t1-t0).count()<<" ms for "<<m_streams.m_bytes/(1024*1024)
                              <<" MiB : to pinned memory "<<m_streams.m_host_ms<<" ms, DMA "<<m_streams.m_dma_ms<<" ms, "
                              <<m_streams.m_n_dyn<<" streams outside of the pool ; ";
      else onika::ldbg << ( on_gpu ? "streams already on the GPU ; " : "host ; " );
      onika::ldbg << "decode "<< ms_t(t2-t1).count()<<" ms), allocations nbh="<<m_nbh.m_nb_alloc<<" count="<<m_count.m_nb_alloc
                  <<" streams="<<m_streams.m_data.m_nb_alloc<<", build_id "<< ( build_id != nullptr ? "from chunk_neighbors_build_counter" : "absent: rebuilt at every call" ) << std::endl;
      return true;
    }
  };

  // shared by every instance of a kernel operator in the simulation graph (the operator is instantiated once
  // per place it appears: first iteration, time loop, ...), and by all ELL kernels, so that all reuse the same list
  struct EllNeighborsCache
  {
    std::shared_ptr<EllNeighbors> m_state;
    inline EllNeighbors & state()
    {
      if( m_state == nullptr ) m_state = std::make_shared<EllNeighbors>();
      return *m_state;
    }
  };

}

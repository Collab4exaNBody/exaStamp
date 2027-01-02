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

/*
 * rebuild_amr_gpu : same result as exaNBody's rebuild_amr with enforced_ordering 1 (sub-cells of each cell, particles sorted by
 * sub-cell, stable), with the sort done by a GPU kernel.
 *
 * rebuild_amr reads all the particles on the host at each rebuild. On a discrete GPU with managed memory, all the cells then
 * come back to the host page by page. It is hidden when move_particles already brought them back, and it has to be avoided
 * when move_particles_opt runs on the GPU (gpu_kernels: true). The host only computes the sub-cell offsets of each cell here.
 *
 * Without GPU, the same functor runs with OpenMP. Selected by 'rebuild_amr_impl: rebuild_amr_gpu'.
 */

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_context.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/block_parallel_for.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_algorithm.h>
#include <exanb/amr/amr_grid.h>
#include <exanb/amr/amr_grid_algorithm.h>
#include <exaStamp/ell_neighbors.h>
#include <exaStamp/gpu_cells_check.h>

#include <vector>
#include <cstring>
#include <algorithm>
#include <type_traits>
#include <iostream>

namespace exaStamp
{
  using namespace exanb;

  namespace amr_gpu_details
  {
    // unsigned integer used to copy a field, as wide as its alignment allows
    template<size_t A> struct CopyWord { using type __attribute__((__may_alias__)) = uint8_t; };
    template<> struct CopyWord<2> { using type __attribute__((__may_alias__)) = uint16_t; };
    template<> struct CopyWord<4> { using type __attribute__((__may_alias__)) = uint32_t; };
    template<> struct CopyWord<8> { using type __attribute__((__may_alias__)) = uint64_t; };

    // applies a permutation to the particles of a cell: particle p goes to dst[p]. In place, one word per particle at a time,
    // through tmp. Every thread of the block calls it.
    template<class T>
    ONIKA_HOST_DEVICE_FUNC inline void permute_field( T * __restrict__ x, const uint32_t * __restrict__ dst, uint64_t * __restrict__ tmp, uint32_t n )
    {
      static_assert( std::is_trivially_copyable_v<T> );
      using WordT = typename CopyWord< ( alignof(T) < 8 ) ? alignof(T) : 8 >::type;
      static constexpr size_t WORDS = sizeof(T) / sizeof(WordT);
      WordT * __restrict__ xw = reinterpret_cast<WordT*>( x );
      for(size_t w=0;w<WORDS;w++)
      {
        for(uint32_t p=ONIKA_CU_THREAD_IDX;p<n;p+=ONIKA_CU_BLOCK_SIZE) tmp[ dst[p] ] = xw[ p*WORDS + w ];
        ONIKA_CU_BLOCK_SYNC();
        for(uint32_t p=ONIKA_CU_THREAD_IDX;p<n;p+=ONIKA_CU_BLOCK_SIZE) xw[ p*WORDS + w ] = static_cast<WordT>( tmp[p] );
        ONIKA_CU_BLOCK_SYNC();
      }
    }

    template<class CellT, class TupleT> struct SortFunctor;
    template<class CellT, class... ids>
    struct SortFunctor< CellT , onika::soatl::FieldTuple<ids...> >
    {
      CellT * m_cells = nullptr;
      IJK m_dims = {0,0,0};
      IJK m_offset = {0,0,0};
      Vec3d m_origin = {0.,0.,0.};
      double m_cell_size = 1.0;
      const uint64_t * m_start = nullptr;       // first flat particle index of each cell
      const size_t * m_sg_start = nullptr;
      uint32_t * m_sg_cells = nullptr;
      uint32_t * m_sub = nullptr;               // per particle: sub-cell
      uint32_t * m_dst = nullptr;               // per particle: final index in its cell
      uint64_t * m_tmp = nullptr;               // per particle: 8 bytes

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t c ) const
      {
        const ssize_t sgsize = m_sg_start[c+1] - m_sg_start[c];
        if( sgsize <= 0 ) return;
        ssize_t side = 1;
        while( side*side*side < sgsize+1 ) ++ side;
        const uint32_t n = m_start[c+1] - m_start[c];
        uint32_t * __restrict__ sub = m_sub + m_start[c];
        uint32_t * __restrict__ dst = m_dst + m_start[c];
        uint32_t * __restrict__ sg_cells = m_sg_cells + m_sg_start[c];
        const IJK loc = grid_index_to_ijk( m_dims, c );
        const Vec3d low = m_origin + ( ( m_offset + loc ) * m_cell_size );
        const double * __restrict__ rx = m_cells[c][field::rx];
        const double * __restrict__ ry = m_cells[c][field::ry];
        const double * __restrict__ rz = m_cells[c][field::rz];
        for(uint32_t p=ONIKA_CU_THREAD_IDX;p<n;p+=ONIKA_CU_BLOCK_SIZE)
        {
          const Vec3d r = ( Vec3d{ rx[p], ry[p], rz[p] } - low ) / m_cell_size;
          ssize_t i = static_cast<ssize_t>( r.x * side ), j = static_cast<ssize_t>( r.y * side ), k = static_cast<ssize_t>( r.z * side );
          i = i < 0 ? 0 : ( i >= side ? side-1 : i );
          j = j < 0 ? 0 : ( j >= side ? side-1 : j );
          k = k < 0 ? 0 : ( k >= side ? side-1 : k );
          sub[p] = grid_ijk_to_index( IJK{side,side,side} , IJK{i,j,k} );
        }
        ONIKA_CU_BLOCK_SYNC();
        for(uint32_t p=ONIKA_CU_THREAD_IDX;p<n;p+=ONIKA_CU_BLOCK_SIZE)
        {
          const uint32_t sp = sub[p];
          uint32_t rank = 0;
          for(uint32_t q=0;q<n;q++) rank += ( sub[q] < sp ) || ( sub[q] == sp && q < p );
          dst[p] = rank;
        }
        // particles in the sub-cells 0 to s
        for(ssize_t s=ONIKA_CU_THREAD_IDX;s<sgsize;s+=ONIKA_CU_BLOCK_SIZE)
        {
          uint32_t count = 0;
          for(uint32_t q=0;q<n;q++) count += ( ssize_t(sub[q]) <= s );
          sg_cells[s] = count;
        }
        ONIKA_CU_BLOCK_SYNC();
        ( ... , permute_field( m_cells[c][ onika::soatl::FieldId<ids>{} ] , dst , m_tmp + m_start[c] , n ) );
      }
    };
  }
}

namespace onika
{
  namespace parallel
  {
    template<class CellT, class TupleT> struct BlockParallelForFunctorTraits< exaStamp::amr_gpu_details::SortFunctor<CellT,TupleT> >
    {
      static inline constexpr bool CudaCompatible = true;
    };
  }
}

namespace exaStamp
{
  using namespace exanb;

  template<typename GridT>
  class RebuildAmrGpu : public OperatorNode
  {
    using CellParticles = typename GridT::CellParticles;
    using ParticleTuple = typename CellParticles::TupleValueType;
    static inline constexpr size_t MAX_CELL_PARTICLES = 8192;   // the kernel compares all pairs of particles of a cell

    ADD_SLOT( double  , sub_grid_density , INPUT , 6.5 , DocString{"target number of particles per sub-cell"} );
    ADD_SLOT( bool    , verify           , INPUT , false , DocString{"also run the host version and compare (slow, for validation)"} );
    ADD_SLOT( GridT   , grid             , INPUT_OUTPUT );
    ADD_SLOT( AmrGrid , amr              , INPUT_OUTPUT );

    onika::memory::CudaMMVector<uint64_t> m_start;
    EllBuffer<uint32_t> m_sub;
    EllBuffer<uint32_t> m_dst;
    EllBuffer<uint64_t> m_tmp;
    GpuCellsCheck m_cells_check;

  public:
    inline std::string documentation() const override final
    {
      return "Same as rebuild_amr with enforced_ordering 1: divides cells into sub-cells and sorts their particles by sub-cell, with a GPU kernel.";
    }

    inline void execute () override final
    {
      GridT& g = *grid;
      const size_t n_cells = g.number_of_cells();
      const bool on_gpu = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      auto * cells = g.cells();

      m_start.resize( n_cells + 1 );
      uint64_t n_particles = 0;
      size_t max_n = 0;
      for(size_t c=0;c<n_cells;c++) { m_start[c] = n_particles; n_particles += cells[c].size(); max_n = std::max( max_n , cells[c].size() ); }
      m_start[n_cells] = n_particles;

      amr->m_z_curve = false;
      if( max_n > MAX_CELL_PARTICLES || ( on_gpu && ! m_cells_check.all_addressable( cells, n_cells, g.cell_allocator() ) ) )
      {
        amr->clear_sub_grids( n_cells );
        rebuild_sub_grids( ldbg, g, *amr, *sub_grid_density );
        return;
      }

      std::vector< std::vector<ParticleTuple> > before;
      if( *verify ) before = snapshot( g );

      // same sub-cells as rebuild_sub_grids. The vectors keep their memory from one rebuild to the next.
      auto & sg_start = amr->sub_grid_start();
      auto & sg_cells = amr->sub_grid_cells();
      sg_start.resize( n_cells + 1 );
      sg_start[0] = 0;
      size_t last_n = 0, last_size = 0;
      for(size_t c=0;c<n_cells;c++)
      {
        const size_t n = cells[c].size();
        if( n != last_n ) { const size_t side = sub_grid_size( n , *sub_grid_density ); last_n = n; last_size = side > 0 ? side*side*side - 1 : 0; }
        sg_start[c+1] = sg_start[c] + last_size;
      }
      sg_cells.resize( sg_start[n_cells] );

      m_sub.reserve( n_particles , on_gpu );
      m_dst.reserve( n_particles , on_gpu );
      m_tmp.reserve( n_particles , on_gpu );
      onika::parallel::block_parallel_for( n_cells
        , amr_gpu_details::SortFunctor<CellParticles,ParticleTuple>{ cells, g.dimension(), g.offset(), g.origin(), g.cell_size(), m_start.data()
                                                                   , sg_start.data(), sg_cells.data(), m_sub.data(), m_dst.data(), m_tmp.data() }
        , parallel_execution_context("amr_sort") );   // waits for completion

      if( *verify ) compare_with_host( g , before );
    }

  private:
    static inline std::vector< std::vector<ParticleTuple> > snapshot( GridT& g )
    {
      std::vector< std::vector<ParticleTuple> > v( g.number_of_cells() );
      for(size_t c=0;c<v.size();c++) for(size_t j=0;j<g.cells()[c].size();j++) v[c].push_back( g.cells()[c][j] );
      return v;
    }

    static inline void restore( GridT& g , const std::vector< std::vector<ParticleTuple> >& v )
    {
      for(size_t c=0;c<v.size();c++) for(size_t j=0;j<v[c].size();j++) g.cells()[c].set_tuple( j , v[c][j] );
    }

    // byte comparison of all fields (some field types have no operator ==)
    static inline bool same_particle( const ParticleTuple& a , const ParticleTuple& b )
    {
      bool same = true;
      a.apply_fields( [&]( auto f , const auto& va ) { const auto vb = b[f]; same = same && std::memcmp( &va , &vb , sizeof(vb) ) == 0; } );
      return same;
    }

    inline void compare_with_host( GridT& g , const std::vector< std::vector<ParticleTuple> >& before )
    {
      const auto gpu = snapshot( g );
      restore( g , before );
      AmrGrid host_amr;
      host_amr.clear_sub_grids( g.number_of_cells() );
      rebuild_sub_grids( ldbg, g, host_amr, *sub_grid_density );
      const auto host = snapshot( g );
      size_t n = 0, bad_particles = 0, bad_offsets = 0;
      for(size_t c=0;c<host.size();c++) for(size_t j=0;j<host[c].size();j++) { ++ n; if( ! same_particle( gpu[c][j] , host[c][j] ) ) ++ bad_particles; }
      const bool same_size = host_amr.sub_grid_cells().size() == amr->sub_grid_cells().size() && host_amr.sub_grid_start().size() == amr->sub_grid_start().size();
      if( ! same_size ) ++ bad_offsets;
      else
      {
        for(size_t i=0;i<host_amr.sub_grid_start().size();i++) if( host_amr.sub_grid_start()[i] != amr->sub_grid_start()[i] ) ++ bad_offsets;
        for(size_t i=0;i<host_amr.sub_grid_cells().size();i++) if( host_amr.sub_grid_cells()[i] != amr->sub_grid_cells()[i] ) ++ bad_offsets;
      }
      std::cout << "rebuild_amr_gpu: verify: " << n << " particles, " << amr->sub_grid_cells().size() << " sub-cell offsets, differences: particles=" << bad_particles
                << " offsets=" << bad_offsets << ( bad_particles + bad_offsets == 0 ? " OK" : " FAILED" ) << std::endl;
      restore( g , gpu );
    }
  };

  ONIKA_AUTORUN_INIT(rebuild_amr_gpu)
  {
    OperatorNodeFactory::instance()->register_factory( "rebuild_amr_gpu", make_grid_variant_operator< RebuildAmrGpu > );
  }

}

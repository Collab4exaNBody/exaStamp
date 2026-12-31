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
 * chunk_neighbors_gpu : GPU construction of exanb::GridChunkNeighbors.
 *
 * Produces exactly the same per-cell encoded streams as exaNBody's CPU operator
 * 'chunk_neighbors' (chunk_size = 1, non random-access mode), so every consumer
 * of the 'chunk_neighbors' slot works unchanged.
 *
 * Ordering : the CPU builder sorts each particle's list by (encoded cell, particle index).
 * Encoded cell values grow with (k,j,i), so scanning neighbor cells in k,j,i order
 * and their particles in index order yields the sorted, duplicate-free list directly.
 *
 * Pruning : particles of a cell are sorted by AMR sub-cell (contiguous, increasing index
 * ranges). Sub-cells of a neighbor cell are scanned in index order, and skipped when the
 * bounding box of their particles is out of range of the particle of interest. For a
 * non-orthogonal xform the grid-frame box distance is scaled by a lower bound of the
 * smallest singular value, so pruning never removes a pair the exact test would accept.
 *
 * Passes, one GPU block per cell, one thread per particle (or sub-cell) of that cell :
 *   0. bbox  : particle bounding box of each cell and of each sub-cell (if pruning)
 *   1. count : stream length, neighbor count and half-symmetric count per particle
 *   2. host  : per-cell sizes, per-particle positions, stream pool allocation
 *   3. fill  : write the encoded streams and the optional particle offset tables
 *
 * Stream layout written for each cell (see exanb/particle_neighbors/chunk_neighbors_execute.h) :
 *   [ offset table (n+1) x uint32 ] [ dual table n x uint32 ]   (optional)
 *   for each particle : n_cells , { cell_enc , n , p_b[0..n-1] } x n_cells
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
#include <exanb/core/domain.h>
#include <exanb/core/xform.h>
#include <exanb/amr/amr_grid.h>
#include <exanb/amr/amr_grid_algorithm.h>

#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exanb/particle_neighbors/chunk_neighbors_config.h>
#include <exanb/particle_neighbors/chunk_neighbors_scratch.h>
#include <exanb/particle_neighbors/chunk_neighbors_host_write_accessor.h>
#include <exanb/particle_neighbors/chunk_neighbors_execute.h>

#include <exaStamp/ell_neighbors.h>
#include <exaStamp/gpu_prefetch.h>
#include <chrono>
#include <cstring>
#include <algorithm>

namespace exaStamp
{
  using namespace exanb;

  // positions by flat particle index, in device memory on GPU: the kernels below read them for each pair tested, and
  // the cells are in host memory on a discrete GPU without device mirror
  struct alignas(32) NbhPackedPosition { double x, y, z, pad; };

  template<class CellT>
  struct NbhPackFunctor
  {
    const CellT * m_cells = nullptr;
    const uint64_t * m_particle_start = nullptr;
    NbhPackedPosition * m_pos = nullptr;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t c ) const
    {
      const uint64_t start = m_particle_start[c];
      const unsigned int n = m_particle_start[c+1] - start;
      const double * __restrict__ rx = m_cells[c][ field::rx ];
      const double * __restrict__ ry = m_cells[c][ field::ry ];
      const double * __restrict__ rz = m_cells[c][ field::rz ];
      for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE) m_pos[start+p] = NbhPackedPosition{ rx[p] , ry[p] , rz[p] , 0.0 };
    }
  };

  // Ell = true (operator chunk_neighbors_ell): no streams, the neighbors are written as flat particle indices into
  // an ELL list ([slot * m_ell_stride + particle], same order as the streams), with their count; m_ell_max gets the
  // largest count (the list is redone wider if it exceeds m_ell_width).
  template<bool Fill, bool Ell=false>
  struct ChunkNeighborsGpuFunctor
  {
    uint32_t * m_ell_nbh = nullptr;
    uint32_t * m_ell_count = nullptr;
    size_t m_ell_stride = 0;
    unsigned int m_ell_width = 0;
    unsigned int * m_ell_max = nullptr;

    const NbhPackedPosition * m_pos = nullptr;
    IJK m_dims = {0,0,0};
    ssize_t m_ghost_layers = 0;
    ssize_t m_max_gap = 1;
    double m_rcut2 = 0.0;
    Mat3d m_xform = {};
    bool m_xform_identity = false;                // skip the xform product (exact: x*1+y*0+z*0 = x), saves 15 fp64 ops per test
    bool m_half_symmetric = false;
    bool m_skip_ghosts = false;
    bool m_dual_offset = false;
    unsigned int m_num_offset_tables = 0;
    const uint64_t * m_particle_start = nullptr; // first flat particle index of each cell (n_cells+1)
    uint32_t * m_stream_words = nullptr;          // count pass : stream words per particle
    uint32_t * m_nbh_count = nullptr;             // count pass : neighbors per particle
    uint32_t * m_sym_count = nullptr;             // count pass : neighbors before particle (dual offset table)
    uint32_t * m_pair_tests = nullptr;            // count pass, optional : distance tests per particle (statistics)
    uint32_t * m_box_tests = nullptr;             // count pass, optional : box tests per particle (statistics)
    uint32_t * m_warp_tests = nullptr;            // count pass, optional : distance tests executed by the particle's warp (statistics)
    const uint32_t * m_stream_pos = nullptr;      // fill pass : particle stream start, after offset tables
    uint16_t * const * m_cell_streams = nullptr;  // fill pass : per cell output streams

    // sub-cell pruning (AMR sub-cells : contiguous, increasing particle ranges inside each cell)
    const size_t * m_sg_start = nullptr;          // amr.sub_grid_start() or nullptr (one sub-cell per cell)
    const uint32_t * m_sg_cells = nullptr;        // amr.sub_grid_cells()
    const double * m_cell_bbox = nullptr;         // per cell bounding box of its particles (grid frame), 6 values
    const double * m_sub_bbox = nullptr;          // per sub-cell bounding box, index sub_grid_start[c] + c + s
    double m_sigma2 = 1.0;                        // lower bound of the smallest eigenvalue of xform^T.xform
    double m_prune_rcut2 = 0.0;                   // rcut2 with a safety margin, for box tests only
    bool m_prune = false;

    // true if no particle inside box b can be within the cutoff of point (x,y,z) : |X.d|^2 >= sigma2.|d|^2
    ONIKA_HOST_DEVICE_FUNC inline bool box_out_of_range( const double * b , double x, double y, double z ) const
    {
      const double ex = ( b[0] - x > x - b[3] ) ? b[0] - x : x - b[3];
      const double ey = ( b[1] - y > y - b[4] ) ? b[1] - y : y - b[4];
      const double ez = ( b[2] - z > z - b[5] ) ? b[2] - z : z - b[5];
      const double dx = ( ex > 0.0 ) ? ex : 0.0;
      const double dy = ( ey > 0.0 ) ? ey : 0.0;
      const double dz = ( ez > 0.0 ) ? ez : 0.0;
      return ( dx*dx + dy*dy + dz*dz ) * m_sigma2 > m_prune_rcut2;
    }

    // statistics only : true if any lane of the warp still at this point has 'x' true
    ONIKA_HOST_DEVICE_FUNC static inline bool warp_any( bool x )
    {
#     if defined(__HIP_DEVICE_COMPILE__)
      return __any( x );
#     elif defined(__CUDA_ARCH__)
      return __any_sync( __activemask() , x );
#     else
      return x;
#     endif
    }

    ONIKA_HOST_DEVICE_FUNC inline bool is_ghost(const IJK& l) const
    {
      return l.i < m_ghost_layers || l.i >= m_dims.i - m_ghost_layers
          || l.j < m_ghost_layers || l.j >= m_dims.j - m_ghost_layers
          || l.k < m_ghost_layers || l.k >= m_dims.k - m_ghost_layers ;
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t cell_a ) const
    {
      const unsigned int n_a = m_particle_start[cell_a+1] - m_particle_start[cell_a];
      if( n_a == 0 ) return;

      const IJK loc_a = grid_index_to_ijk( m_dims , cell_a );
      const ssize_t si = ( loc_a.i - m_max_gap > 0 ) ? loc_a.i - m_max_gap : 0;
      const ssize_t sj = ( loc_a.j - m_max_gap > 0 ) ? loc_a.j - m_max_gap : 0;
      const ssize_t sk = ( loc_a.k - m_max_gap > 0 ) ? loc_a.k - m_max_gap : 0;
      const ssize_t ei = ( loc_a.i + m_max_gap < m_dims.i - 1 ) ? loc_a.i + m_max_gap : m_dims.i - 1;
      const ssize_t ej = ( loc_a.j + m_max_gap < m_dims.j - 1 ) ? loc_a.j + m_max_gap : m_dims.j - 1;
      const ssize_t ek = ( loc_a.k + m_max_gap < m_dims.k - 1 ) ? loc_a.k + m_max_gap : m_dims.k - 1;

      const size_t offset_table_words = ( m_num_offset_tables >= 1 ) ? ( ( n_a + 1 ) * 2 + ( m_dual_offset ? n_a * 2 : 0 ) ) : 0 ;
      uint16_t * cell_stream = nullptr;
      if constexpr ( Fill ) { cell_stream = m_cell_streams[cell_a]; }

      for( unsigned int p_a = ONIKA_CU_THREAD_IDX ; p_a < n_a ; p_a += ONIKA_CU_BLOCK_SIZE )
      {
        const uint64_t gp = m_particle_start[cell_a] + p_a;
        const NbhPackedPosition pos_a = m_pos[gp];
        const double xa = pos_a.x;
        const double ya = pos_a.y;
        const double za = pos_a.z;

        uint16_t * out = nullptr;
        uint32_t pos = 1; // word 0 holds the neighbor cell counter
        if constexpr ( Fill ) { out = cell_stream + offset_table_words + m_stream_pos[gp]; }

        uint32_t n_cells_b = 0;
        uint32_t n_nbh = 0;
        uint32_t n_sym = 0;
        uint32_t n_pair_tests = 0;
        uint32_t n_box_tests = 0;
        uint32_t n_warp_tests = 0;

        for( ssize_t kb = sk ; kb <= ek ; kb++ )
        for( ssize_t jb = sj ; jb <= ej ; jb++ )
        for( ssize_t ib = si ; ib <= ei ; ib++ )
        {
          const IJK loc_b = { ib, jb, kb };
          if( m_skip_ghosts && is_ghost(loc_b) ) continue;
          const uint64_t cell_b = grid_ijk_to_index( m_dims , loc_b );
          const uint64_t start_b = m_particle_start[cell_b];
          const unsigned int n_b = m_particle_start[cell_b+1] - start_b;
          if( n_b == 0 ) continue;
          ++ n_box_tests;
          const bool cell_out = m_prune && box_out_of_range( m_cell_bbox + cell_b * 6 , xa, ya, za );
          if( cell_out )
          {
            // statistics : the warp still runs the sub-cells other lanes need
            if( m_warp_tests != nullptr )
            {
              size_t sgs = 0; unsigned int nsb = 1;
              if( m_sg_start != nullptr ) { sgs = m_sg_start[cell_b]; nsb = m_sg_start[cell_b+1] - sgs + 1; }
              for( unsigned int s = 0 ; s < nsb ; s++ )
              {
                const unsigned int ps = ( s > 0 ) ? m_sg_cells[ sgs + s - 1 ] : 0;
                const unsigned int pe = ( s + 1 < nsb ) ? m_sg_cells[ sgs + s ] : n_b;
                if( pe <= ps ) continue;
                n_warp_tests += warp_any( false ) ? ( pe - ps ) : 0;
              }
            }
            continue;
          }

          const NbhPackedPosition * __restrict__ pos_b = m_pos + start_b;
          const uint16_t cell_b_enc = encode_cell_index( loc_b - loc_a );

          size_t sgstart_b = 0;
          unsigned int n_sub_b = 1;
          if( m_sg_start != nullptr ) { sgstart_b = m_sg_start[cell_b]; n_sub_b = m_sg_start[cell_b+1] - sgstart_b + 1; }

          uint32_t cnt = 0;
          uint32_t cnt_pos = 0;
          // sub-cells in index order : their particle ranges are contiguous and increasing, so p_b stays sorted
          for( unsigned int s = 0 ; s < n_sub_b ; s++ )
          {
          const unsigned int p_start_b = ( s > 0 ) ? m_sg_cells[ sgstart_b + s - 1 ] : 0;
          const unsigned int p_end_b = ( s + 1 < n_sub_b ) ? m_sg_cells[ sgstart_b + s ] : n_b;
          if( p_end_b <= p_start_b ) continue;
          const bool sub_out = m_prune && n_sub_b > 1 && box_out_of_range( m_sub_bbox + ( sgstart_b + cell_b + s ) * 6 , xa, ya, za );
          if( m_prune && n_sub_b > 1 ) ++ n_box_tests;
          if( m_warp_tests != nullptr ) n_warp_tests += warp_any( ! sub_out ) ? ( p_end_b - p_start_b ) : 0;
          if( sub_out ) continue;
          n_pair_tests += p_end_b - p_start_b;
          for( unsigned int p_b = p_start_b ; p_b < p_end_b ; p_b++ )
          {
            if( cell_a == cell_b && p_a == p_b ) continue;
            if( m_half_symmetric && ( cell_a < cell_b || ( cell_a == cell_b && p_a < p_b ) ) ) continue;
            const NbhPackedPosition b = pos_b[p_b];
            const Vec3d d = { xa - b.x , ya - b.y , za - b.z };
            const Vec3d dr = m_xform_identity ? d : m_xform * d;
            const double d2 = dr.x*dr.x + dr.y*dr.y + dr.z*dr.z;
            if( !( d2 > 0.0 && d2 <= m_rcut2 ) ) continue;
            if constexpr ( Ell )
            {
              const uint32_t slot = n_nbh + cnt;
              if( slot < m_ell_width ) m_ell_nbh[ size_t(slot) * m_ell_stride + gp ] = static_cast<uint32_t>( start_b + p_b );
            }
            if( cnt == 0 )
            {
              ++ n_cells_b;
              if constexpr ( Fill ) { out[pos] = cell_b_enc; cnt_pos = pos + 1; }
              pos += 2;
            }
            ++ cnt;
            if constexpr ( Fill ) { out[pos] = p_b; }
            ++ pos;
            if( cell_b < cell_a || ( cell_b == cell_a && p_b < p_a ) ) ++ n_sym;
          }
          }
          if constexpr ( Fill ) { if( cnt > 0 ) out[cnt_pos] = cnt; }
          n_nbh += cnt;
        }

        if constexpr ( Fill )
        {
          out[0] = n_cells_b;
          if( m_num_offset_tables >= 1 )
          {
            const uint32_t offset = m_stream_pos[gp] + m_num_offset_tables;
            cell_stream[ p_a*2 + 0 ] = offset;
            cell_stream[ p_a*2 + 1 ] = offset >> 16;
            if( p_a == n_a - 1 ) // close main offset table with total stream size
            {
              const uint32_t end_offset = offset + pos;
              cell_stream[ n_a*2 + 0 ] = end_offset;
              cell_stream[ n_a*2 + 1 ] = end_offset >> 16;
            }
            if( m_dual_offset )
            {
              cell_stream[ ( n_a + 1 + p_a ) * 2 + 0 ] = n_sym;
              cell_stream[ ( n_a + 1 + p_a ) * 2 + 1 ] = n_sym >> 16;
            }
          }
        }
        else if constexpr ( Ell )
        {
          m_ell_count[gp] = n_nbh;
          ONIKA_CU_ATOMIC_MAX( *m_ell_max , n_nbh );
        }
        else
        {
          m_stream_words[gp] = pos;
          m_nbh_count[gp] = n_nbh;
          m_sym_count[gp] = n_sym;
          if( m_pair_tests != nullptr ) { m_pair_tests[gp] = n_pair_tests; m_box_tests[gp] = n_box_tests; m_warp_tests[gp] = n_warp_tests; }
        }
      }
    }
  };

  // Bounding boxes (grid frame) of the particles of each cell and of each of its AMR sub-cells.
  // Real particle extents are used, not the geometric sub-cell boxes : rebuild_amr clamps particles
  // lying slightly outside their cell into the border sub-cells.
  struct SubCellBBoxFunctor
  {
    static inline constexpr double EMPTY = 1.0e150; // empty box : lo=+EMPTY, hi=-EMPTY, always out of range
    const uint64_t * m_particle_start = nullptr;
    const NbhPackedPosition * m_pos = nullptr;
    const size_t * m_sg_start = nullptr;
    const uint32_t * m_sg_cells = nullptr;
    double * m_cell_bbox = nullptr;
    double * m_sub_bbox = nullptr;

    ONIKA_HOST_DEVICE_FUNC static inline void range_bbox( const NbhPackedPosition* pos, unsigned int s, unsigned int e, double * b )
    {
      double b0=EMPTY, b1=EMPTY, b2=EMPTY, b3=-EMPTY, b4=-EMPTY, b5=-EMPTY;
      for(unsigned int p=s;p<e;p++)
      {
        const double x=pos[p].x, y=pos[p].y, z=pos[p].z;
        b0 = ( x < b0 ) ? x : b0;  b3 = ( x > b3 ) ? x : b3;
        b1 = ( y < b1 ) ? y : b1;  b4 = ( y > b4 ) ? y : b4;
        b2 = ( z < b2 ) ? z : b2;  b5 = ( z > b5 ) ? z : b5;
      }
      b[0]=b0; b[1]=b1; b[2]=b2; b[3]=b3; b[4]=b4; b[5]=b5;
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t c ) const
    {
      const unsigned int n = m_particle_start[c+1] - m_particle_start[c];
      const NbhPackedPosition * __restrict__ pos = m_pos + m_particle_start[c];
      size_t sgstart = 0;
      unsigned int n_sub = 1;
      if( m_sg_start != nullptr ) { sgstart = m_sg_start[c]; n_sub = m_sg_start[c+1] - sgstart + 1; }
      for( unsigned int s = ONIKA_CU_THREAD_IDX ; s < n_sub ; s += ONIKA_CU_BLOCK_SIZE )
      {
        const unsigned int ps = ( s > 0 ) ? m_sg_cells[ sgstart + s - 1 ] : 0;
        const unsigned int pe = ( s + 1 < n_sub ) ? m_sg_cells[ sgstart + s ] : n;
        range_bbox( pos, ps, pe, m_sub_bbox + ( sgstart + c + s ) * 6 );
      }
      if( ONIKA_CU_THREAD_IDX == 0 ) range_bbox( pos, 0, n, m_cell_bbox + c * 6 );
    }
  };

  // lower bound of the smallest eigenvalue of M^T.M (squared smallest singular value of the xform)
  static inline double xform_min_sigma2( const Mat3d& m )
  {
    if( is_identity(m) ) return 1.0;
    // A = M^T.M , symmetric positive : eigenvalues by the trigonometric method
    const double a11 = m.m11*m.m11 + m.m21*m.m21 + m.m31*m.m31;
    const double a22 = m.m12*m.m12 + m.m22*m.m22 + m.m32*m.m32;
    const double a33 = m.m13*m.m13 + m.m23*m.m23 + m.m33*m.m33;
    const double a12 = m.m11*m.m12 + m.m21*m.m22 + m.m31*m.m32;
    const double a13 = m.m11*m.m13 + m.m21*m.m23 + m.m31*m.m33;
    const double a23 = m.m12*m.m13 + m.m22*m.m23 + m.m32*m.m33;
    const double p1 = a12*a12 + a13*a13 + a23*a23;
    const double q = ( a11 + a22 + a33 ) / 3.0;
    double lmin = 0.0;
    if( p1 == 0.0 ) { lmin = std::min( a11 , std::min( a22 , a33 ) ); }
    else
    {
      const double p2 = (a11-q)*(a11-q) + (a22-q)*(a22-q) + (a33-q)*(a33-q) + 2.0*p1;
      const double p = std::sqrt( p2 / 6.0 );
      const double b11=(a11-q)/p, b22=(a22-q)/p, b33=(a33-q)/p, b12=a12/p, b13=a13/p, b23=a23/p;
      const double detb = b11*(b22*b33-b23*b23) - b12*(b12*b33-b23*b13) + b13*(b12*b23-b22*b13);
      const double r = std::max( -1.0 , std::min( 1.0 , detb / 2.0 ) );
      const double phi = std::acos( r ) / 3.0;
      lmin = q + 2.0 * p * std::cos( phi + 2.0 * M_PI / 3.0 );
    }
    // safety margin : the box test must never reject a pair the exact test accepts
    return std::max( 0.0 , lmin * ( 1.0 - 1.0e-9 ) - 1.0e-12 * ( a11 + a22 + a33 ) );
  }

}

namespace onika
{
  namespace parallel
  {
    template<bool Fill, bool Ell>
    struct BlockParallelForFunctorTraits< exaStamp::ChunkNeighborsGpuFunctor<Fill,Ell> >
    {
      static inline constexpr bool CudaCompatible = true;
    };
    template<class CellT>
    struct BlockParallelForFunctorTraits< exaStamp::NbhPackFunctor<CellT> >
    {
      static inline constexpr bool CudaCompatible = true;
    };
    template<>
    struct BlockParallelForFunctorTraits< exaStamp::SubCellBBoxFunctor >
    {
      static inline constexpr bool CudaCompatible = true;
    };
  }
}

namespace exaStamp
{
  using namespace exanb;

  // what the kernels read for each pair or box test, in device memory on GPU
  struct NbhKernelInputs
  {
    EllBuffer<NbhPackedPosition> m_pos;
    EllBuffer<uint64_t> m_start;
    EllBuffer<size_t> m_sg_start;
    EllBuffer<uint32_t> m_sg_cells;
    EllBuffer<double> m_cell_bbox;
    EllBuffer<double> m_sub_bbox;

    // fills the inputs of func. particle_start: n_cells+1 values. make_pec(name): execution context of a kernel
    template<class CellT, class FuncT, class MakePecT>
    inline void prepare( FuncT& func, const CellT * cells, size_t n_cells, const uint64_t * particle_start, size_t n_particles,
                         const AmrGrid& amr, bool prune, bool on_gpu, MakePecT && make_pec )
    {
      func.m_particle_start = ell_copy( m_start, particle_start, n_cells+1, on_gpu, make_pec("chunk_nbh_copy") );
      m_pos.reserve( n_particles , on_gpu );
      onika::parallel::block_parallel_for( n_cells , NbhPackFunctor<CellT>{ cells , func.m_particle_start , m_pos.data() } , make_pec("chunk_nbh_pack") );
      func.m_pos = m_pos.data();
      // sub-cell pruning setup : AMR sub-cells if available, otherwise one sub-cell per cell
      const bool amr_ok = amr.sub_grid_start().size() == n_cells + 1 && ! amr.sub_grid_cells().empty();
      size_t n_sub_total = n_cells;
      if( amr_ok )
      {
        n_sub_total += amr.sub_grid_start()[n_cells];
        func.m_sg_start = ell_copy( m_sg_start, amr.sub_grid_start().data(), n_cells+1, on_gpu, make_pec("chunk_nbh_copy") );
        func.m_sg_cells = ell_copy( m_sg_cells, amr.sub_grid_cells().data(), amr.sub_grid_cells().size(), on_gpu, make_pec("chunk_nbh_copy") );
      }
      if( prune )
      {
        m_cell_bbox.reserve( n_cells * 6 , on_gpu );
        m_sub_bbox.reserve( n_sub_total * 6 , on_gpu );
        onika::parallel::block_parallel_for( n_cells , SubCellBBoxFunctor{ func.m_particle_start, func.m_pos, func.m_sg_start, func.m_sg_cells, m_cell_bbox.data(), m_sub_bbox.data() } , make_pec("chunk_nbh_bbox") );
      }
      func.m_cell_bbox = m_cell_bbox.data();
      func.m_sub_bbox = m_sub_bbox.data();
      func.m_prune = prune;
    }
  };

  template<typename GridT>
  struct ChunkNeighborsGpu : public OperatorNode
  {
    using CellT = typename GridT::CellParticles;

    ADD_SLOT( GridT               , grid            , INPUT );
    ADD_SLOT( AmrGrid             , amr             , INPUT );
    ADD_SLOT( AmrSubCellPairCache , amr_grid_pairs  , INPUT );
    ADD_SLOT( Domain              , domain          , INPUT );
    ADD_SLOT( double              , nbh_dist_lab    , INPUT );
    ADD_SLOT( GridChunkNeighbors  , chunk_neighbors , INPUT_OUTPUT );
    ADD_SLOT( ChunkNeighborsConfig, config          , INPUT_OUTPUT, ChunkNeighborsConfig{} );
    ADD_SLOT( bool                , verify          , INPUT , false , DocString{"also build the list with the CPU builder and compare streams word for word (slow, for validation)"} );
    ADD_SLOT( bool                , subcell_pruning , INPUT , true  , DocString{"skip AMR sub-cells whose particle bounding box is out of range (same lists, fewer distance tests)"} );
    ADD_SLOT( bool                , statistics      , INPUT , false , DocString{"print the mean number of distance and box tests per particle (debug output)"} );
    ADD_SLOT( bool                , chunk_neighbors_on_gpu , INPUT_OUTPUT , false , DocString{"true if the streams were written by the GPU: ELL kernels then decode them in place (include/exaStamp/ell_neighbors.h)"} );
    ADD_SLOT( bool                , prefetch_cells  , INPUT , false , DocString{"managed memory only (not with unified memory): prefetch the particle cells and the AMR sub-grid arrays to the GPU before the first kernel, in bulk (hipMemPrefetchAsync), instead of migrating them page by page on GPU faults after the CPU passes of the rebuild"} );
    ADD_SLOT( ChunkNeighborsScratchStorage, chunk_neighbors_scratch, PRIVATE );

    onika::memory::CudaMMVector<uint64_t> m_particle_start;
    onika::memory::CudaMMVector<uint32_t> m_stream_words;
    onika::memory::CudaMMVector<uint32_t> m_nbh_count;
    onika::memory::CudaMMVector<uint32_t> m_sym_count;
    onika::memory::CudaMMVector<uint32_t> m_stream_pos;
    onika::memory::CudaMMVector<uint32_t> m_pair_tests;
    onika::memory::CudaMMVector<uint32_t> m_box_tests;
    onika::memory::CudaMMVector<uint32_t> m_warp_tests;
    NbhKernelInputs m_inputs;
    size_t m_pool_reused = 0;        // builds that kept the stream pool
    size_t m_pool_reallocated = 0;   // builds that reallocated it

    inline std::string documentation() const override final
    {
      return R"EOF(
Builds the chunk neighbor lists on the GPU. Produces the same lists as chunk_neighbors
(chunk size 1, non random-access mode) and falls back to OpenMP when no GPU is available.
Select it with 'chunk_neighbors_impl: chunk_neighbors_gpu'; its config block is read from
'chunk_neighbors_gpu', not from 'chunk_neighbors'.
)EOF";
    }

    inline void execute () override final
    {
      using clk = std::chrono::high_resolution_clock;
      const auto t0 = clk::now();

      config->chunk_size = 1;
      if( config->random_access )
      {
        fatal_error() << "chunk_neighbors_gpu: random_access mode is not supported" << std::endl;
      }

      const bool gpu_enabled = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      *chunk_neighbors_on_gpu = gpu_enabled;
      const IJK dims = grid->dimension();
      const size_t n_cells = grid->number_of_cells();
      const auto * cells = grid->cells();
      const unsigned int num_offset_tables = config->build_particle_offset ? ( config->dual_particle_offset ? 2 : 1 ) : 0;

      // optional bulk prefetch of what the CPU passes of the rebuild (move_particles, rebuild_amr) wrote in managed memory
      GpuPrefetchStats prefetch;
      if( *prefetch_cells && gpu_enabled && ! onika::memory::GenericHostAllocator::unified_memory() )
      {
        GpuPrefetchList list;
        list.add_cells( cells , n_cells );
        list.add( amr->sub_grid_start().data() , amr->sub_grid_start().size() * sizeof( amr->sub_grid_start()[0] ) );
        list.add( amr->sub_grid_cells().data() , amr->sub_grid_cells().size() * sizeof( amr->sub_grid_cells()[0] ) );
        prefetch = list.prefetch();
      }

      // flat particle indexing
      m_particle_start.resize( n_cells + 1 );
      uint64_t n_particles = 0;
      for(size_t c=0;c<n_cells;c++) { m_particle_start[c] = n_particles; n_particles += cells[c].size(); }
      m_particle_start[n_cells] = n_particles;
      m_stream_words.resize( n_particles );
      m_nbh_count.resize( n_particles );
      m_sym_count.resize( n_particles );
      m_stream_pos.resize( n_particles );

      ChunkNeighborsGpuFunctor<false> count_func = {};
      count_func.m_dims = dims;
      count_func.m_ghost_layers = grid->ghost_layers();
      count_func.m_max_gap = amr_grid_pairs->cell_layers();
      count_func.m_rcut2 = (*nbh_dist_lab) * (*nbh_dist_lab);
      count_func.m_xform = domain->xform();
      count_func.m_xform_identity = is_identity( domain->xform() ); // exact test on the matrix used, not the cached domain flag
      count_func.m_half_symmetric = config->half_symmetric;
      count_func.m_skip_ghosts = config->skip_ghosts;
      count_func.m_dual_offset = config->dual_particle_offset;
      count_func.m_num_offset_tables = num_offset_tables;
      count_func.m_stream_words = m_stream_words.data();
      count_func.m_nbh_count = m_nbh_count.data();
      count_func.m_sym_count = m_sym_count.data();

      count_func.m_sigma2 = xform_min_sigma2( domain->xform() );
      count_func.m_prune_rcut2 = count_func.m_rcut2 * ( 1.0 + 1.0e-9 );
      m_inputs.prepare( count_func, cells, n_cells, m_particle_start.data(), n_particles, *amr, *subcell_pruning, gpu_enabled, [this](const char* name){ return parallel_execution_context(name); } );
      const bool stats = *statistics;
      if( stats )
      {
        m_pair_tests.resize( n_particles ); m_box_tests.resize( n_particles ); m_warp_tests.resize( n_particles );
        count_func.m_pair_tests = m_pair_tests.data(); count_func.m_box_tests = m_box_tests.data(); count_func.m_warp_tests = m_warp_tests.data();
      }
      const auto tb = clk::now();

      // pass 1 : count (wrapper destructor waits for completion)
      onika::parallel::block_parallel_for( n_cells , count_func , parallel_execution_context("chunk_nbh_count") );
      const auto t1 = clk::now();

      // host : per cell sizes, per particle positions, max neighbors, allocation
      chunk_neighbors->clear();
      chunk_neighbors->m_max_neighbors = 0;
      chunk_neighbors->m_alloc.set_gpu_addressable_allocation( gpu_enabled );
      chunk_neighbors->set_number_of_cells( n_cells );
      chunk_neighbors->set_chunk_size( 1 );

      static constexpr size_t align = onika::memory::MINIMUM_CUDA_ALIGNMENT;
      std::vector<size_t> cell_words( n_cells , 0 );
      size_t pool_bytes = 0;
      unsigned int max_nbh = 0;
      for(size_t c=0;c<n_cells;c++)
      {
        const size_t n = cells[c].size();
        if( n == 0 ) continue;
        size_t words = ( num_offset_tables >= 1 ) ? ( ( n + 1 ) * 2 + ( config->dual_particle_offset ? n * 2 : 0 ) ) : 0 ;
        uint32_t pos = 0;
        for(size_t p=0;p<n;p++)
        {
          const uint64_t gp = m_particle_start[c] + p;
          m_stream_pos[gp] = pos;
          pos += m_stream_words[gp];
          max_nbh = std::max( max_nbh , m_nbh_count[gp] );
        }
        words += pos;
        cell_words[c] = words;
        // what MemoryPartionnerMT::alloc reserves : n + align - 1 bytes, rounded up to its granularity
        static constexpr size_t gran = onika::memory::MemoryPartionnerMT::AllocGranularity;
        pool_bytes += ( ( words * sizeof(uint16_t) + align - 1 + gran - 1 ) / gran ) * gran;
      }
      chunk_neighbors->m_max_neighbors = max_nbh;
      // keep the stream pool when it is large enough and not oversized: on GPU runs a new pool is a managed allocation of
      // ~100s of MB whose pages fault one by one in the fill kernel, and the old one a free after GPU use (MI250X: ~60 ms
      // per rebuild at 1M atoms, Benchmarking/alloc_bench). The streams are the same, wherever the pool is.
      auto & pool = chunk_neighbors->m_fixed_stream_pool;
      const size_t pool_need = pool.adjust_allocation_size( pool_bytes );
      if( pool.capacity() > 0 && pool.memory_bytes() >= pool_need && pool.memory_bytes() <= pool_need + pool_need / 2 )
      {
        pool.set_allocated_memory( pool.base_ptr() , pool.memory_bytes() );   // empty again (fill level and overflow flag), same memory
        ++ m_pool_reused;
      }
      else
      {
        chunk_neighbors->m_stream_pool_hint = pool_bytes;
        chunk_neighbors->realloc_stream_pool( 1.1 );   // 10% headroom: not reallocated again at the next rebuilds
        ++ m_pool_reallocated;
      }
      {
        GridChunkNeighborsHostWriteAccessor chunk_nbh( *chunk_neighbors );
        for(size_t c=0;c<n_cells;c++) chunk_nbh.allocate( c , cell_words[c] );
      }
      const auto t2 = clk::now();

      // pass 2 : fill
      ChunkNeighborsGpuFunctor<true> fill_func = {};
      fill_func.m_pos = count_func.m_pos;
      fill_func.m_dims = count_func.m_dims;
      fill_func.m_ghost_layers = count_func.m_ghost_layers;
      fill_func.m_max_gap = count_func.m_max_gap;
      fill_func.m_rcut2 = count_func.m_rcut2;
      fill_func.m_xform = count_func.m_xform;
      fill_func.m_xform_identity = count_func.m_xform_identity;
      fill_func.m_half_symmetric = count_func.m_half_symmetric;
      fill_func.m_skip_ghosts = count_func.m_skip_ghosts;
      fill_func.m_dual_offset = count_func.m_dual_offset;
      fill_func.m_num_offset_tables = num_offset_tables;
      fill_func.m_particle_start = count_func.m_particle_start;
      fill_func.m_stream_pos = m_stream_pos.data();
      fill_func.m_cell_streams = chunk_neighbors->m_cell_stream.data();
      fill_func.m_sg_start = count_func.m_sg_start;
      fill_func.m_sg_cells = count_func.m_sg_cells;
      fill_func.m_cell_bbox = count_func.m_cell_bbox;
      fill_func.m_sub_bbox = count_func.m_sub_bbox;
      fill_func.m_sigma2 = count_func.m_sigma2;
      fill_func.m_prune_rcut2 = count_func.m_prune_rcut2;
      fill_func.m_prune = count_func.m_prune;
      onika::parallel::block_parallel_for( n_cells , fill_func , parallel_execution_context("chunk_nbh_fill") );
      const auto t3 = clk::now();

      chunk_neighbors->update_stream_pool_hint();
      ++ chunk_neighbors->m_build_id;   // the GPU copy of the streams (GridChunkNeighbors::device_data) is renewed when this changes

      if( stats )
      {
        uint64_t pt = 0, bt = 0, nb = 0, wt = 0;
        for(uint64_t i=0;i<n_particles;i++) { pt += m_pair_tests[i]; bt += m_box_tests[i]; nb += m_nbh_count[i]; wt += m_warp_tests[i]; }
        lout << "chunk_neighbors_gpu: per particle : pair tests="<< double(pt)/n_particles <<" box tests="<<double(bt)/n_particles
             <<" neighbors="<<double(nb)/n_particles<<" (hit rate "<< ( pt>0 ? 100.0*nb/pt : 0.0 ) <<"%), executed by warp="<<double(wt)/n_particles<<std::endl;
      }

      ldbg << "chunk_neighbors_gpu: particles="<<n_particles<<" pool="<<pool_bytes<<" bytes (pool kept "<<m_pool_reused<<", reallocated "<<m_pool_reallocated<<"), dyn_alloc="<<chunk_neighbors->m_nb_dyn_alloc
           <<", max_nbh="<<max_nbh<<", prune="<<count_func.m_prune<<" sigma2="<<count_func.m_sigma2
           <<", prefetch="<<prefetch.ms<<" ms ("<<prefetch.calls<<" calls, "<<prefetch.bytes/1048576<<" MiB, "<<prefetch.skipped<<" allocations skipped)"
           <<", bbox="<<std::chrono::duration<double,std::milli>(tb-t0).count() - prefetch.ms
           <<" ms, count="<<std::chrono::duration<double,std::milli>(t1-tb).count()
           <<" ms, host="<<std::chrono::duration<double,std::milli>(t2-t1).count()
           <<" ms, fill="<<std::chrono::duration<double,std::milli>(t3-t2).count()<<" ms"<<std::endl;

      if( *verify ) verify_against_cpu( std::chrono::duration<double,std::milli>(t3-t0).count() );
    }

    inline void verify_against_cpu( double gpu_ms )
    {
      using clk = std::chrono::high_resolution_clock;
      const bool gpu_enabled = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      GridChunkNeighbors ref;
      const auto t0 = clk::now();
      LinearXForm xform = { domain->xform() };
      NeighborFilterHalfSymGhost<GridT> nbh_filter = { *grid , config->half_symmetric , config->skip_ghosts };
      chunk_neighbors_execute( ldbg, ref, *grid, *amr, *amr_grid_pairs, *config, *chunk_neighbors_scratch, *nbh_dist_lab, xform, gpu_enabled, std::false_type{}, nbh_filter );
      const double cpu_ms = std::chrono::duration<double,std::milli>(clk::now()-t0).count();

      const size_t n_cells = grid->number_of_cells();
      size_t bad_cells = 0;
      size_t total_words = 0;
      ssize_t first_bad = -1;
      size_t first_word = 0;
      for(size_t c=0;c<n_cells;c++)
      {
        const size_t a = chunk_neighbors->m_cell_stream_size[c];
        const size_t b = ref.m_cell_stream_size[c];
        total_words += b / sizeof(uint16_t);
        bool same = ( a == b );
        size_t w = 0;
        if( same && a > 0 )
        {
          const uint16_t * sa = chunk_neighbors->m_cell_stream[c];
          const uint16_t * sb = ref.m_cell_stream[c];
          for( ; w < a/sizeof(uint16_t) ; w++ ) if( sa[w] != sb[w] ) { same = false; break; }
        }
        if( ! same )
        {
          if( first_bad < 0 ) { first_bad = c; first_word = w; }
          ++ bad_cells;
        }
      }
      lout << "chunk_neighbors_gpu verify: "<< ( bad_cells==0 ? "IDENTICAL" : "MISMATCH" )
           << " cells="<<n_cells<<" differing="<<bad_cells<<" words="<<total_words
           << " max_nbh gpu/cpu="<<chunk_neighbors->m_max_neighbors<<"/"<<ref.m_max_neighbors
           << " time gpu/cpu="<<gpu_ms<<"/"<<cpu_ms<<" ms" << std::endl;
      if( first_bad >= 0 )
      {
        lout << "  first differing cell "<<first_bad<<" ("<<grid->cells()[first_bad].size()<<" particles) size gpu/cpu="
             << chunk_neighbors->m_cell_stream_size[first_bad]<<"/"<<ref.m_cell_stream_size[first_bad]<<" bytes, first word "<<first_word<<std::endl;
      }
    }
  };

  // chunk_neighbors_ell : the neighbor lists of chunk_neighbors_gpu (same pairs, same order: cells in k,j,i order,
  // particles in index order, sub-cell pruning), written directly into the shared ELL list of the ELL kernels
  // (include/exaStamp/ell_neighbors.h, slot ell_neighbors) by one kernel, instead of encoded streams that every ELL
  // kernel decodes after each rebuild. The chunk neighbor streams are left empty (no cell has a stream): only for
  // graphs whose neighbor consumers are all ELL kernels (LJ-family *_compute_force_ell, EAM, SW, mlips, reactive),
  // a consumer that would have to decode streams stops with an error. Chunk size 1, full lists, ghosts included.
  template<typename GridT>
  struct ChunkNeighborsEll : public OperatorNode
  {
    using CellT = typename GridT::CellParticles;

    ADD_SLOT( GridT               , grid            , INPUT_OUTPUT );
    ADD_SLOT( AmrGrid             , amr             , INPUT );
    ADD_SLOT( AmrSubCellPairCache , amr_grid_pairs  , INPUT );
    ADD_SLOT( Domain              , domain          , INPUT );
    ADD_SLOT( double              , nbh_dist_lab    , INPUT );
    ADD_SLOT( GridChunkNeighbors  , chunk_neighbors , INPUT_OUTPUT );
    ADD_SLOT( bool                , subcell_pruning , INPUT , true , DocString{"skip AMR sub-cells whose particle bounding box is out of range (same lists, fewer distance tests)"} );
    ADD_SLOT( double              , width_headroom  , INPUT , 0.15 , DocString{"ELL width = largest neighbor count of the previous build x (1 + headroom), a list that overflows is redone"} );
    ADD_SLOT( bool                , chunk_neighbors_on_gpu , INPUT_OUTPUT , false );
    ADD_SLOT( EllNeighborsCache   , ell_neighbors   , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );

    NbhKernelInputs m_inputs;
    EllBuffer<unsigned int> m_max_dev;   // largest neighbor count of a build, device memory
    unsigned int m_last_max = 0;
    size_t m_nb_redo = 0;

    inline std::string documentation() const override final
    {
      return R"EOF(
Neighbor lists written directly as the ELL list of the ELL kernels (same lists as chunk_neighbors_gpu, no
encoded streams, no decode). Select it with 'chunk_neighbors_impl: chunk_neighbors_ell'. All neighbor list
consumers of the graph must be ELL kernels: the chunk neighbor streams stay empty, and an operator that needs
them stops with an error.
)EOF";
    }

    inline void execute () override final
    {
      using clk = std::chrono::high_resolution_clock;
      const auto t0 = clk::now();
      const bool gpu_enabled = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      *chunk_neighbors_on_gpu = gpu_enabled;
      const IJK dims = grid->dimension();
      const size_t n_cells = grid->number_of_cells();
      const auto * cells = grid->cells();
      if( gpu_enabled ) grid->check_cells_are_gpu_addressable();

      // the ELL indices are grid particle offsets: refresh them (the particle layout changed with the rebuild)
      grid->rebuild_particle_offsets();
      const size_t nall = grid->number_of_particles();
      const size_t * offsets = grid->cell_particle_offset_data();
      static_assert( sizeof(size_t) == sizeof(uint64_t) );

      // empty chunk lists with the right number of cells: consumers check the cell count and chunk size.
      // Reading them is an error: an operator that is not an ELL kernel would see particles without neighbors.
      chunk_neighbors->clear();
      chunk_neighbors->set_number_of_cells( n_cells );
      chunk_neighbors->set_chunk_size( 1 );
      chunk_neighbors->set_streams_left_empty( "chunk_neighbors_ell" );

      ChunkNeighborsGpuFunctor<false,true> func = {};
      func.m_dims = dims;
      func.m_ghost_layers = grid->ghost_layers();
      func.m_max_gap = amr_grid_pairs->cell_layers();
      func.m_rcut2 = (*nbh_dist_lab) * (*nbh_dist_lab);
      func.m_xform = domain->xform();
      func.m_xform_identity = is_identity( domain->xform() );
      func.m_sigma2 = xform_min_sigma2( domain->xform() );
      func.m_prune_rcut2 = func.m_rcut2 * ( 1.0 + 1.0e-9 );
      m_inputs.prepare( func, cells, n_cells, reinterpret_cast<const uint64_t*>( offsets ), nall, *amr, *subcell_pruning, gpu_enabled, [this](const char* name){ return parallel_execution_context(name); } );

      EllNeighbors & ell = ell_neighbors->state();
      // Largest neighbor count of the build, updated by the kernel once per particle: a device memory word on GPU
      // (set and read back with one small copy each). The same update of a managed memory word costs about 20 ns
      // per particle on MI355X, several times the rest of the build.
      unsigned int * max_ptr = nullptr;
      bool max_dev = false;
      if( gpu_enabled ) { m_max_dev.reserve( 1 , true ); max_ptr = m_max_dev.data(); max_dev = m_max_dev.m_device; }
      else { ell.m_overflow.reserve( 1 , false ); max_ptr = ell.m_overflow.data(); }
      auto set_max = [max_ptr,max_dev]( unsigned int v )
      {
#       if defined(ONIKA_HIP_VERSION)
        if( max_dev ) { ONIKA_CU_CHECK_ERRORS( hipMemcpy( max_ptr , &v , sizeof(unsigned int) , hipMemcpyHostToDevice ) ); return; }
#       elif defined(ONIKA_CUDA_VERSION)
        if( max_dev ) { ONIKA_CU_CHECK_ERRORS( cudaMemcpy( max_ptr , &v , sizeof(unsigned int) , cudaMemcpyHostToDevice ) ); return; }
#       endif
        *max_ptr = v;
      };
      auto get_max = [max_ptr,max_dev]() -> unsigned int
      {
        unsigned int v = 0;
#       if defined(ONIKA_HIP_VERSION)
        if( max_dev ) { ONIKA_CU_CHECK_ERRORS( hipMemcpy( &v , max_ptr , sizeof(unsigned int) , hipMemcpyDeviceToHost ) ); return v; }
#       elif defined(ONIKA_CUDA_VERSION)
        if( max_dev ) { ONIKA_CU_CHECK_ERRORS( cudaMemcpy( &v , max_ptr , sizeof(unsigned int) , cudaMemcpyDeviceToHost ) ); return v; }
#       endif
        v = *max_ptr;
        return v;
      };
      unsigned int width = std::max( 8u , static_cast<unsigned int>( m_last_max * ( 1.0 + std::max( 0.0 , *width_headroom ) ) ) + 1 );
      const auto t1 = clk::now();
      for(int pass=0; pass<2; pass++)
      {
        ell.m_stride = nall;
        ell.m_width = width;
        ell.m_nbh.reserve( ell.m_stride * size_t(width) , gpu_enabled );
        ell.m_count.reserve( ell.m_stride , gpu_enabled );
        set_max( 0 );
        func.m_ell_nbh = ell.m_nbh.data();
        func.m_ell_count = ell.m_count.data();
        func.m_ell_stride = ell.m_stride;
        func.m_ell_width = width;
        func.m_ell_max = max_ptr;
        onika::parallel::block_parallel_for( n_cells , func , parallel_execution_context("chunk_nbh_ell") );
        const unsigned int max_nbh = get_max();
        m_last_max = max_nbh;
        if( max_nbh <= width ) break;
        width = max_nbh;   // second pass with the exact width
        ++ m_nb_redo;
      }
      chunk_neighbors->m_max_neighbors = ell.m_width;
      ++ chunk_neighbors->m_build_id;   // for the consumers that cache data derived from the lists
      ell.m_ncells = n_cells;
      ell.m_gl = 0;
      ell.m_chunk_neighbors = static_cast<const void*>( chunk_neighbors.get_pointer() );
      ell.m_direct = true;
      ell.m_direct_pending = true;
      ++ ell.m_nb_builds;
      const auto t2 = clk::now();
      using ms_t = std::chrono::duration<double,std::milli>;
      ldbg << "chunk_neighbors_ell: particles="<<nall<<" max_nbh="<<m_last_max<<" width="<<ell.m_width<<" (redone "<<m_nb_redo<<" times so far), bbox="
           << ms_t(t1-t0).count()<<" ms, build="<<ms_t(t2-t1).count()<<" ms, "<<(ell.m_stride*size_t(ell.m_width)*sizeof(uint32_t))/1048576<<" MiB"<<std::endl;
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(chunk_neighbors_gpu)
  {
    OperatorNodeFactory::instance()->register_factory( "chunk_neighbors_gpu", make_grid_variant_operator< ChunkNeighborsGpu > );
    OperatorNodeFactory::instance()->register_factory( "chunk_neighbors_ell", make_grid_variant_operator< ChunkNeighborsEll > );
  }

}

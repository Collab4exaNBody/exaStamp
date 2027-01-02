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

/*
 * move_particles_opt : drop-in replacement of exaNBody's move_particles (same slots, same decisions), after
 * exaDEM's move_particles_interaction_opt (exaDEM 244e1fb, particle_motion/move_particles_es_opt.hpp), without
 * the per-particle extra storage.
 *
 * exaNBody's version appends every particle that changes cell to its destination under ONE global omp critical
 * section, then push_back()s incoming particles one by one (several reallocations per cell): with 24 threads
 * and rebuilds every 20 steps it costs 386 ms per rebuild for 16M LJ atoms on MI300A.
 * Here, all on the host (OpenMP), no lock, at most one reallocation per cell, result independent of the
 * thread count:
 *   1. classify (per inner cell)   : move code of each particle (stays / destination cell / leaves the grid)
 *   2. gather   (per source cell)  : moving particles, in increasing index order, periodic correction applied
 *   3. plan     (host, sequential) : destination slots (kept particles first, then incoming in move order),
 *                                    hole <- tail compaction pairs, new cell sizes
 *   4. compact  (per source cell)  : holes below the new size are filled with surviving tail particles
 *   5. resize   (per touched cell) : one reallocation at most, preserving the kept prefix
 *   6. scatter  (per incoming)     : incoming particles written to their slots
 * Particles leaving the local grid, or entering a ghost cell, go to otb_particles (in move order).
 *
 * gpu_kernels (default false): steps 1, 2, 4 and 6 run as GPU kernels, with the same slots for the same particles. The host
 * only handles per cell counts (step 3) and cell storage (step 5). On a discrete GPU with managed memory, the host version
 * brings all the cells back to the host page by page at each rebuild (A100, 4M atoms: 145 ms of the 178 ms of a call), and
 * the next kernels send them again. Use it with rebuild_amr_gpu, otherwise rebuild_amr reads all the cells on the host
 * just after. What the kernels do not handle (a crossed mirror, very large incoming counts, cells that are not in memory
 * readable by the GPU) is found before any cell is modified, and goes to the host version.
 */

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <onika/memory/alloc_strategy.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/geometry.h>
#include <exanb/core/grid_algorithm.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_context.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/block_parallel_for.h>
#include <exaStamp/ell_neighbors.h>
#include <exaStamp/gpu_cells_check.h>

#include <vector>
#include <algorithm>
#include <cstring>
#include <iostream>
#include <cmath>
#include <limits>
#include <cassert>
#include <chrono>
#include <sstream>

namespace exaStamp
{
  using namespace exanb;

  namespace move_opt_details
  {
    static inline constexpr uint32_t PARTICLE_STAYS = std::numeric_limits<uint32_t>::max();

    // copy of the domain/grid geometry needed to locate particles (as exaDEM particle_motion::LocateParams)
    struct LocateParams
    {
      Vec3d dom_origin = {0.,0.,0.};
      Vec3d dom_extent = {0.,0.,0.};
      double dom_cell_size = 1.0;
      IJK dom_dims = {0,0,0};
      bool periodic[3] = {false,false,false};
      bool mirror_lo[3] = {false,false,false};
      bool mirror_hi[3] = {false,false,false};
      Vec3d grid_origin = {0.,0.,0.};
      double grid_cell_size = 1.0;
      IJK grid_offset = {0,0,0};
      IJK grid_dims = {0,0,0};
      ssize_t ghost_layers = 0;
      double eps2 = 0.0;
    };

    template<class GridT>
    inline LocateParams make_locate_params( const Domain& domain, const GridT& grid )
    {
      LocateParams p;
      p.dom_origin = domain.origin();
      p.dom_extent = domain.extent();
      p.dom_cell_size = domain.cell_size();
      p.dom_dims = domain.grid_dimension();
      p.periodic[0] = domain.periodic_boundary_x(); p.periodic[1] = domain.periodic_boundary_y(); p.periodic[2] = domain.periodic_boundary_z();
      p.mirror_lo[0] = domain.mirror_x_min(); p.mirror_lo[1] = domain.mirror_y_min(); p.mirror_lo[2] = domain.mirror_z_min();
      p.mirror_hi[0] = domain.mirror_x_max(); p.mirror_hi[1] = domain.mirror_y_max(); p.mirror_hi[2] = domain.mirror_z_max();
      p.grid_origin = grid.origin();
      p.grid_cell_size = grid.cell_size();
      p.grid_offset = grid.offset();
      p.grid_dims = grid.dimension();
      p.ghost_layers = grid.ghost_layers();
      p.eps2 = grid.epsilon_cell_size2();
      return p;
    }

    ONIKA_HOST_DEVICE_FUNC inline ssize_t positive_mod( ssize_t i, ssize_t n ) { return ( (i % n) + n ) % n; }
    ONIKA_HOST_DEVICE_FUNC inline ssize_t floor_to_index( double x ) { return static_cast<ssize_t>( std::floor(x) ); }

    // same as exanb::domain_periodic_location : absolute (domain) cell of r, with the periodic wrapping applied to r
    ONIKA_HOST_DEVICE_FUNC inline IJK periodic_location( const LocateParams& p, Vec3d& r )
    {
      IJK loc = { floor_to_index( (r.x - p.dom_origin.x) / p.dom_cell_size ),
                  floor_to_index( (r.y - p.dom_origin.y) / p.dom_cell_size ),
                  floor_to_index( (r.z - p.dom_origin.z) / p.dom_cell_size ) };
      if( (loc.i < 0 || loc.i >= p.dom_dims.i) && p.periodic[0] ) { const ssize_t o = loc.i; loc.i = positive_mod(loc.i, p.dom_dims.i); r.x += (loc.i - o) * p.dom_cell_size; }
      if( (loc.j < 0 || loc.j >= p.dom_dims.j) && p.periodic[1] ) { const ssize_t o = loc.j; loc.j = positive_mod(loc.j, p.dom_dims.j); r.y += (loc.j - o) * p.dom_cell_size; }
      if( (loc.k < 0 || loc.k >= p.dom_dims.k) && p.periodic[2] ) { const ssize_t o = loc.k; loc.k = positive_mod(loc.k, p.dom_dims.k); r.z += (loc.k - o) * p.dom_cell_size; }
      return loc;
    }

    ONIKA_HOST_DEVICE_FUNC inline bool grid_has_cell( const IJK& dims, const IJK& loc )
    {
      return loc.i >= 0 && loc.i < dims.i && loc.j >= 0 && loc.j < dims.j && loc.k >= 0 && loc.k < dims.k;
    }

    // mirror boundaries cannot be crossed: 0 if ok, else (axis+1) for the low side, -(axis+1) for the high side
    ONIKA_HOST_DEVICE_FUNC inline int check_mirror_crossing( const LocateParams& p, const Vec3d& r )
    {
      const double rc[3] = { r.x, r.y, r.z };
      const double lo[3] = { p.dom_origin.x, p.dom_origin.y, p.dom_origin.z };
      const double hi[3] = { p.dom_extent.x, p.dom_extent.y, p.dom_extent.z };
      for(int a=0;a<3;a++)
      {
        if( p.mirror_lo[a] && rc[a] < lo[a] ) return a+1;
        if( p.mirror_hi[a] && rc[a] > hi[a] ) return -(a+1);
      }
      return 0;
    }

    // same decision as exanb::move_particles_across_cells: PARTICLE_STAYS, the destination cell index, or n_cells
    // for a particle leaving the local grid (or entering a ghost cell)
    ONIKA_HOST_DEVICE_FUNC inline uint32_t classify_particle( const LocateParams& p, const IJK& src_loc, Vec3d r, uint32_t n_cells )
    {
      const Vec3d ro = r;
      const IJK abs_loc = periodic_location( p, r );
      const IJK dst = { abs_loc.i - p.grid_offset.i, abs_loc.j - p.grid_offset.j, abs_loc.k - p.grid_offset.k };
      bool moves = ( dst.i != src_loc.i ) || ( dst.j != src_loc.j ) || ( dst.k != src_loc.k );
      if( ! moves )
      {
        const double cs = p.grid_cell_size;
        const AABB bounds = { Vec3d{ p.grid_origin.x + (p.grid_offset.i + dst.i) * cs, p.grid_origin.y + (p.grid_offset.j + dst.j) * cs, p.grid_origin.z + (p.grid_offset.k + dst.k) * cs },
                              Vec3d{ p.grid_origin.x + (p.grid_offset.i + dst.i + 1) * cs, p.grid_origin.y + (p.grid_offset.j + dst.j + 1) * cs, p.grid_origin.z + (p.grid_offset.k + dst.k + 1) * cs } };
        moves = min_distance2_between( ro, bounds ) >= p.eps2;
      }
      if( ! moves ) return PARTICLE_STAYS;
      if( grid_has_cell(p.grid_dims, dst) && ! inside_grid_shell(p.grid_dims, 0, p.ghost_layers, dst) )
      {
        return static_cast<uint32_t>( grid_ijk_to_index(p.grid_dims, dst) );
      }
      return n_cells;
    }

    struct CellResizeRequest
    {
      uint32_t cell = 0;      // cell index
      uint32_t keep = 0;      // number of leading particles whose content must be preserved
      uint32_t new_size = 0;  // final number of particles in the cell
    };

    // ---------------- GPU kernels (gpu_kernels: true), one block per cell ----------------

    // step 1: move code of each particle of an inner cell, particles leaving and entering each cell
    template<class CellT>
    struct ClassifyFunctor
    {
      const CellT * m_cells = nullptr;
      LocateParams m_lp = {};
      IJK m_inner_dims = {0,0,0};
      bool m_fast_inside = false;
      uint32_t m_n_cells = 0;
      const uint64_t * m_offset = nullptr;
      uint32_t * m_codes = nullptr;
      uint32_t * m_n_out = nullptr;
      uint32_t * m_n_in = nullptr;        // n_cells+1 values, the last one for the particles leaving the grid
      uint32_t * m_n_mirror = nullptr;    // particles that crossed a mirror boundary

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t b ) const
      {
        const IJK inner = grid_index_to_ijk( m_inner_dims, b );
        const IJK src_loc = { inner.i + m_lp.ghost_layers, inner.j + m_lp.ghost_layers, inner.k + m_lp.ghost_layers };
        const size_t c = grid_ijk_to_index( m_lp.grid_dims, src_loc );
        const double * __restrict__ rx = m_cells[c][field::rx];
        const double * __restrict__ ry = m_cells[c][field::ry];
        const double * __restrict__ rz = m_cells[c][field::rz];
        const uint32_t n = m_offset[c+1] - m_offset[c];
        uint32_t * __restrict__ codes = m_codes + m_offset[c];
        // same fast path as the host version
        const double cs = m_lp.dom_cell_size, margin = cs * 1.0e-9;
        const IJK dl = { src_loc.i + m_lp.grid_offset.i, src_loc.j + m_lp.grid_offset.j, src_loc.k + m_lp.grid_offset.k };
        const double lo_x = m_lp.dom_origin.x + dl.i * cs + margin, hi_x = lo_x + cs - 2.0 * margin;
        const double lo_y = m_lp.dom_origin.y + dl.j * cs + margin, hi_y = lo_y + cs - 2.0 * margin;
        const double lo_z = m_lp.dom_origin.z + dl.k * cs + margin, hi_z = lo_z + cs - 2.0 * margin;
        const bool fast_path = m_fast_inside && grid_has_cell( m_lp.dom_dims, dl );
        for(uint32_t j=ONIKA_CU_THREAD_IDX;j<n;j+=ONIKA_CU_BLOCK_SIZE)
        {
          const Vec3d r = { rx[j], ry[j], rz[j] };
          if( fast_path && r.x > lo_x && r.x < hi_x && r.y > lo_y && r.y < hi_y && r.z > lo_z && r.z < hi_z ) { codes[j] = PARTICLE_STAYS; continue; }
          if( check_mirror_crossing( m_lp, r ) != 0 ) { ONIKA_CU_ATOMIC_ADD( *m_n_mirror , 1u ); }
          const uint32_t code = classify_particle( m_lp, src_loc, r, m_n_cells );
          codes[j] = code;
          if( code != PARTICLE_STAYS )
          {
            ONIKA_CU_ATOMIC_ADD( m_n_out[c] , 1u );
            ONIKA_CU_ATOMIC_ADD( m_n_in[code] , 1u );
          }
        }
      }
    };

    // step 2: moving particles of a source cell to their place in move order (cell, then index), and registration in the
    // list of their destination cell. That list is filled in any order: ScatterFunctor ranks its entries.
    template<class CellT, class TupleT>
    struct GatherFunctor
    {
      const CellT * m_cells = nullptr;
      LocateParams m_lp = {};
      const uint64_t * m_offset = nullptr;
      const uint64_t * m_move_base = nullptr;
      const uint64_t * m_in_begin = nullptr;
      const uint32_t * m_codes = nullptr;
      uint32_t * m_cursor = nullptr;
      TupleT * m_gather = nullptr;
      uint32_t * m_move_src_idx = nullptr;
      uint32_t * m_in_moves = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t c ) const
      {
        const uint64_t mb = m_move_base[c];
        if( m_move_base[c+1] == mb ) return;
        const uint32_t n = m_offset[c+1] - m_offset[c];
        const uint32_t * __restrict__ codes = m_codes + m_offset[c];
        uint32_t rank = 0, counted = 0;   // moving particles in [0,counted)
        for(uint32_t j=ONIKA_CU_THREAD_IDX;j<n;j+=ONIKA_CU_BLOCK_SIZE)
        {
          const uint32_t code = codes[j];
          if( code == PARTICLE_STAYS ) continue;
          for(;counted<j;counted++) { if( codes[counted] != PARTICLE_STAYS ) ++ rank; }
          const uint64_t k = mb + rank;
          TupleT t = m_cells[c][j];
          Vec3d r = { t[field::rx], t[field::ry], t[field::rz] };
          periodic_location( m_lp, r );
          t[field::rx] = r.x; t[field::ry] = r.y; t[field::rz] = r.z;
          m_gather[k] = t;
          m_move_src_idx[k] = j;
          const uint32_t slot = ONIKA_CU_ATOMIC_ADD( m_cursor[code] , 1u );
          m_in_moves[ m_in_begin[code] + slot ] = k;
        }
      }
    };

    // step 4: the i-th hole below the number of kept particles gets the i-th kept particle at or beyond it
    template<class CellT>
    struct CompactFunctor
    {
      CellT * m_cells = nullptr;
      const uint64_t * m_offset = nullptr;
      const uint64_t * m_move_base = nullptr;
      const uint32_t * m_codes = nullptr;
      const uint32_t * m_move_src_idx = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t c ) const
      {
        const uint64_t mb = m_move_base[c];
        const uint32_t n_out = m_move_base[c+1] - mb;
        if( n_out == 0 ) return;
        const uint32_t n = m_offset[c+1] - m_offset[c];
        const uint32_t keep = n - n_out;
        const uint32_t * __restrict__ codes = m_codes + m_offset[c];
        uint32_t rank = 0, counted = keep;   // kept particles in [keep,counted)
        for(uint32_t j=keep+ONIKA_CU_THREAD_IDX;j<n;j+=ONIKA_CU_BLOCK_SIZE)
        {
          if( codes[j] != PARTICLE_STAYS ) continue;
          for(;counted<j;counted++) { if( codes[counted] == PARTICLE_STAYS ) ++ rank; }
          m_cells[c].set_tuple( m_move_src_idx[mb+rank], m_cells[c][j] );
        }
      }
    };

    // step 6: particles entering a cell, after the kept ones, in move order
    template<class CellT, class TupleT>
    struct ScatterFunctor
    {
      CellT * m_cells = nullptr;
      const uint64_t * m_offset = nullptr;
      const uint64_t * m_move_base = nullptr;
      const uint64_t * m_in_begin = nullptr;
      const uint32_t * m_in_moves = nullptr;
      const TupleT * m_gather = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t c ) const
      {
        const uint32_t * __restrict__ in = m_in_moves + m_in_begin[c];
        const uint32_t n_in = m_in_begin[c+1] - m_in_begin[c];
        if( n_in == 0 ) return;
        const uint32_t keep = ( m_offset[c+1] - m_offset[c] ) - ( m_move_base[c+1] - m_move_base[c] );
        for(uint32_t i=ONIKA_CU_THREAD_IDX;i<n_in;i+=ONIKA_CU_BLOCK_SIZE)
        {
          const uint32_t k = in[i];
          uint32_t rank = 0;
          for(uint32_t q=0;q<n_in;q++) { if( in[q] < k ) ++ rank; }
          m_cells[c].set_tuple( keep + rank, m_gather[k] );
        }
      }
    };

    // the kernels below split a flat range in blocks of PER_BLOCK elements
    static inline constexpr uint32_t PER_BLOCK = 1024;

    // list of the particles leaving the grid, from device memory to memory read by the host
    struct CopyIndicesFunctor
    {
      const uint32_t * m_src = nullptr;
      uint32_t * m_dst = nullptr;
      uint32_t m_n = 0;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t b ) const
      {
        const uint32_t begin = b * PER_BLOCK, end = ( m_n - begin < PER_BLOCK ) ? m_n : begin + PER_BLOCK;
        for(uint32_t i=begin+ONIKA_CU_THREAD_IDX;i<end;i+=ONIKA_CU_BLOCK_SIZE) m_dst[i] = m_src[i];
      }
    };

    // particles leaving the grid, in move order, to memory read by the host
    template<class TupleT>
    struct PackOtbFunctor
    {
      const uint32_t * m_moves = nullptr;
      const TupleT * m_gather = nullptr;
      TupleT * m_otb = nullptr;
      uint32_t m_n = 0;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t b ) const
      {
        const uint32_t begin = b * PER_BLOCK, end = ( m_n - begin < PER_BLOCK ) ? m_n : begin + PER_BLOCK;
        for(uint32_t i=begin+ONIKA_CU_THREAD_IDX;i<end;i+=ONIKA_CU_BLOCK_SIZE) m_otb[i] = m_gather[ m_moves[i] ];
      }
    };
  }
}

namespace onika
{
  namespace parallel
  {
    template<class CellT> struct BlockParallelForFunctorTraits< exaStamp::move_opt_details::ClassifyFunctor<CellT> > { static inline constexpr bool CudaCompatible = true; };
    template<class CellT, class TupleT> struct BlockParallelForFunctorTraits< exaStamp::move_opt_details::GatherFunctor<CellT,TupleT> > { static inline constexpr bool CudaCompatible = true; };
    template<class CellT> struct BlockParallelForFunctorTraits< exaStamp::move_opt_details::CompactFunctor<CellT> > { static inline constexpr bool CudaCompatible = true; };
    template<class CellT, class TupleT> struct BlockParallelForFunctorTraits< exaStamp::move_opt_details::ScatterFunctor<CellT,TupleT> > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::move_opt_details::CopyIndicesFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<class TupleT> struct BlockParallelForFunctorTraits< exaStamp::move_opt_details::PackOtbFunctor<TupleT> > { static inline constexpr bool CudaCompatible = true; };
  }
}

namespace exaStamp
{
  using namespace exanb;

  template<class GridT>
  class MoveParticlesOpt : public OperatorNode
  {
    using CellParticles = typename GridT::CellParticles;
    using ParticleTuple = typename CellParticles::TupleValueType;
    using ParticleVector = std::vector<ParticleTuple>;
    using LocateParams = move_opt_details::LocateParams;
    using CellResizeRequest = move_opt_details::CellResizeRequest;
    static inline constexpr uint32_t PARTICLE_STAYS = move_opt_details::PARTICLE_STAYS;

    struct Scratch
    {
      std::vector<uint64_t> m_cell_offset;
      std::vector<uint32_t> m_move_code;
      std::vector<uint32_t> m_n_out;
      std::vector<uint32_t> m_src_cells;
      std::vector<uint64_t> m_move_base;
      std::vector<uint32_t> m_move_src_idx;
      std::vector<uint32_t> m_move_dst;
      std::vector<ParticleTuple> m_gather;
      std::vector<uint32_t> m_comp_cells;
      std::vector<uint64_t> m_comp_begin;
      std::vector<uint32_t> m_comp_hole;
      std::vector<uint32_t> m_comp_tail;
      std::vector<uint32_t> m_in_src;
      std::vector<uint32_t> m_in_cell;
      std::vector<uint32_t> m_in_slot;
      std::vector<uint32_t> m_n_in;
      std::vector<uint32_t> m_slot_cursor;
      std::vector<uint64_t> m_in_begin;
      std::vector<uint32_t> m_otb_moves;
      std::vector<CellResizeRequest> m_resize_requests;
      std::vector<CellParticles> m_views;
      std::vector<uint32_t> m_view_req;
      std::vector<size_t> m_view_capacity;
      long long m_error_count = 0;
      // GPU version: per cell counts in managed memory, per particle data in device memory
      onika::memory::CudaMMVector<uint64_t> m_gpu_offset;
      onika::memory::CudaMMVector<uint64_t> m_gpu_move_base;
      onika::memory::CudaMMVector<uint64_t> m_gpu_in_begin;
      onika::memory::CudaMMVector<uint32_t> m_gpu_n_out;
      onika::memory::CudaMMVector<uint32_t> m_gpu_n_in;
      onika::memory::CudaMMVector<uint32_t> m_gpu_cursor;
      onika::memory::CudaMMVector<uint32_t> m_gpu_n_mirror;
      onika::memory::CudaMMVector<uint32_t> m_gpu_otb_moves;
      onika::memory::CudaMMVector<ParticleTuple> m_gpu_otb;
      EllBuffer<uint32_t> m_gpu_codes;
      EllBuffer<uint32_t> m_gpu_move_src_idx;
      EllBuffer<uint32_t> m_gpu_in_moves;
      EllBuffer<ParticleTuple> m_gpu_gather;
      GpuCellsCheck m_gpu_cells_check;
    };

    ADD_SLOT( Domain         , domain                  , INPUT , REQUIRED );
    ADD_SLOT( GridT          , grid                    , INPUT_OUTPUT );
    ADD_SLOT( ParticleVector , otb_particles           , OUTPUT , DocString{"particles leaving the local grid (or entering a ghost cell)"} );
    ADD_SLOT( Scratch        , move_particles_opt_scratch , PRIVATE );
    ADD_SLOT( bool           , profile_phases          , INPUT , false , DocString{"print the time of each phase (ms) at each call"} );
    ADD_SLOT( bool           , fast_classify           , INPUT , true , DocString{"particles strictly inside their cell are kept without the full location test"} );
    ADD_SLOT( bool           , gpu_kernels             , INPUT , false , DocString{"move the particles with GPU kernels (discrete GPUs). Use rebuild_amr_gpu with it"} );
    ADD_SLOT( bool           , verify                  , INPUT , false , DocString{"with gpu_kernels: also run the host version and compare all particles (slow, for validation)"} );

  public:
    inline std::string documentation() const override final
    {
      return "Same as move_particles (same slots and decisions): moves particles to the cell that contains them, particles"
             " leaving the local grid go to otb_particles. No global critical section, at most one reallocation per cell,"
             " result independent of the thread count. After exaDEM's move_particles_interaction_opt.";
    }

    inline void execute() override final
    {
      if( ! *gpu_kernels ) { execute_host(); return; }
      if( *verify ) { execute_verify(); return; }
      if( ! execute_gpu() ) execute_host();
    }

  private:

    // same result as execute_host. Returns false, with nothing modified, if the host version has to be used.
    inline bool execute_gpu()
    {
      using namespace move_opt_details;
      static constexpr uint32_t MAX_INCOMING = 8192;   // ScatterFunctor compares all pairs of incoming particles of a cell
      GridT& g = *grid;
      ParticleVector& otb = *otb_particles;
      Scratch& s = *move_particles_opt_scratch;
      using clk = std::chrono::steady_clock;
      clk::time_point t_last = clk::now();
      std::ostringstream prof;
      auto phase = [&](const char* name) { if( ! *profile_phases ) return; const auto t = clk::now();
        prof << " " << name << "=" << std::chrono::duration<double,std::milli>(t - t_last).count(); t_last = t; };

      const size_t n_cells = g.number_of_cells();
      if( n_cells == 0 || n_cells >= size_t(PARTICLE_STAYS) ) return false;
      const bool on_gpu = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      CellParticles * const cells = g.cells();
      if( on_gpu && ! s.m_gpu_cells_check.all_addressable( cells, n_cells, g.cell_allocator() ) ) return false;   // particles just read from a file
      const IJK dims = g.dimension();
      const ssize_t gl = g.ghost_layers();
      const IJK inner_dims = { std::max(dims.i-2*gl, ssize_t(0)), std::max(dims.j-2*gl, ssize_t(0)), std::max(dims.k-2*gl, ssize_t(0)) };
      const size_t n_inner_cells = inner_dims.i * inner_dims.j * inner_dims.k;
      const LocateParams lp = make_locate_params( *domain, g );
      const bool fast_inside = *fast_classify && std::abs( lp.grid_cell_size - lp.dom_cell_size ) <= 1e-12 * lp.dom_cell_size
                            && norm( lp.grid_origin - lp.dom_origin ) <= 1e-12 * lp.dom_cell_size && domain->xform_is_identity();

      s.m_gpu_offset.resize( n_cells + 1 );
      uint64_t n_particles = 0;
      for(size_t c=0;c<n_cells;c++) { s.m_gpu_offset[c] = n_particles; n_particles += cells[c].size(); }
      s.m_gpu_offset[n_cells] = n_particles;
      if( n_particles >= std::numeric_limits<uint32_t>::max() ) return false;   // move indices are 32 bits
      s.m_gpu_n_out.assign( n_cells , 0 );
      s.m_gpu_n_in.assign( n_cells + 1 , 0 );
      s.m_gpu_n_mirror.assign( 1 , 0 );
      s.m_gpu_codes.reserve( n_particles , on_gpu );
      phase("offsets");

      // the wrapper returned by block_parallel_for waits for completion when it is destroyed
      onika::parallel::block_parallel_for( n_inner_cells
        , ClassifyFunctor<CellParticles>{ cells, lp, inner_dims, fast_inside, uint32_t(n_cells), s.m_gpu_offset.data(), s.m_gpu_codes.data()
                                        , s.m_gpu_n_out.data(), s.m_gpu_n_in.data(), s.m_gpu_n_mirror.data() }
        , parallel_execution_context("move_classify") );
      phase("classify");
      if( s.m_gpu_n_mirror[0] > 0 ) return false;    // the host version reports the error

      s.m_gpu_move_base.resize( n_cells + 1 );
      s.m_gpu_in_begin.resize( n_cells + 2 );
      uint64_t n_moves = 0, n_incoming = 0;
      uint32_t max_in = 0;
      for(size_t c=0;c<n_cells;c++)
      {
        s.m_gpu_move_base[c] = n_moves; n_moves += s.m_gpu_n_out[c];
        s.m_gpu_in_begin[c] = n_incoming; n_incoming += s.m_gpu_n_in[c];
        max_in = std::max( max_in , s.m_gpu_n_in[c] );
      }
      s.m_gpu_move_base[n_cells] = n_moves;
      s.m_gpu_in_begin[n_cells] = n_incoming;
      const uint32_t n_otb = s.m_gpu_n_in[n_cells];
      s.m_gpu_in_begin[n_cells+1] = n_incoming + n_otb;
      if( n_incoming + n_otb != n_moves ) fatal_error() << "move_particles_opt: " << n_moves << " particles leave a cell, " << n_incoming << " enter one and " << n_otb << " leave the grid" << std::endl;
      if( max_in > MAX_INCOMING ) return false;

      // from here the cells are modified
      otb.clear();
      if( n_moves == 0 ) { g.rebuild_particle_offsets(); return true; }
      s.m_gpu_cursor.assign( n_cells + 1 , 0 );
      s.m_gpu_gather.reserve( n_moves , on_gpu );
      s.m_gpu_move_src_idx.reserve( n_moves , on_gpu );
      s.m_gpu_in_moves.reserve( n_moves , on_gpu );
      phase("counts");

      onika::parallel::block_parallel_for( n_cells
        , GatherFunctor<CellParticles,ParticleTuple>{ cells, lp, s.m_gpu_offset.data(), s.m_gpu_move_base.data(), s.m_gpu_in_begin.data(), s.m_gpu_codes.data()
                                                    , s.m_gpu_cursor.data(), s.m_gpu_gather.data(), s.m_gpu_move_src_idx.data(), s.m_gpu_in_moves.data() }
        , parallel_execution_context("move_gather") );
      phase("gather");
      onika::parallel::block_parallel_for( n_cells
        , CompactFunctor<CellParticles>{ cells, s.m_gpu_offset.data(), s.m_gpu_move_base.data(), s.m_gpu_codes.data(), s.m_gpu_move_src_idx.data() }
        , parallel_execution_context("move_compact") );
      phase("compact");

      // sizes and storage, on the host. Only the cells that are reallocated have their particles read here.
      s.m_resize_requests.clear();
      for(size_t c=0;c<n_cells;c++)
      {
        if( s.m_gpu_n_out[c] > 0 || s.m_gpu_n_in[c] > 0 )
        {
          const uint32_t keep = uint32_t( s.m_gpu_offset[c+1] - s.m_gpu_offset[c] ) - s.m_gpu_n_out[c];
          s.m_resize_requests.push_back( CellResizeRequest{ static_cast<uint32_t>(c), keep, keep + s.m_gpu_n_in[c] } );
        }
      }
      resize_cells_preserving_prefix( cells, g.cell_allocator(), s );
      phase("resize");

      onika::parallel::block_parallel_for( n_cells
        , ScatterFunctor<CellParticles,ParticleTuple>{ cells, s.m_gpu_offset.data(), s.m_gpu_move_base.data(), s.m_gpu_in_begin.data(), s.m_gpu_in_moves.data(), s.m_gpu_gather.data() }
        , parallel_execution_context("move_scatter") );
      phase("scatter");

      if( n_otb > 0 )
      {
        // the list of "cell" n_cells was filled in any order: sorted, it is in move order
        const size_t n_blocks = ( n_otb + PER_BLOCK - 1 ) / PER_BLOCK;
        s.m_gpu_otb_moves.resize( n_otb );
        s.m_gpu_otb.resize( n_otb );
        onika::parallel::block_parallel_for( n_blocks , CopyIndicesFunctor{ s.m_gpu_in_moves.data() + n_incoming, s.m_gpu_otb_moves.data(), n_otb }
          , parallel_execution_context("move_copy_otb") );
        std::sort( s.m_gpu_otb_moves.begin() , s.m_gpu_otb_moves.end() );
        onika::parallel::block_parallel_for( n_blocks , PackOtbFunctor<ParticleTuple>{ s.m_gpu_otb_moves.data(), s.m_gpu_gather.data(), s.m_gpu_otb.data(), n_otb }
          , parallel_execution_context("move_pack_otb") );
        otb.assign( s.m_gpu_otb.data() , s.m_gpu_otb.data() + n_otb );
      }
      phase("otb");
      g.rebuild_particle_offsets();
      phase("offsets_rebuild");
      ldbg << "move_particles_opt: GPU kernels, incoming " << n_incoming << ", outside " << n_otb << ", touched cells " << s.m_resize_requests.size() << std::endl;
      if( *profile_phases ) lout << "move_particles_opt: gpu moves=" << n_moves << "/" << n_particles << " touched=" << s.m_resize_requests.size()
                                  << " reallocs=" << s.m_view_req.size() << " ms:" << prof.str() << std::endl;
      return true;
    }

    // byte comparison of all fields (some field types have no operator ==)
    static inline bool same_particle( const ParticleTuple& a , const ParticleTuple& b )
    {
      bool same = true;
      a.apply_fields( [&]( auto f , const auto& va ) { const auto vb = b[f]; same = same && std::memcmp( &va , &vb , sizeof(vb) ) == 0; } );
      return same;
    }

    // runs both versions from the same particles, compares them, and keeps the result of the GPU version
    inline void execute_verify()
    {
      GridT& g = *grid;
      auto snapshot = [&g]()
      {
        std::vector<ParticleVector> v( g.number_of_cells() );
        for(size_t c=0;c<v.size();c++) for(size_t j=0;j<g.cells()[c].size();j++) v[c].push_back( g.cells()[c][j] );
        return v;
      };
      auto restore = [&g]( const std::vector<ParticleVector>& v )
      {
        for(size_t c=0;c<v.size();c++)
        {
          g.cells()[c].clear( g.cell_allocator() );
          g.cells()[c].resize( v[c].size() , g.cell_allocator() );
          for(size_t j=0;j<v[c].size();j++) g.cells()[c].set_tuple( j , v[c][j] );
        }
        g.rebuild_particle_offsets();
      };
      const auto before = snapshot();
      if( ! execute_gpu() ) { lout << "move_particles_opt: verify: host version used" << std::endl; execute_host(); return; }
      const auto gpu = snapshot();
      const ParticleVector gpu_otb = *otb_particles;
      restore( before );
      execute_host();
      const auto host = snapshot();
      size_t n = 0, bad_sizes = 0, bad_particles = 0, bad_otb = ( gpu_otb.size() != otb_particles->size() );
      for(size_t c=0;c<host.size();c++)
      {
        n += host[c].size();
        if( gpu[c].size() != host[c].size() ) { ++ bad_sizes; continue; }
        for(size_t j=0;j<host[c].size();j++) if( ! same_particle( gpu[c][j] , host[c][j] ) ) ++ bad_particles;
      }
      if( ! bad_otb ) for(size_t i=0;i<gpu_otb.size();i++) if( ! same_particle( gpu_otb[i] , (*otb_particles)[i] ) ) ++ bad_otb;
      std::cout << "move_particles_opt: verify: " << n << " particles, " << gpu_otb.size() << " outside, differences: cell sizes=" << bad_sizes
                << " particles=" << bad_particles << " outside=" << bad_otb << ( bad_sizes + bad_particles + bad_otb == 0 ? " OK" : " FAILED" ) << std::endl;
      restore( gpu );
      *otb_particles = gpu_otb;
    }

    inline void execute_host()
    {
      GridT& g = *grid;
      ParticleVector& otb = *otb_particles;
      Scratch& s = *move_particles_opt_scratch;
      otb.clear();
      using clk = std::chrono::steady_clock;
      clk::time_point t_last = clk::now();
      std::ostringstream prof;
      auto phase = [&](const char* name) { if( ! *profile_phases ) return; const auto t = clk::now();
        prof << " " << name << "=" << std::chrono::duration<double,std::milli>(t - t_last).count(); t_last = t; };

      const size_t n_cells = g.number_of_cells();
      if( n_cells == 0 ) { g.rebuild_particle_offsets(); return; }
      if( n_cells >= size_t(PARTICLE_STAYS) ) fatal_error() << "move_particles_opt: too many cells (" << n_cells << ")" << std::endl;

      CellParticles * const cells = g.cells();
      const auto & alloc = g.cell_allocator();
      const IJK dims = g.dimension();
      const ssize_t gl = g.ghost_layers();
      const IJK inner_dims = { std::max(dims.i-2*gl, ssize_t(0)), std::max(dims.j-2*gl, ssize_t(0)), std::max(dims.k-2*gl, ssize_t(0)) };
      const size_t n_inner_cells = inner_dims.i * inner_dims.j * inner_dims.k;
      const LocateParams lp = move_opt_details::make_locate_params( *domain, g );
      // the fast path assumes grid cells = domain cells (same origin and size), as set up by exaNBody's domain/grid
      const bool fast_inside = *fast_classify && std::abs( lp.grid_cell_size - lp.dom_cell_size ) <= 1e-12 * lp.dom_cell_size
                            && norm( lp.grid_origin - lp.dom_origin ) <= 1e-12 * lp.dom_cell_size && domain->xform_is_identity();

      // ---------- 1. per cell particle offsets ----------
      s.m_cell_offset.resize( n_cells + 1 );
      uint64_t n_particles = 0;
      for(size_t c=0;c<n_cells;c++) { s.m_cell_offset[c] = n_particles; n_particles += cells[c].size(); }
      s.m_cell_offset[n_cells] = n_particles;
      if( s.m_move_code.size() < n_particles ) s.m_move_code.resize( n_particles );
      s.m_n_out.assign( n_cells, 0 );

      phase("offsets");
      // ---------- 2. classification, per inner cell ----------
      long long n_errors = 0;
      size_t err_cell = 0, err_part = 0; int err_code = 0; double err_value = 0.0;
#     pragma omp parallel for schedule(dynamic,16) reduction(+:n_errors)
      for(size_t b=0;b<n_inner_cells;b++)
      {
        const IJK inner = grid_index_to_ijk( inner_dims, b );
        const IJK src_loc = { inner.i + gl, inner.j + gl, inner.k + gl };
        const size_t cell_i = grid_ijk_to_index( dims, src_loc );
        const double * __restrict__ rx = cells[cell_i][field::rx];
        const double * __restrict__ ry = cells[cell_i][field::ry];
        const double * __restrict__ rz = cells[cell_i][field::rz];
        const uint32_t n = cells[cell_i].size();
        uint32_t * __restrict__ codes = s.m_move_code.data() + s.m_cell_offset[cell_i];
        uint32_t n_out = 0;
        // fast path: a particle strictly inside its own cell (margin far above the rounding of the division in
        // periodic_location) stays: same decision as classify_particle, without its 3 divisions and floors.
        // Own cell = domain cell (grid_offset + src_loc), inside the domain, so no wrapping nor mirror crossing.
        const double cs = lp.dom_cell_size, margin = cs * 1.0e-9;
        const double lo_x = lp.dom_origin.x + (lp.grid_offset.i + src_loc.i) * cs + margin, hi_x = lo_x + cs - 2.0 * margin;
        const double lo_y = lp.dom_origin.y + (lp.grid_offset.j + src_loc.j) * cs + margin, hi_y = lo_y + cs - 2.0 * margin;
        const double lo_z = lp.dom_origin.z + (lp.grid_offset.k + src_loc.k) * cs + margin, hi_z = lo_z + cs - 2.0 * margin;
        const bool fast_path = fast_inside && ( src_loc.i + lp.grid_offset.i ) >= 0 && ( src_loc.i + lp.grid_offset.i ) < lp.dom_dims.i
                                           && ( src_loc.j + lp.grid_offset.j ) >= 0 && ( src_loc.j + lp.grid_offset.j ) < lp.dom_dims.j
                                           && ( src_loc.k + lp.grid_offset.k ) >= 0 && ( src_loc.k + lp.grid_offset.k ) < lp.dom_dims.k;
        for(uint32_t j=0;j<n;j++)
        {
          const Vec3d r = { rx[j], ry[j], rz[j] };
          if( fast_path && r.x > lo_x && r.x < hi_x && r.y > lo_y && r.y < hi_y && r.z > lo_z && r.z < hi_z ) { codes[j] = PARTICLE_STAYS; continue; }
          const int mirror = move_opt_details::check_mirror_crossing( lp, r );
          if( mirror != 0 )
          {
            ++ n_errors;
#           pragma omp critical(move_particles_opt_error)
            if( err_code == 0 )
            {
              const int axis = ( mirror > 0 ? mirror : -mirror ) - 1;
              err_cell = cell_i; err_part = j; err_code = mirror; err_value = axis==0 ? r.x : ( axis==1 ? r.y : r.z );
            }
          }
          const uint32_t code = move_opt_details::classify_particle( lp, src_loc, r, n_cells );
          codes[j] = code;
          if( code != PARTICLE_STAYS ) ++ n_out;
        }
        s.m_n_out[cell_i] = n_out;
      }
      if( n_errors > 0 )
      {
        const int axis = ( err_code > 0 ? err_code : -err_code ) - 1;
        fatal_error() << "Cell#" << err_cell << "/P#" << err_part << " crossed " << char('X'+axis) << ( err_code > 0 ? "- mirror" : "+ mirror" )
                      << " : " << char('X'+axis) << "=" << err_value << " (" << n_errors << " particle(s) crossed a mirror boundary)" << std::endl;
      }

      phase("classify");
      // ---------- 3. outgoing particles: source cells and offsets ----------
      s.m_src_cells.clear();
      s.m_move_base.clear();
      uint64_t n_moves = 0;
      for(size_t c=0;c<n_cells;c++)
      {
        if( s.m_n_out[c] > 0 ) { s.m_src_cells.push_back(c); s.m_move_base.push_back(n_moves); n_moves += s.m_n_out[c]; }
      }
      s.m_move_base.push_back( n_moves );
      ldbg << "move_particles_opt: " << n_moves << " moving particles out of " << n_particles << ", from " << s.m_src_cells.size() << " cells" << std::endl;
      if( n_moves == 0 ) { g.rebuild_particle_offsets(); return; }
      if( n_moves >= std::numeric_limits<uint32_t>::max() ) fatal_error() << "move_particles_opt: too many moving particles (" << n_moves << ")" << std::endl;

      phase("src_cells");
      // ---------- 4. gather moving particles (increasing index order in each source cell) ----------
      s.m_move_src_idx.resize( n_moves );
      s.m_move_dst.resize( n_moves );
      if( s.m_gather.size() < n_moves ) s.m_gather.resize( n_moves );
      const size_t n_src = s.m_src_cells.size();
#     pragma omp parallel for schedule(dynamic,16)
      for(size_t b=0;b<n_src;b++)
      {
        const uint32_t c = s.m_src_cells[b];
        const uint32_t * __restrict__ codes = s.m_move_code.data() + s.m_cell_offset[c];
        const uint32_t n = cells[c].size();
        uint64_t k = s.m_move_base[b];
        for(uint32_t j=0;j<n;j++)
        {
          const uint32_t code = codes[j];
          if( code == PARTICLE_STAYS ) continue;
          ParticleTuple t = cells[c][j];
          Vec3d r = { t[field::rx], t[field::ry], t[field::rz] };
          move_opt_details::periodic_location( lp, r );
          t[field::rx] = r.x; t[field::ry] = r.y; t[field::rz] = r.z;
          s.m_gather[k] = t;
          s.m_move_src_idx[k] = j;
          s.m_move_dst[k] = code;
          ++ k;
        }
        assert( k == s.m_move_base[b+1] );
      }

      phase("gather");
      // ---------- 5. host side plan ----------
      // 5.a incoming particles per cell, particles leaving the grid
      s.m_n_in.assign( n_cells, 0 );
      s.m_otb_moves.clear();
      for(uint64_t k=0;k<n_moves;k++)
      {
        const uint32_t d = s.m_move_dst[k];
        if( d >= n_cells ) s.m_otb_moves.push_back(k); else ++ s.m_n_in[d];
      }
      // 5.b destination slots: incoming particles after the kept ones, in move order (deterministic)
      s.m_in_begin.resize( n_cells + 1 );
      uint64_t n_incoming = 0;
      for(size_t c=0;c<n_cells;c++) { s.m_in_begin[c] = n_incoming; n_incoming += s.m_n_in[c]; }
      s.m_in_begin[n_cells] = n_incoming;
      s.m_slot_cursor.assign( n_cells, 0 );
      s.m_in_src.resize( n_incoming );
      s.m_in_cell.resize( n_incoming );
      s.m_in_slot.resize( n_incoming );
      for(uint64_t k=0;k<n_moves;k++)
      {
        const uint32_t d = s.m_move_dst[k];
        if( d >= n_cells ) continue;
        const uint32_t rank_in_cell = s.m_slot_cursor[d] ++;
        const uint64_t pos = s.m_in_begin[d] + rank_in_cell;
        const uint32_t keep = ( s.m_cell_offset[d+1] - s.m_cell_offset[d] ) - s.m_n_out[d];
        s.m_in_src[pos] = k;
        s.m_in_cell[pos] = d;
        s.m_in_slot[pos] = keep + rank_in_cell;
      }
      // 5.c compaction: holes (removed particles below the new size) are filled with the surviving particles at or
      // beyond the new size, both taken in increasing order
      s.m_comp_cells.clear(); s.m_comp_begin.clear(); s.m_comp_hole.clear(); s.m_comp_tail.clear();
      for(size_t b=0;b<n_src;b++)
      {
        const uint32_t c = s.m_src_cells[b];
        const uint32_t n = s.m_cell_offset[c+1] - s.m_cell_offset[c];
        const uint64_t mb = s.m_move_base[b], me = s.m_move_base[b+1];
        const uint32_t keep = n - static_cast<uint32_t>( me - mb );
        const uint64_t pair_begin = s.m_comp_hole.size();
        uint64_t hi = mb;
        while( hi < me && s.m_move_src_idx[hi] < keep ) { s.m_comp_hole.push_back( s.m_move_src_idx[hi] ); ++ hi; }
        if( hi > mb )
        {
          for(uint32_t j=keep;j<n;j++)
          {
            if( hi < me && s.m_move_src_idx[hi] == j ) ++ hi;
            else s.m_comp_tail.push_back( j );
          }
          assert( s.m_comp_tail.size() == s.m_comp_hole.size() );
          s.m_comp_cells.push_back( c );
          s.m_comp_begin.push_back( pair_begin );
        }
      }
      s.m_comp_begin.push_back( s.m_comp_hole.size() );
      // 5.d touched cells and their new sizes
      s.m_resize_requests.clear();
      for(size_t c=0;c<n_cells;c++)
      {
        if( s.m_n_out[c] > 0 || s.m_n_in[c] > 0 )
        {
          const uint32_t n = s.m_cell_offset[c+1] - s.m_cell_offset[c];
          const uint32_t keep = n - s.m_n_out[c];
          s.m_resize_requests.push_back( CellResizeRequest{ static_cast<uint32_t>(c), keep, keep + s.m_n_in[c] } );
        }
      }

      phase("plan");
      // ---------- 6. compaction, per source cell with holes ----------
      const size_t n_comp = s.m_comp_cells.size();
#     pragma omp parallel for schedule(dynamic,16)
      for(size_t b=0;b<n_comp;b++)
      {
        const uint32_t c = s.m_comp_cells[b];
        for(uint64_t k=s.m_comp_begin[b];k<s.m_comp_begin[b+1];k++) cells[c].set_tuple( s.m_comp_hole[k], cells[c][ s.m_comp_tail[k] ] );
      }

      phase("compact");
      // ---------- 7. cell storage resize, at most one reallocation per cell, kept prefix preserved ----------
      resize_cells_preserving_prefix( cells, alloc, s );

      phase("resize");
      // ---------- 8. scatter incoming particles ----------
#     pragma omp parallel for schedule(static)
      for(uint64_t i=0;i<n_incoming;i++)
      {
        cells[ s.m_in_cell[i] ].set_tuple( s.m_in_slot[i], s.m_gather[ s.m_in_src[i] ] );
      }

      phase("scatter");
      // ---------- 9. particles leaving the grid, in move order ----------
      otb.resize( s.m_otb_moves.size() );
      for(size_t i=0;i<s.m_otb_moves.size();i++) otb[i] = s.m_gather[ s.m_otb_moves[i] ];

      ldbg << "move_particles_opt: incoming " << n_incoming << ", outside " << otb.size() << ", touched cells " << s.m_resize_requests.size() << std::endl;
      phase("otb");
      g.rebuild_particle_offsets();
      phase("offsets_rebuild");
      if( *profile_phases ) lout << "move_particles_opt: moves=" << n_moves << "/" << n_particles << " touched=" << s.m_resize_requests.size()
                                  << " reallocs=" << s.m_view_req.size() << " ms:" << prof.str() << std::endl;
    }

  private:
    // same as exaDEM particle_motion::resize_cells_preserving_prefix: new storages are allocated first (with the
    // capacity a regular resize would give), preserved particles copied in parallel, then old storages released
    template<class AllocT>
    static inline void resize_cells_preserving_prefix( CellParticles * cells, const AllocT& alloc, Scratch& s )
    {
      using AllocStrategy = onika::memory::DefaultAllocationStrategy;
      s.m_view_req.clear();
      s.m_view_capacity.clear();
      for(size_t r=0;r<s.m_resize_requests.size();r++)
      {
        const CellResizeRequest& rq = s.m_resize_requests[r];
        auto & cell = cells[rq.cell];
        const size_t capacity = cell.capacity();
        const size_t new_capacity = AllocStrategy::update_capacity( rq.new_size, capacity, CellParticles::chunksize() );
        if( new_capacity == capacity || rq.new_size == 0 )
        {
          cell.resize( rq.new_size, alloc );  // no reallocation, or storage release
        }
        else if( rq.keep == 0 )
        {
          // nothing to preserve: adopt a new storage without copy
          void * storage = alloc.allocate( new_capacity );
          cell.unsafe_storage_free( alloc );
          cell.unsafe_reset();
          cell.unsafe_make_view( storage, new_capacity );
          cell.resize( rq.new_size, alloc );
          assert( cell.capacity() == new_capacity );
        }
        else
        {
          s.m_view_req.push_back( r );
          s.m_view_capacity.push_back( new_capacity );
        }
      }
      const size_t n_views = s.m_view_req.size();
      if( n_views == 0 ) return;
      s.m_views.clear();
      s.m_views.resize( n_views );
      for(size_t k=0;k<n_views;k++)
      {
        void * storage = alloc.allocate( s.m_view_capacity[k] );
        s.m_views[k].unsafe_make_view( storage, s.m_view_capacity[k] );
      }
#     pragma omp parallel for schedule(dynamic,16)
      for(size_t k=0;k<n_views;k++)
      {
        const CellResizeRequest& rq = s.m_resize_requests[ s.m_view_req[k] ];
        for(uint32_t j=0;j<rq.keep;j++) s.m_views[k].set_tuple( j, cells[rq.cell][j] );
      }
      for(size_t k=0;k<n_views;k++)
      {
        const CellResizeRequest& rq = s.m_resize_requests[ s.m_view_req[k] ];
        auto & cell = cells[rq.cell];
        cell.unsafe_storage_free( alloc );
        cell.unsafe_reset();
        cell = std::move( s.m_views[k] );    // adopts the new storage (size == capacity here)
        cell.resize( rq.new_size, alloc );   // capacity already adequate: no reallocation
        assert( cell.capacity() == s.m_view_capacity[k] );
      }
      s.m_views.clear();
    }
  };

  template<class GridT> using MoveParticlesOptTmpl = MoveParticlesOpt<GridT>;

  ONIKA_AUTORUN_INIT(move_particles_opt)
  {
    OperatorNodeFactory::instance()->register_factory( "move_particles_opt", make_grid_variant_operator< MoveParticlesOptTmpl > );
  }

}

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

#include <vector>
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

    inline ssize_t positive_mod( ssize_t i, ssize_t n ) { return ( (i % n) + n ) % n; }
    inline ssize_t floor_to_index( double x ) { return static_cast<ssize_t>( std::floor(x) ); }

    // same as exanb::domain_periodic_location : absolute (domain) cell of r, with the periodic wrapping applied to r
    inline IJK periodic_location( const LocateParams& p, Vec3d& r )
    {
      IJK loc = { floor_to_index( (r.x - p.dom_origin.x) / p.dom_cell_size ),
                  floor_to_index( (r.y - p.dom_origin.y) / p.dom_cell_size ),
                  floor_to_index( (r.z - p.dom_origin.z) / p.dom_cell_size ) };
      if( (loc.i < 0 || loc.i >= p.dom_dims.i) && p.periodic[0] ) { const ssize_t o = loc.i; loc.i = positive_mod(loc.i, p.dom_dims.i); r.x += (loc.i - o) * p.dom_cell_size; }
      if( (loc.j < 0 || loc.j >= p.dom_dims.j) && p.periodic[1] ) { const ssize_t o = loc.j; loc.j = positive_mod(loc.j, p.dom_dims.j); r.y += (loc.j - o) * p.dom_cell_size; }
      if( (loc.k < 0 || loc.k >= p.dom_dims.k) && p.periodic[2] ) { const ssize_t o = loc.k; loc.k = positive_mod(loc.k, p.dom_dims.k); r.z += (loc.k - o) * p.dom_cell_size; }
      return loc;
    }

    inline bool grid_has_cell( const IJK& dims, const IJK& loc )
    {
      return loc.i >= 0 && loc.i < dims.i && loc.j >= 0 && loc.j < dims.j && loc.k >= 0 && loc.k < dims.k;
    }

    // mirror boundaries cannot be crossed: 0 if ok, else (axis+1) for the low side, -(axis+1) for the high side
    inline int check_mirror_crossing( const LocateParams& p, const Vec3d& r )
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
    inline uint32_t classify_particle( const LocateParams& p, const IJK& src_loc, Vec3d r, uint32_t n_cells )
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
  }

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
    };

    ADD_SLOT( Domain         , domain                  , INPUT , REQUIRED );
    ADD_SLOT( GridT          , grid                    , INPUT_OUTPUT );
    ADD_SLOT( ParticleVector , otb_particles           , OUTPUT , DocString{"particles leaving the local grid (or entering a ghost cell)"} );
    ADD_SLOT( Scratch        , move_particles_opt_scratch , PRIVATE );
    ADD_SLOT( bool           , profile_phases          , INPUT , false , DocString{"print the time of each phase (ms) at each call"} );
    ADD_SLOT( bool           , fast_classify           , INPUT , true , DocString{"particles strictly inside their cell are kept without the full location test"} );

  public:
    inline std::string documentation() const override final
    {
      return "Same as move_particles (same slots and decisions): moves particles to the cell that contains them, particles"
             " leaving the local grid go to otb_particles. No global critical section, at most one reallocation per cell,"
             " result independent of the thread count. After exaDEM's move_particles_interaction_opt.";
    }

    inline void execute() override final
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

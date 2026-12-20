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

// Domain box helpers shared by the crystal builders : fractional coordinates of the (triclinic) domain, a periodic
// overlap hash, the existing atoms of all the processes, and the region test.

#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/grid_cell_particles/particle_region.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <onika/math/basic_types_accessors.h>
#include <onika/log.h>

#include <vector>
#include <array>
#include <limits>
#include <algorithm>
#include <cmath>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  // ---------------------------------------------------------------------------------------------------------------
  // box of the domain, physical frame : r_phys = B f + origin, with f the fraction of the box (grid space
  // r_grid = bmin + f * size, r_phys = xform r_grid)
  struct LatticeBox
  {
    Mat3d m_B;
    Mat3d m_inv_B;
    Vec3d m_origin;
    Vec3d m_bmin;
    Vec3d m_size;
    Mat3d m_xform;
    bool m_periodic[3] = {true,true,true};

    inline void init( const Domain& domain )
    {
      m_bmin = domain.bounds().bmin;
      m_size = domain.bounds().bmax - domain.bounds().bmin;
      m_xform = domain.xform();
      m_B = m_xform * onika::math::make_diagonal_matrix( m_size );
      m_inv_B = inverse( m_B );
      m_origin = m_xform * m_bmin;
      m_periodic[0] = domain.periodic_boundary_x();
      m_periodic[1] = domain.periodic_boundary_y();
      m_periodic[2] = domain.periodic_boundary_z();
    }
    inline Vec3d frac_of_phys( const Vec3d& r ) const { return m_inv_B * ( r - m_origin ); }
    inline Vec3d phys_of_frac( const Vec3d& f ) const { return m_B * f + m_origin; }
    inline Vec3d grid_of_frac( const Vec3d& f ) const { return m_bmin + Vec3d{ f.x*m_size.x , f.y*m_size.y , f.z*m_size.z }; }
    inline Vec3d frac_of_grid( const Vec3d& r ) const { return Vec3d{ (r.x-m_bmin.x)/m_size.x , (r.y-m_bmin.y)/m_size.y , (r.z-m_bmin.z)/m_size.z }; }
    // distance between the planes of two box vectors (ang), along each direction
    inline Vec3d heights() const
    {
      using onika::math::cross; using onika::math::norm;
      const Vec3d a = column1(m_B), b = column2(m_B), c = column3(m_B);
      const double V = std::fabs( onika::math::determinant(m_B) );
      return Vec3d{ V / norm(cross(b,c)) , V / norm(cross(c,a)) , V / norm(cross(a,b)) };
    }
    inline double volume() const { return std::fabs( onika::math::determinant(m_B) ); }
  };

  // atoms closer than a distance, in a periodic triclinic box : cells of the fractional coordinates, each at least
  // `dist` thick, so that the neighbours of an atom are in the 27 cells around it. The image of a neighbour is the
  // shift of its cell : distances are exact for any cell shape.
  class LatticeOverlap
  {
  public:
    inline void init( const LatticeBox& box, double dist )
    {
      m_box = box;
      m_dist = dist;
      const Vec3d h = box.heights();
      const double d = std::max( dist , 1.e-3 );
      m_n[0] = std::max( 1L , long( std::floor( h.x / d ) ) );
      m_n[1] = std::max( 1L , long( std::floor( h.y / d ) ) );
      m_n[2] = std::max( 1L , long( std::floor( h.z / d ) ) );
      // bounded memory : at most ~ 2^24 cells
      while( double(m_n[0])*m_n[1]*m_n[2] > 16777216.0 ) { for(auto& n : m_n) n = std::max( 1L , n/2 ); }
      m_head.assign( m_n[0]*m_n[1]*m_n[2] , -1 );
      m_next.clear(); m_pos.clear();
    }
    // f : fraction of the box, wrapped in [0,1) along periodic directions
    inline void insert( const Vec3d& f )
    {
      const long c = cell_index( f );
      m_pos.push_back( f );
      m_next.push_back( m_head[c] );
      m_head[c] = m_pos.size()-1;
    }
    inline bool overlaps( const Vec3d& f ) const
    {
      if( m_dist <= 0.0 ) return false;
      long ci[3];
      cell_coords( f, ci );
      const double d2 = m_dist * m_dist;
      for(int dx=-1;dx<=1;dx++) for(int dy=-1;dy<=1;dy++) for(int dz=-1;dz<=1;dz++)
      {
        long c[3] = { ci[0]+dx , ci[1]+dy , ci[2]+dz };
        double shift[3] = {0.,0.,0.};
        bool skip = false;
        for(int k=0;k<3;k++)
        {
          if( c[k] < 0 || c[k] >= m_n[k] )
          {
            if( ! m_box.m_periodic[k] ) { skip = true; break; }
            const long w = ( c[k] < 0 ) ? -1 : 1;
            c[k] -= w * m_n[k];
            shift[k] = double(w);
          }
        }
        if( skip ) continue;
        for(long p = m_head[ (c[0]*m_n[1]+c[1])*m_n[2]+c[2] ]; p>=0; p=m_next[p])
        {
          const Vec3d df = m_pos[p] + Vec3d{shift[0],shift[1],shift[2]} - f;
          const Vec3d dr = m_box.m_B * df;
          if( onika::math::dot(dr,dr) < d2 ) return true;
        }
      }
      return false;
    }
    // atoms of one crystal, with their unwrapped positions u : a contact is an overlap only if it goes through a
    // periodic image that is not the crystal's own neighbour (the direct distance of the unwrapped positions is larger).
    // lattice_axis[k] : the domain vector k is a lattice vector of the crystal, so crossing that boundary leads to the
    // crystal's own neighbour : the unwrapped difference is taken modulo that vector.
    inline void insert_unwrapped( const Vec3d& f, const Vec3d& u ) { insert( f ); m_unw.push_back( u ); }
    inline bool overlaps_across_boundary( const Vec3d& f, const Vec3d& u, const bool lattice_axis[3] ) const
    {
      if( m_dist <= 0.0 ) return false;
      long ci[3];
      cell_coords( f, ci );
      const double d2 = m_dist * m_dist;
      for(int dx=-1;dx<=1;dx++) for(int dy=-1;dy<=1;dy++) for(int dz=-1;dz<=1;dz++)
      {
        long c[3] = { ci[0]+dx , ci[1]+dy , ci[2]+dz };
        double shift[3] = {0.,0.,0.};
        bool skip = false;
        for(int k=0;k<3;k++)
        {
          if( c[k] < 0 || c[k] >= m_n[k] )
          {
            if( ! m_box.m_periodic[k] ) { skip = true; break; }
            const long w = ( c[k] < 0 ) ? -1 : 1;
            c[k] -= w * m_n[k];
            shift[k] = double(w);
          }
        }
        if( skip ) continue;
        for(long p = m_head[ (c[0]*m_n[1]+c[1])*m_n[2]+c[2] ]; p>=0; p=m_next[p])
        {
          const Vec3d dr = m_box.m_B * ( m_pos[p] + Vec3d{shift[0],shift[1],shift[2]} - f );
          const double r2 = onika::math::dot(dr,dr);
          if( r2 >= d2 ) continue;
          Vec3d du = m_unw[p] - u;
          if( lattice_axis[0] ) du.x -= std::round( du.x );
          if( lattice_axis[1] ) du.y -= std::round( du.y );
          if( lattice_axis[2] ) du.z -= std::round( du.z );
          const Vec3d dd = m_box.m_B * du;
          if( onika::math::dot(dd,dd) > r2 + 1.e-6 ) return true;
        }
      }
      return false;
    }
    inline size_t size() const { return m_pos.size(); }
  private:
    inline void cell_coords( const Vec3d& f, long ci[3] ) const
    {
      const double ff[3] = { f.x , f.y , f.z };
      for(int k=0;k<3;k++) ci[k] = std::clamp( long( std::floor( ff[k] * m_n[k] ) ) , 0L , m_n[k]-1 );
    }
    inline long cell_index( const Vec3d& f ) const { long ci[3]; cell_coords(f,ci); return (ci[0]*m_n[1]+ci[1])*m_n[2]+ci[2]; }
    LatticeBox m_box;
    double m_dist = 0.0;
    long m_n[3] = {1,1,1};
    std::vector<long> m_head, m_next;
    std::vector<Vec3d> m_pos;
    std::vector<Vec3d> m_unw;
  };

  inline Vec3d lattice_wrap( const LatticeBox& box, Vec3d f )
  {
    if( box.m_periodic[0] ) f.x = frac_mod1( f.x );
    if( box.m_periodic[1] ) f.y = frac_mod1( f.y );
    if( box.m_periodic[2] ) f.z = frac_mod1( f.z );
    return f;
  }

  // true if every process holds the whole grid without ghost cells (setup, before the domain decomposition)
  template<class GridT>
  inline bool lattice_whole_grid( MPI_Comm comm, const Domain& domain, const GridT& grid )
  {
    const IJK o = grid.offset(), d = grid.dimension(), dd = domain.grid_dimension();
    int whole = ( o.i==0 && o.j==0 && o.k==0 && d.i==dd.i && d.j==dd.j && d.k==dd.k ) ? 1 : 0;
    MPI_Allreduce( MPI_IN_PLACE, &whole, 1, MPI_INT, MPI_MIN, comm );
    return whole != 0;
  }

  // existing atoms (all processes), as fractions of the box. Also the largest atom id and idmol (-1 : none).
  template<class GridT>
  inline void lattice_existing_atoms( MPI_Comm comm, const Domain& domain, const GridT& grid, const LatticeBox& box,
                                               std::vector<Vec3d>& all_frac, int64_t& max_id, int64_t& max_idmol )
  {
    const bool whole = lattice_whole_grid( comm, domain, grid );
    std::vector<double> local;
    max_id = -1; max_idmol = -1;
    const auto* cells = grid.cells();
    const size_t ncells = grid.number_of_cells();
    for(size_t c=0;c<ncells;c++)
    {
      if( ! whole && grid.is_ghost_cell(c) ) continue;
      const size_t n = cells[c].size();
      const auto* rx = cells[c][field::rx];
      const auto* ry = cells[c][field::ry];
      const auto* rz = cells[c][field::rz];
      for(size_t p=0;p<n;p++)
      {
        const Vec3d f = lattice_wrap( box, box.frac_of_grid( Vec3d{ rx[p] , ry[p] , rz[p] } ) );
        local.push_back( f.x ); local.push_back( f.y ); local.push_back( f.z );
      }
      if constexpr ( grid_has_field_v<GridT,field::_id> )
      {
        const auto* id = cells[c][field::id];
        for(size_t p=0;p<n;p++) max_id = std::max( max_id , int64_t(id[p]) );
      }
      if constexpr ( grid_has_field_v<GridT,field::_idmol> )
      {
        const auto* im = cells[c][field::idmol];
        for(size_t p=0;p<n;p++) max_idmol = std::max( max_idmol , int64_t(im[p]) );
      }
    }
    int np = 1; MPI_Comm_size( comm, &np );
    int nloc = local.size();
    std::vector<int> counts(np), displs(np,0);
    MPI_Allgather( &nloc, 1, MPI_INT, counts.data(), 1, MPI_INT, comm );
    for(int r=1;r<np;r++) displs[r] = displs[r-1] + counts[r-1];
    const size_t total = size_t(displs[np-1]) + counts[np-1];
    std::vector<double> all( total );
    MPI_Allgatherv( local.data(), nloc, MPI_DOUBLE, all.data(), counts.data(), displs.data(), MPI_DOUBLE, comm );
    all_frac.resize( total/3 );
    for(size_t i=0;i<total/3;i++) all_frac[i] = Vec3d{ all[3*i] , all[3*i+1] , all[3*i+2] };
    MPI_Allreduce( MPI_IN_PLACE, &max_id, 1, MPI_INT64_T, MPI_MAX, comm );
    MPI_Allreduce( MPI_IN_PLACE, &max_idmol, 1, MPI_INT64_T, MPI_MAX, comm );
  }

  // region test of a physical position : the region is in the physical frame (as particle filters use it)
  inline bool lattice_in_region( const ParticleRegionCSGShallowCopy* region, const Vec3d& r_phys )
  {
    if( region == nullptr ) return true;
    return region->contains( r_phys );
  }
}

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
#pragma once

// PPPM (particle-particle particle-mesh) long range coulomb, for orthogonal and triclinic cells : parameters.
// Hockney and Eastwood, Computer Simulation Using Particles ; slab correction : Yeh and Berkowitz, J. Chem. Phys. 111, 3155, 1999.
//   pppm_accuracy.h      : error estimates, choice of the mesh and of g_ewald
//   pppm_influence.h     : influence function, initialization of the parameters (pppm_init_parameters)
//   pppm_particle_mesh.h : particle <-> mesh kernels
//   pppm_mesh_func.h     : kernels on the mesh points
//   pppm_fft.h           : FFTs
// Mesh coordinates are fractional coordinates (r - bmin) / bounds_size times the number of mesh points, in any cell.

#include <exaStamp/potential/coulombic/ewald.h>
#include <onika/memory/allocator.h>
#include <onika/cuda/cuda.h>
#include <onika/log.h>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <vector>
#include <mpi.h>

namespace exaStamp
{
inline namespace coulombic_ewald
{
  using namespace exanb;

  namespace pppm_constants
  {
    static constexpr int MAX_ORDER = 7;                   // charge assignment order
    static constexpr int MAX_MESH = 16384;                // mesh points in one direction
    static constexpr int MAX_ITERATIONS = 10000;          // Newton iterations for g_ewald
    static constexpr double TOLERANCE = 1.0e-5;           // convergence of g_ewald (error difference, eV/ang) and of slab_auto (relative)
    static constexpr double IMAGE_SUM_EPSILON = 1.0e-7;   // truncation of the sum over images of the influence function
    static constexpr double FOUR_PI_ROUNDED = 12.5663706; // 4.pi with 9 digits, influence function with diff ik : changing it changes the reference results
  }

  // Distributed mesh (MPI ranks > 1) : real space mesh split in z slabs (rank r owns planes [zlo[r],zlo[r+1]) ), reciprocal
  // space split in y rows, each rank's rows closed under y -> -y so that the -k partner of a local k point is local.
  // Local reciprocal layout : index (l*nx + ix)*nz + iz for local row l (global y = rows_all[row_first[rank]+l]).
  struct PPPMDecomposition
  {
    bool distributed = false;
    int nprocs = 1, rank = 0;
    std::vector<int> zlo;       // nprocs+1
    std::vector<int> row_first; // nprocs+1
    std::vector<int> rows_all;  // rows grouped by owner rank
    std::vector<int> row_owner; // ny
    std::vector<int> row_local; // ny : index of a row in its owner's list

    inline int z0() const { return zlo[rank]; }
    inline int nzl() const { return zlo[rank+1] - zlo[rank]; }
    inline int nzl( int r ) const { return zlo[r+1] - zlo[r]; }
    inline int nyl() const { return row_first[rank+1] - row_first[rank]; }
    inline int nyl( int r ) const { return row_first[r+1] - row_first[r]; }
    inline const int* rows() const { return rows_all.data() + row_first[rank]; }
    inline const int* rows( int r ) const { return rows_all.data() + row_first[r]; }
    inline int z_owner( int z ) const { int r = 0; while( z >= zlo[r+1] ) ++r; return r; }
  };

  inline void pppm_make_decomposition( PPPMDecomposition& d, bool distributed, int nprocs, int rank, int nx, int ny, int nz )
  {
    d = PPPMDecomposition{};
    d.distributed = distributed;
    d.nprocs = distributed ? nprocs : 1;
    d.rank = distributed ? rank : 0;
    const int P = d.nprocs;
    d.zlo.resize( P+1 );
    for( int r = 0 ; r <= P ; r++ ) d.zlo[r] = int( ( int64_t(r) * nz ) / P );
    // row groups {0}, {y, ny-y}, {ny/2} if ny even : group g holds rows g and ny-g
    const int ngroups = ny/2 + 1;
    d.row_first.resize( P+1 );
    d.row_owner.assign( ny , 0 );
    d.row_local.assign( ny , 0 );
    d.rows_all.clear();
    for( int r = 0 ; r < P ; r++ )
    {
      d.row_first[r] = d.rows_all.size();
      const int g0 = int( ( int64_t(r) * ngroups ) / P ), g1 = int( ( int64_t(r+1) * ngroups ) / P );
      for( int g = g0 ; g < g1 ; g++ )
      {
        const int ys[2] = { g , ( ny - g ) % ny };
        const int n = ( ys[1] == ys[0] ) ? 1 : 2;
        for( int i = 0 ; i < n ; i++ )
        {
          d.row_owner[ ys[i] ] = r;
          d.row_local[ ys[i] ] = d.rows_all.size() - d.row_first[r];
          d.rows_all.push_back( ys[i] );
        }
      }
    }
    d.row_first[P] = d.rows_all.size();
  }

  struct alignas(onika::memory::DEFAULT_ALIGNMENT) PPPMParameters
  {
    // user settings
    double accuracy_relative = 0.0;
    double g_ewald_user = 0.0;          // 0 = automatic
    double radius = 0.0;
    long order = 5;
    long mesh_user[3] = { 0, 0, 0 };    // 0 = automatic
    bool diff_ad = false;               // analytic differentiation (ad), otherwise ik
    double slab_user = 0.0;             // z extension factor of the slab correction (EW3DC), 0 = no slab correction
    bool slab_auto = false;             // slab correction, extension factor computed from accuracy and g_ewald
    bool mesh_distributed_user = false; // distributed mesh in use (several ranks, mesh_decomposition not replicated)
    double qsum = 0.0;                  // total charge
    double sum_q2 = 0.0;                // sum of squared charges

    // derived, see pppm_init_parameters
    double g_ewald = 0.0;
    int nx = 0, ny = 0, nz = 0;
    Mat3d cell = { 0.,0.,0., 0.,0.,0., 0.,0.,0. }; // cell matrix H (columns = cell vectors) the influence function was built for
    double slab_scale = 1.0;            // z extension factor of the cell in use (1 = no slab correction)
    double volume = 0.0;                // volume of the cell, extended along z with the slab correction
    double estimated_accuracy = 0.0;    // absolute rms force error, eV/ang

    double weight_poly[pppm_constants::MAX_ORDER][pppm_constants::MAX_ORDER] = {}; // [power][mesh point] : charge assignment weights
    double image_sum_poly[pppm_constants::MAX_ORDER] = {}; // [power] : denominator of the influence function
    double self_force[6] = {};          // diff ad : 2 harmonics per direction

    // diff ad only, per local k point (replicated : whole mesh, x fastest ; distributed : local rows, see
    // PPPMDecomposition) : influence function and k vectors. With diff ik, coulombic_pppm computes them
    // itself, on the GPU when there is one (PPPMInfluenceFunc).
    onika::memory::CudaMMVector<double> influence;
    onika::memory::CudaMMVector<double> kvec_x, kvec_y, kvec_z;

    PPPMDecomposition dec;
    onika::memory::CudaMMVector<int> krow_partner; // distributed : local row of -y for each local row
    onika::memory::CudaMMVector<int> krows;        // distributed : global y of each local row

    inline size_t mesh_size() const { return size_t(nx) * size_t(ny) * size_t(nz); }
    inline size_t nk_local() const { return dec.distributed ? size_t(dec.nyl()) * nx * nz : mesh_size(); }
    inline bool slab() const { return slab_auto || slab_user > 0.0; }
  };

  // trivially copyable view of PPPMParameters, suitable for the particle <-> mesh functors
  struct ReadOnlyPPPMParameters
  {
    int order = 5;
    int nx = 0, ny = 0, nz = 0;
    double g_ewald = 0.0;
    double qsum = 0.0;
    double volume = 0.0;
    double inv_mesh_volume = 0.0;              // number of mesh points / volume
    Vec3d origin = {0.,0.,0.};                 // lower corner of the domain, grid space
    Vec3d mesh_per_length = {0.,0.,0.};        // mesh points per grid space length unit
    double weight_poly[pppm_constants::MAX_ORDER][pppm_constants::MAX_ORDER] = {};
    // ad differentiation (orthogonal cell)
    bool diff_ad = false;
    Vec3d mesh_per_real_length = {0.,0.,0.};   // mesh points per real length unit
    double self_force[6] = {};
    // slab correction (EW3DC)
    bool slab = false;
    double slab_z_scale = 1.0;                 // real z / grid space z
    double slab_height = 0.0;                  // extended height of the cell
    double dipole = 0.0;                       // sum of q.z over all particles
    double dipole_z2 = 0.0;                    // sum of q.z^2
    // mesh read/written by the particle functors : whole periodic mesh, or a local brick holding the stencils of the
    // local particles (distributed mesh). In each direction, the brick either covers the whole periodic mesh
    // (wrap, indices wrapped into [0,n)) or a range of unwrapped mesh indices [brick_x0, brick_x0+brick_nx), brick_nx < nx.
    int brick_nx = 0, brick_ny = 0, brick_nz = 0;
    int brick_x0 = 0, brick_y0 = 0, brick_z0 = 0;
    bool wrap_x = true, wrap_y = true, wrap_z = true;

    // a brick dimension equal to the mesh size is a whole wrapped direction (lo must then be 0)
    inline void set_brick( const int lo[3], const int dims[3] )
    {
      brick_x0 = lo[0]; brick_y0 = lo[1]; brick_z0 = lo[2];
      brick_nx = dims[0]; brick_ny = dims[1]; brick_nz = dims[2];
      wrap_x = ( brick_nx == nx );
      wrap_y = ( brick_ny == ny );
      wrap_z = ( brick_nz == nz );
    }

    ReadOnlyPPPMParameters() = default;
    inline ReadOnlyPPPMParameters( const PPPMParameters& p, const Vec3d& bounds_min, const Vec3d& bounds_size )
      : order( p.order ), nx( p.nx ), ny( p.ny ), nz( p.nz )
      , g_ewald( p.g_ewald ), qsum( p.qsum ), volume( p.volume )
      , inv_mesh_volume( double(p.mesh_size()) / p.volume )
      , origin( bounds_min )
      , mesh_per_length( Vec3d{ p.nx / bounds_size.x , p.ny / bounds_size.y , p.nz / ( bounds_size.z * p.slab_scale ) } )
      , diff_ad( p.diff_ad ), slab( p.slab() )
      , brick_nx( p.nx ), brick_ny( p.ny ), brick_nz( p.nz )
    {
      for( int l = 0 ; l < pppm_constants::MAX_ORDER ; l++ )
        for( int i = 0 ; i < pppm_constants::MAX_ORDER ; i++ ) weight_poly[l][i] = p.weight_poly[l][i];
      if( diff_ad )
      {
        // with the slab correction, the mesh covers the extended height
        mesh_per_real_length = Vec3d{ p.nx / p.cell.m11 , p.ny / p.cell.m22 , p.nz / ( p.cell.m33 * p.slab_scale ) };
        for( int i = 0 ; i < 6 ; i++ ) self_force[i] = p.self_force[i];
      }
      if( slab )
      {
        slab_z_scale = p.cell.m33 / bounds_size.z;
        slab_height = restricted_cell( p.cell ).lz * p.slab_scale;
      }
    }
  };

}
}

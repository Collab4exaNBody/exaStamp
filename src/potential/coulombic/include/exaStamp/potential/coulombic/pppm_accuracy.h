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

// PPPM : rms force error estimates, and the choice of the mesh and of g_ewald from the requested accuracy.
// Lengths in ang, q2 in eV.ang, errors in eV/ang.
// Error of the mesh part : Hockney and Eastwood (general), Deserno and Holm, J. Chem. Phys. 109, 7694, 1998 (ik differentiation).
// Error of the real space part : Kolafa and Perram, Mol. Simul. 9, 351, 1992.

#include <exaStamp/potential/coulombic/pppm.h>

namespace exaStamp
{
inline namespace coulombic_ewald
{
  using namespace exanb;

  // (sin(x)/x)^n : Fourier transform of the charge assignment function
  ONIKA_HOST_DEVICE_FUNC inline double pppm_sinc_power( double x, int n )
  {
    if( x == 0.0 ) return 1.0;
    double base = sin(x) / x;
    double result = 1.0;
    while( n > 0 )
    {
      if( n % 2 == 1 ) result *= base;
      base *= base;
      n /= 2;
    }
    return result;
  }

  // mesh index i in [0,n) -> index of the wave vector in [-n/2,n/2]
  ONIKA_HOST_DEVICE_FUNC inline int pppm_wave_index( int i, int n ) { return i - n * ( 2*i / n ); }

  // number of mesh points n[i] per unit of the fractional coordinates -> bounds along the cell directions of a skewed cell
  inline Vec3d pppm_skewed_bounds( const RestrictedCell& c, const Vec3d& n )
  {
    return Vec3d{ c.lx*n.x
                , std::fabs(c.xy)*n.x + c.ly*n.y
                , std::fabs(c.xz)*n.x + std::fabs(c.yz)*n.y + c.lz*n.z };
  }

  // mesh points per ang along x,y,z in a skewed cell (transposed inverse of the cell matrix applied to the mesh size)
  inline Vec3d pppm_skewed_density( const RestrictedCell& c, const Vec3d& n, double slab_scale )
  {
    Vec3d d = { n.x / c.lx
              , n.y / c.ly - n.x * c.xy / ( c.lx*c.ly )
              , n.z / c.lz - n.y * c.yz / ( c.ly*c.lz ) + n.x * ( c.yz*c.xy - c.ly*c.xz ) / ( c.lx*c.ly*c.lz ) };
    d.z /= slab_scale;
    return d;
  }

  // smallest mesh size >= n that the FFTs handle well : product of powers of 2, 3 and 5
  inline int pppm_fft_size( int n )
  {
    for( ; ; n++ )
    {
      int r = n;
      for( const int f : { 2 , 3 , 5 } ) while( r % f == 0 ) r /= f;
      if( r == 1 ) return n;
    }
  }

  struct PPPMAccuracy
  {
    RestrictedCell cell;
    double slab_scale = 1.0;
    int order = 5;
    bool diff_ad = false;
    double radius = 0.0;
    double q2 = 0.0;           // sum of q^2 x Coulomb constant
    double natoms = 1.0;
    double g_ewald = 0.0;
    int mesh[3] = { 0, 0, 0 };
    Vec3d spacing = { 0.0 , 0.0 , 0.0 };

    inline Vec3d lengths() const { return Vec3d{ cell.lx , cell.ly , cell.lz * slab_scale }; }

    // one direction of the mesh, for the images m = -2..2 of each wave vector : k^2, exp(-k^2/(4g^2)) and transform of
    // the charge assignment function to the power 2
    struct Image { double k2, screening, weight; };
    static constexpr int IMAGES = 5;
    inline std::vector<Image> images( int n, double length ) const
    {
      const double dk = 2.0*M_PI / length;
      std::vector<Image> t( size_t(n) * IMAGES );
      for( int i = 0 ; i < n ; i++ )
        for( int m = 0 ; m < IMAGES ; m++ )
        {
          const double k = dk * ( pppm_wave_index(i,n) + n*(m-2) );
          t[ size_t(i)*IMAGES + m ] = Image{ k*k , std::exp( -0.25*(k/g_ewald)*(k/g_ewald) ) , pppm_sinc_power( 0.5*k*length/n , 2*order ) };
        }
      return t;
    }

    // Hockney and Eastwood's functional Q for the optimal influence function with ad differentiation (orthogonal cell).
    // Each term is a difference of nearly equal sums, and g_ewald is derived from finite differences of the total : the
    // terms are added in a fixed order, so that all processes get the same g_ewald with any number of threads.
    inline double influence_error() const
    {
      static constexpr double FOUR_PI = 4.0*M_PI;
      const Vec3d len = lengths();
      const std::vector<Image> tx = images( mesh[0] , len.x ), ty = images( mesh[1] , len.y ), tz = images( mesh[2] , len.z );
      const int nx = mesh[0], ny = mesh[1], nz = mesh[2];
      std::vector<double> terms( size_t(nx)*ny*nz , 0.0 );
#     pragma omp parallel for collapse(2) schedule(static)
      for( int iz = 0 ; iz < nz ; iz++ )
        for( int iy = 0 ; iy < ny ; iy++ )
          for( int ix = 0 ; ix < nx ; ix++ )
          {
            if( ix == 0 && iy == 0 && iz == 0 ) continue;
            double field2 = 0.0, cross = 0.0, weights = 0.0, weights_k2 = 0.0;
            for( int mx = 0 ; mx < IMAGES ; mx++ )
              for( int my = 0 ; my < IMAGES ; my++ )
                for( int mz = 0 ; mz < IMAGES ; mz++ )
                {
                  const Image& a = tx[ size_t(ix)*IMAGES + mx ];
                  const Image& b = ty[ size_t(iy)*IMAGES + my ];
                  const Image& c = tz[ size_t(iz)*IMAGES + mz ];
                  const double k2 = a.k2 + b.k2 + c.k2;
                  const double screening = a.screening * b.screening * c.screening;
                  const double weight = a.weight * b.weight * c.weight;
                  field2     += screening*screening / k2 * FOUR_PI*FOUR_PI;
                  cross      += screening * weight * FOUR_PI;
                  weights    += weight;
                  weights_k2 += k2 * weight;
                }
            terms[ ( size_t(iz)*ny + iy ) * nx + ix ] = field2 - cross*cross / ( weights * weights_k2 );
          }
      double total = 0.0;
      for( const double t : terms ) total += t;
      return total;
    }

    // ik differentiation, one direction : expansion of the error in powers of h.g_ewald, coefficients of Deserno and Holm
    inline double mesh_error_ik( double h, double length ) const
    {
      static constexpr double SERIES[pppm_constants::MAX_ORDER+1][pppm_constants::MAX_ORDER] = {
        { 0 },
        { 2.0/3.0 },
        { 1.0/50.0, 5.0/294.0 },
        { 1.0/588.0, 7.0/1440.0, 21.0/3872.0 },
        { 1.0/4320.0, 3.0/1936.0, 7601.0/2271360.0, 143.0/28800.0 },
        { 1.0/23232.0, 7601.0/13628160.0, 143.0/69120.0, 517231.0/106536960.0, 106640677.0/11737571328.0 },
        { 691.0/68140800.0, 13.0/57600.0, 47021.0/35512320.0, 9694607.0/2095994880.0, 733191589.0/59609088000.0, 326190917.0/11700633600.0 },
        { 1.0/345600.0, 3617.0/35512320.0, 745739.0/838397952.0, 56399353.0/12773376000.0, 25091609.0/1560084480.0, 1755948832039.0/36229939200000.0, 4887769399.0/37838389248.0 } };
      const double hg = h * g_ewald;
      double sum = 0.0;
      for( int m = 0 ; m < order ; m++ ) sum += SERIES[order][m] * std::pow( hg , 2.0*m );
      return q2 * std::pow( hg , double(order) ) * std::sqrt( g_ewald*length*std::sqrt(2.0*M_PI)*sum/natoms ) / (length*length);
    }

    inline double mesh_error() const
    {
      const Vec3d len = lengths();
      if( diff_ad ) return std::sqrt( influence_error()/natoms ) * q2 / ( len.x*len.y*len.z );
      const Vec3d e = { mesh_error_ik( spacing.x , len.x ) , mesh_error_ik( spacing.y , len.y ) , mesh_error_ik( spacing.z , len.z ) };
      return std::sqrt( norm2(e) / 3.0 );
    }

    inline double pair_error() const
    {
      return 2.0*q2*std::exp( -g_ewald*g_ewald*radius*radius ) / std::sqrt( natoms*radius*cell.lx*cell.ly*cell.lz );
    }

    inline double total_error() const
    {
      const double m = mesh_error(), p = pair_error();
      return std::sqrt( m*m + p*p );
    }

    // first value of g_ewald : real space error equal to the accuracy, as in ewald_init_parameters
    inline void guess_g_ewald( double accuracy )
    {
      const double x = accuracy * std::sqrt( natoms*radius*cell.lx*cell.ly*cell.lz ) / (2.0*q2);
      g_ewald = ( x < 1.0 ) ? std::sqrt( -std::log(x) ) / radius : ( 1.35 - 0.15*std::log(accuracy) ) / radius;
    }

    // g_ewald such that the real space and mesh errors are equal, at constant mesh (Newton iterations, numerical derivative).
    // returns false if not converged
    inline bool balance_g_ewald()
    {
      static constexpr double DG = 1.0e-6;
      auto difference = [this]( double g ) { g_ewald = g; return pair_error() - mesh_error(); };
      double g = g_ewald;
      for( int step = 0 ; step < pppm_constants::MAX_ITERATIONS ; step++ )
      {
        const double d = difference( g );
        const double slope = ( difference( g + DG ) - d ) / DG;
        if( slope == 0.0 || std::isnan( slope ) ) break;
        double dg = d / slope;
        while( g - dg <= 0.0 ) dg *= 0.5;   // g_ewald stays positive
        g -= dg;
        if( std::fabs( difference( g ) ) < pppm_constants::TOLERANCE ) return true;   // g_ewald = g
      }
      g_ewald = g;
      return false;
    }

    // mesh size, user_mesh if its 3 values are set, else from the accuracy. Then the mesh spacing.
    inline void choose_mesh( const long user_mesh[3], bool triclinic, double accuracy )
    {
      const Vec3d len = lengths();
      const double length[3] = { len.x , len.y , len.z };
      if( user_mesh[0] > 0 && user_mesh[1] > 0 && user_mesh[2] > 0 )
      {
        for( int d = 0 ; d < 3 ; d++ ) mesh[d] = user_mesh[d];
      }
      else if( diff_ad )
      {
        // same spacing in the 3 directions, reduced by 5 % until the error is small enough
        double h = 4.0 / g_ewald;
        for( int step = 1 ; ; step++ )
        {
          for( int d = 0 ; d < 3 ; d++ ) mesh[d] = std::max( 2 , static_cast<int>( length[d]/h ) );
          if( mesh_error() <= accuracy ) break;
          if( step > 500 ) ::onika::fatal_error() << "PPPM : no mesh found for this accuracy" << std::endl;
          h *= 0.95;
        }
      }
      else
      {
        for( int d = 0 ; d < 3 ; d++ ) mesh[d] = mesh_size_ik( length[d] , accuracy );
        if( triclinic )
        {
          const Vec3d n = pppm_skewed_bounds( cell , Vec3d{ mesh[0]/cell.lx , mesh[1]/cell.ly , mesh[2]/cell.lz } );
          mesh[0] = static_cast<int>( n.x ) + 1;
          mesh[1] = static_cast<int>( n.y ) + 1;
          mesh[2] = static_cast<int>( n.z ) + 1;
        }
      }

      for( int d = 0 ; d < 3 ; d++ )
      {
        mesh[d] = pppm_fft_size( mesh[d] );
        if( mesh[d] >= pppm_constants::MAX_MESH ) ::onika::fatal_error() << "PPPM mesh is too large : "<<mesh[d]<<" points in one direction" << std::endl;
        if( mesh[d] < order ) ::onika::fatal_error() << "PPPM mesh : "<<mesh[d]<<" points in one direction, at least order="<<order<<" needed" << std::endl;
      }

      if( triclinic )
      {
        const Vec3d density = pppm_skewed_density( cell , Vec3d{ double(mesh[0]) , double(mesh[1]) , double(mesh[2]) } , slab_scale );
        spacing = Vec3d{ 1.0/density.x , 1.0/density.y , 1.0/density.z };
      }
      else spacing = Vec3d{ len.x/mesh[0] , len.y/mesh[1] , len.z/mesh[2] };
    }

    // ik differentiation, one direction : mesh points for an error below accuracy, starting from a spacing 1/g_ewald.
    // One point more than the first mesh that is accurate enough.
    inline int mesh_size_ik( double length, double accuracy ) const
    {
      double h = 1.0 / g_ewald;
      int n = static_cast<int>( length/h ) + 1;
      if( mesh_error_ik( h , length ) <= accuracy ) return n;
      bool accurate = false;
      while( ! accurate )
      {
        accurate = ( mesh_error_ik( h , length ) <= accuracy );
        ++ n;
        h = length / n;
      }
      return n;
    }
  };

  // slab correction : z extension factor of the cell such that the interaction between periodic images of the slab is
  // below force_tolerance, for the longest lateral wave (first length) and for the screened charges (second one)
  inline double pppm_auto_slab_scale( double force_tolerance, double g_ewald, const RestrictedCell& c )
  {
    if( g_ewald <= 0.0 ) ::onika::fatal_error() << "PPPM slab_auto requires a positive g_ewald" << std::endl;
    if( !( force_tolerance > 0.0 && force_tolerance < 1.0 ) ) ::onika::fatal_error() << "PPPM slab_auto requires accuracy_relative between 0 and 1" << std::endl;
    const double decades = std::log( 1.0 / force_tolerance );
    const double vacuum = std::max( std::max( c.lx , c.ly ) * decades / (2.0*M_PI) , std::sqrt( decades ) / g_ewald );
    return ( c.lz + vacuum ) / c.lz;
  }

}
}

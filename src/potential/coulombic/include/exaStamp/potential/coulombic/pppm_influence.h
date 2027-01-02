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

// PPPM : charge assignment polynomials, influence function (Hockney and Eastwood, Computer Simulation Using Particles) and
// self force coefficients, computed from the mesh and g_ewald of PPPMParameters.

#include <exaStamp/potential/coulombic/pppm.h>
#include <exaStamp/potential/coulombic/pppm_accuracy.h>

namespace exaStamp
{
inline namespace coulombic_ewald
{
  using namespace exanb;

  // The assignment function of order P is a unit box convolved P-1 times with itself : W_{P+1}(x) = int W_P(x+u) du, u in
  // [-1/2,1/2]. It has P pieces, each a polynomial in t in [-1/2,1/2], coefficients of t^l in weight_poly[l][piece].
  // The integral for piece i covers the end of piece i-1 and the start of piece i of the previous order.
  inline void pppm_init_weight_polynomials( PPPMParameters& p )
  {
    using Pieces = std::vector< std::vector<double> >;   // [piece][power]
    Pieces w = { { 1.0 } };
    for( int order = 1 ; order < p.order ; order++ )
    {
      Pieces next( order+1 , std::vector<double>( order+1 , 0.0 ) );
      auto coef = [&w,order]( int piece , int l ) { return ( piece >= 0 && piece < order ) ? w[piece][l] : 0.0; };
      for( int i = 0 ; i <= order ; i++ )
      {
        double half_power = 0.5;   // (1/2)^(l+1)
        double sign = 1.0;         // (-1)^l
        for( int l = 0 ; l < order ; l++ )
        {
          const double left = coef(i-1,l) , right = coef(i,l);
          next[i][l+1] = ( right - left ) / (l+1);
          next[i][0] += half_power * ( left + sign * right ) / (l+1);
          half_power *= 0.5;
          sign = -sign;
        }
      }
      w = std::move( next );
    }
    for( int i = 0 ; i < p.order ; i++ )
      for( int l = 0 ; l < p.order ; l++ ) p.weight_poly[l][i] = w[i][l];
  }

  // Sum over all the images of the squared transform of the assignment function : sum_m sinc^2P( x + pi.m ) = s^P S_P(x),
  // with s = sin^2(x) and S_P(x) = sum_m 1/(x+pi.m)^2P. From S_1 = 1/s and S_{P+1} = S_P'' / ( 2P (2P+1) ), and
  //   (s^-n)'' = n (4n+2) s^-(n+1) - 4 n^2 s^-n ,
  // s^P S_P is a polynomial of degree P-1 in s, coefficients in image_sum_poly.
  inline void pppm_init_image_sum_polynomial( PPPMParameters& p )
  {
    std::vector<double> c = { 1.0 };
    for( int P = 1 ; P < p.order ; P++ )
    {
      std::vector<double> next( P+1 , 0.0 );
      for( int l = 0 ; l < P ; l++ )
      {
        const double n = P - l;    // c[l] multiplies s^-n in S_P
        next[l]   += c[l] * n * ( 4.0*n + 2.0 );
        next[l+1] -= c[l] * 4.0*n*n;
      }
      for( double & x : next ) x /= 2.0*P * ( 2.0*P + 1.0 );
      c = std::move( next );
    }
    for( int l = 0 ; l < p.order ; l++ ) p.image_sum_poly[l] = c[l];
  }

  // product over x,y,z of the image sums, squared. s = sin^2( pi.k/n ) in each direction
  ONIKA_HOST_DEVICE_FUNC inline double pppm_image_sum2( const double* poly, int order, const Vec3d& s )
  {
    double x = 0.0, y = 0.0, z = 0.0;
    for( int l = order-1 ; l >= 0 ; l-- )
    {
      x = poly[l] + x * s.x;
      y = poly[l] + y * s.y;
      z = poly[l] + z * s.z;
    }
    const double product = x*y*z;
    return product * product;
  }

  // H^-T . v : wave vector in the actual frame, for a wave vector v in fractional coordinates
  ONIKA_HOST_DEVICE_FUNC inline Vec3d pppm_reciprocal( const Mat3d& Hinv, double v0, double v1, double v2 )
  {
    return Vec3d{ Hinv.m11*v0 + Hinv.m21*v1 + Hinv.m31*v2 ,
                  Hinv.m12*v0 + Hinv.m22*v1 + Hinv.m32*v2 ,
                  Hinv.m13*v0 + Hinv.m23*v1 + Hinv.m33*v2 };
  }

  // calls f(n, ix, iy, iz) for each local k point : n local index, ix,iy,iz global mesh indices
  template<class FuncT>
  inline void pppm_for_local_kpoints( const PPPMParameters& p, const FuncT& f )
  {
    const int nx = p.nx, ny = p.ny, nz = p.nz;
    if( ! p.dec.distributed )
    {
#     pragma omp parallel for schedule(static)
      for( int iz = 0 ; iz < nz ; iz++ )
        for( int iy = 0 ; iy < ny ; iy++ )
          for( int ix = 0 ; ix < nx ; ix++ ) f( ( size_t(iz)*ny + iy ) * nx + ix , ix , iy , iz );
    }
    else
    {
      const int nyl = p.dec.nyl();
      const int* rows = p.dec.rows();
#     pragma omp parallel for schedule(static)
      for( int li = 0 ; li < nyl ; li++ )
        for( int ix = 0 ; ix < nx ; ix++ )
          for( int iz = 0 ; iz < nz ; iz++ ) f( ( size_t(li)*nx + ix ) * nz + iz , ix , rows[li] , iz );
    }
  }

  // influence function, k vectors and self force coefficients, ad differentiation (orthogonal cell only)
  inline void pppm_update_influence_ad( PPPMParameters& p, const RestrictedCell& c, MPI_Comm comm )
  {
    // everything but 4.pi/k^2 and the image sums is a product of 3 functions of one mesh index
    struct Direction
    {
      double k;            // wave vector
      double sin2;         // sin^2( pi.k/n )
      double screening;    // exp( -k^2/(4g^2) )
      double weight2;      // transform of the assignment function, squared
      double overlap[3];   // sum over the images m of w(m).w(m+j), j = 0,1,2 , w = transform of the assignment function
    };
    auto direction = [&p]( int n , double length )
    {
      static constexpr int IMAGES = 5;    // m = -2..2
      std::vector<Direction> t( n );
      for( int i = 0 ; i < n ; i++ )
      {
        const int wave = pppm_wave_index( i , n );
        Direction & d = t[i];
        d.k = 2.0*M_PI / length * wave;
        d.sin2 = std::pow( std::sin( 0.5*d.k*length/n ) , 2 );
        d.screening = std::exp( -0.25 * (d.k/p.g_ewald) * (d.k/p.g_ewald) );
        d.weight2 = pppm_sinc_power( 0.5*d.k*length/n , 2*p.order );
        double w[IMAGES+2];
        for( int m = 0 ; m < IMAGES+2 ; m++ ) w[m] = pppm_sinc_power( M_PI * ( wave + n*(m-2) ) / n , p.order );
        for( int j = 0 ; j < 3 ; j++ )
        {
          d.overlap[j] = 0.0;
          for( int m = 0 ; m < IMAGES ; m++ ) d.overlap[j] += w[m] * w[m+j];
        }
      }
      return t;
    };
    const Vec3d length = { c.lx , c.ly , c.lz * p.slab_scale };
    const std::vector<Direction> tx = direction( p.nx , length.x ), ty = direction( p.ny , length.y ), tz = direction( p.nz , length.z );

    const size_t nk = p.nk_local();
    p.influence.resize( nk );
    p.kvec_x.resize( nk ); p.kvec_y.resize( nk ); p.kvec_z.resize( nk );
    std::vector<double> terms( 6*nk , 0.0 );   // self force, added in point order afterwards : same result with any number of threads

    pppm_for_local_kpoints( p , [&]( size_t n, int ix, int iy, int iz )
    {
      const Direction & x = tx[ix];
      const Direction & y = ty[iy];
      const Direction & z = tz[iz];
      p.kvec_x[n] = x.k; p.kvec_y[n] = y.k; p.kvec_z[n] = z.k;
      const double k2 = x.k*x.k + y.k*y.k + z.k*z.k;
      if( k2 == 0.0 ) { p.influence[n] = 0.0; return; }
      const double G = 4.0*M_PI / k2 * ( x.screening * y.screening * z.screening ) * ( x.weight2 * y.weight2 * z.weight2 )
                     / pppm_image_sum2( p.image_sum_poly , p.order , Vec3d{ x.sin2 , y.sin2 , z.sin2 } );
      p.influence[n] = G;
      for( int j = 1 ; j <= 2 ; j++ )
      {
        terms[ 6*n     + j-1 ] = G * x.overlap[j] * y.overlap[0] * z.overlap[0];
        terms[ 6*n + 2 + j-1 ] = G * x.overlap[0] * y.overlap[j] * z.overlap[0];
        terms[ 6*n + 4 + j-1 ] = G * x.overlap[0] * y.overlap[0] * z.overlap[j];
      }
    } );

    double sum[6] = { 0., 0., 0., 0., 0., 0. };
    for( size_t n = 0 ; n < nk ; n++ ) for( int i = 0 ; i < 6 ; i++ ) sum[i] += terms[6*n+i];
    if( p.dec.distributed ) MPI_Allreduce( MPI_IN_PLACE , sum , 6 , MPI_DOUBLE , MPI_SUM , comm );

    const double density[3] = { p.nx / length.x , p.ny / length.y , p.nz / length.z };
    for( int d = 0 ; d < 3 ; d++ )
      for( int j = 1 ; j <= 2 ; j++ ) p.self_force[ 2*d + j-1 ] = M_PI / p.volume * density[d] * j * sum[ 2*d + j-1 ];
  }

  // influence function and k vector of one local mesh point, ik differentiation, any cell :
  // G(k) = 4.pi/k^2 . sum_m (k.k_m)/k_m^2 exp(-k_m^2/(4g^2)) W(k_m)^2 / ( sum_m W(k_m)^2 )^2 , k_m = k + images
  struct PPPMInfluenceFunc
  {
    double * __restrict__ influence = nullptr;
    double * __restrict__ kvec_x = nullptr;
    double * __restrict__ kvec_y = nullptr;
    double * __restrict__ kvec_z = nullptr;
    const int * __restrict__ krows = nullptr;  // distributed layout (l*nx+ix)*nz+iz : global y of each local row ; null : (iz*ny+iy)*nx+ix
    Mat3d Hinv;
    double image_sum_poly[pppm_constants::MAX_ORDER] = {};
    double g_ewald = 0.0;
    double slab_scale = 1.0;
    int order = 5;
    int nx = 0, ny = 0, nz = 0;
    int images_x = 0, images_y = 0, images_z = 0;   // images m = -images..images

    PPPMInfluenceFunc() = default;
    inline PPPMInfluenceFunc( const PPPMParameters& p )
      : Hinv( inverse( p.cell ) ), g_ewald( p.g_ewald ), slab_scale( p.slab_scale ), order( p.order ), nx( p.nx ), ny( p.ny ), nz( p.nz )
    {
      for( int l = 0 ; l < pppm_constants::MAX_ORDER ; l++ ) image_sum_poly[l] = p.image_sum_poly[l];
      const double range = p.g_ewald / M_PI * std::pow( -std::log( pppm_constants::IMAGE_SUM_EPSILON ) , 0.25 );
      const Vec3d m = pppm_skewed_bounds( restricted_cell( p.cell ) , Vec3d{ range/nx , range/ny , range/nz } );
      images_x = static_cast<int>( m.x );
      images_y = static_cast<int>( m.y );
      images_z = static_cast<int>( m.z * slab_scale );
    }

    // the cell extended along z by the slab correction has c along z (see pppm_init_parameters)
    ONIKA_HOST_DEVICE_FUNC inline Vec3d wave_vector( int mx, int my, int mz ) const
    {
      Vec3d k = pppm_reciprocal( Hinv , 2.0*M_PI*mx , 2.0*M_PI*my , 2.0*M_PI*mz );
      if( slab_scale != 1.0 ) k.z /= slab_scale;
      return k;
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t n ) const
    {
      int ix, iy, iz;
      if( krows != nullptr ) { iz = n % nz; const int column = n / nz; ix = column % nx; iy = krows[ column / nx ]; }
      else { ix = n % nx; const int row = n / nx; iy = row % ny; iz = row / ny; }
      const int wx = pppm_wave_index( ix , nx );
      const int wy = pppm_wave_index( iy , ny );
      const int wz = pppm_wave_index( iz , nz );

      const Vec3d k = wave_vector( wx , wy , wz );
      kvec_x[n] = k.x; kvec_y[n] = k.y; kvec_z[n] = k.z;
      const double k2 = norm2( k );
      if( k2 == 0.0 ) { influence[n] = 0.0; return; }

      const double sx = sin( M_PI*wx/nx ), sy = sin( M_PI*wy/ny ), sz = sin( M_PI*wz/nz );
      double sum = 0.0;
      for( int mx = -images_x ; mx <= images_x ; mx++ )
      {
        const double weight_x = pppm_sinc_power( M_PI*wx/nx + M_PI*mx , 2*order );
        for( int my = -images_y ; my <= images_y ; my++ )
        {
          const double weight_xy = weight_x * pppm_sinc_power( M_PI*wy/ny + M_PI*my , 2*order );
          for( int mz = -images_z ; mz <= images_z ; mz++ )
          {
            const double weight = weight_xy * pppm_sinc_power( M_PI*wz/nz + M_PI*mz , 2*order );
            const Vec3d km = k + wave_vector( nx*mx , ny*my , nz*mz );
            const double km2 = norm2( km );
            sum += dot( k , km ) / km2 * exp( -0.25 * km2 / (g_ewald*g_ewald) ) * weight;
          }
        }
      }
      influence[n] = pppm_constants::FOUR_PI_ROUNDED / k2 * sum / pppm_image_sum2( image_sum_poly , order , Vec3d{ sx*sx , sy*sy , sz*sz } );
    }
  };

  // contribution of the wave vector k to the virial, relative to its energy : I - 2 ( 1/k^2 + 1/(4g^2) ) k (x) k
  // order xx,yy,zz,xy,xz,yz
  ONIKA_HOST_DEVICE_FUNC inline void pppm_virial_factors( double kx, double ky, double kz, double g_ewald, double f[6] )
  {
    const double k2 = kx*kx + ky*ky + kz*kz;
    if( k2 == 0.0 )
    {
      for( int i = 0 ; i < 6 ; i++ ) f[i] = 0.0;
      return;
    }
    const double a = -2.0 * ( 1.0/k2 + 0.25/(g_ewald*g_ewald) );
    f[0] = 1.0 + a*kx*kx;
    f[1] = 1.0 + a*ky*ky;
    f[2] = 1.0 + a*kz*kz;
    f[3] = a*kx*ky;
    f[4] = a*kx*kz;
    f[5] = a*ky*kz;
  }

  // to be called at init and whenever the cell changes : mesh and g_ewald are kept.
  // ik differentiation : coulombic_pppm computes the influence function itself (PPPMInfluenceFunc)
  inline void pppm_update_cell( PPPMParameters& p, const Mat3d& H, MPI_Comm comm )
  {
    const RestrictedCell c = restricted_cell( H );
    p.cell = H;
    p.volume = c.lx * c.ly * ( c.lz * p.slab_scale );
    if( p.diff_ad )
    {
      if( ! is_diagonal( H ) ) ::onika::fatal_error() << "PPPM : diff ad requires an orthogonal cell" << std::endl;
      pppm_update_influence_ad( p , c , comm );
    }
  }

  // Computes g_ewald, the mesh and the tables from the settings of p : accuracy_relative, g_ewald_user, radius, order,
  // mesh_user, diff_ad, slab_user, slab_auto, qsum, sum_q2 (elementary charges) and mesh_distributed_user.
  // H is the cell matrix (columns = cell vectors)
  inline void pppm_init_parameters( PPPMParameters& p, const Mat3d& H, uint64_t natoms, MPI_Comm comm )
  {
    const bool triclinic = ! is_diagonal( H );
    if( p.order < 2 || p.order > pppm_constants::MAX_ORDER ) ::onika::fatal_error() << "PPPM order must be in [2,"<<pppm_constants::MAX_ORDER<<"], got "<<p.order << std::endl;
    if( p.diff_ad && triclinic ) ::onika::fatal_error() << "PPPM : diff ad requires an orthogonal cell" << std::endl;
    if( p.slab_user != 0.0 && p.slab_user <= 1.0 ) ::onika::fatal_error() << "PPPM : slab extension factor must be > 1, got "<<p.slab_user << std::endl;
    if( p.slab_user > 0.0 && p.slab_auto ) ::onika::fatal_error() << "PPPM : slab and slab_auto are exclusive" << std::endl;
    if( p.slab() && ( H.m13 != 0.0 || H.m23 != 0.0 || H.m31 != 0.0 || H.m32 != 0.0 ) )
    {
      ::onika::fatal_error() << "PPPM : slab correction requires the third cell vector along z and the two others in the xy plane (xz = yz = 0)" << std::endl;
    }

    // accuracy_relative is relative to the force between two unit charges at 1 ang
    const double accuracy = p.accuracy_relative * COULOMB_CONSTANT_EV_ANG;
    const bool auto_g_ewald = ! ( p.g_ewald_user > 0.0 );
    PPPMAccuracy a;
    a.cell = restricted_cell( H );
    a.order = p.order;
    a.diff_ad = p.diff_ad;
    a.radius = p.radius;
    a.q2 = p.sum_q2 * COULOMB_CONSTANT_EV_ANG;
    a.natoms = std::max( natoms , uint64_t(1) );
    a.g_ewald = p.g_ewald_user;
    if( auto_g_ewald )
    {
      if( accuracy <= 0.0 ) ::onika::fatal_error() << "PPPM accuracy_relative must be > 0" << std::endl;
      if( a.q2 == 0.0 ) ::onika::fatal_error() << "PPPM : g_ewald must be given for an uncharged system" << std::endl;
      a.guess_g_ewald( accuracy );
    }

    // slab_auto : the extension factor depends on g_ewald, which depends on the mesh, which depends on the factor
    if( p.slab_auto ) a.slab_scale = pppm_auto_slab_scale( p.accuracy_relative , a.g_ewald , a.cell );
    else if( p.slab_user > 0.0 ) a.slab_scale = p.slab_user;
    for( int step = 0 ; ; step++ )
    {
      if( step > 5 ) ::onika::fatal_error() << "PPPM : could not converge slab_auto" << std::endl;
      a.choose_mesh( p.mesh_user , triclinic , accuracy );
      if( auto_g_ewald && ! a.balance_g_ewald() ) ::onika::fatal_error() << "PPPM : could not compute g_ewald" << std::endl;
      if( ! p.slab_auto ) break;
      const double slab_scale = pppm_auto_slab_scale( p.accuracy_relative , a.g_ewald , a.cell );
      if( std::fabs( slab_scale - a.slab_scale ) <= pppm_constants::TOLERANCE * slab_scale ) break;
      a.slab_scale = slab_scale;
    }
    p.slab_scale = a.slab_scale;
    p.g_ewald = a.g_ewald;
    p.nx = a.mesh[0]; p.ny = a.mesh[1]; p.nz = a.mesh[2];
    p.estimated_accuracy = a.total_error();

    int nprocs = 1, rank = 0;
    MPI_Comm_size( comm , &nprocs );
    MPI_Comm_rank( comm , &rank );
    pppm_make_decomposition( p.dec , p.mesh_distributed_user , nprocs , rank , p.nx , p.ny , p.nz );
    p.krow_partner.clear();
    p.krows.clear();
    if( p.mesh_distributed_user )
    {
      const int nyl = p.dec.nyl();
      p.krows.assign( p.dec.rows() , p.dec.rows() + nyl );
      p.krow_partner.resize( nyl );
      for( int li = 0 ; li < nyl ; li++ ) p.krow_partner[li] = p.dec.row_local[ ( p.ny - p.krows[li] ) % p.ny ];
    }

    pppm_init_weight_polynomials( p );
    pppm_init_image_sum_polynomial( p );
    pppm_update_cell( p , H , comm );
  }

}
}

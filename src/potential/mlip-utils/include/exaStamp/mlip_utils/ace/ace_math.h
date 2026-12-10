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

// Device / host math of the ACE kernels: radial bases (ChebExpCos, ChebPow, SBessel) and inner cutoff, core
// repulsion, embedding functions, uniform cubic splines (spherical harmonics: mlip_ylm.h). Formulas of ML-PACE
// (ace_radial.cpp, ace_abstract_basis.cpp).

#include <exaStamp/mlip_utils/ace/ace_tables.h>
#include <exaStamp/mlip_utils/mlip_ylm.h>

#include <onika/cuda/cuda.h>
#include <cmath>

namespace exaStamp
{
  namespace mlip_ace
  {
    using mlip_utils::lmh;
    using mlip_utils::ylm;
    using mlip_utils::ylm_coefficients;

    // radial base g_k(r), dg_k/dr, k < b.nbase (r < b.rc)
    ONIKA_HOST_DEVICE_FUNC inline void cheb_exp_cos( const AceBond& b, double r, double* g, double* dg )
    {
      const double pi = M_PI;
      const double rc = b.rc;
      const double s = r / rc;
      double fc = 0.5 * ( 1.0 + cos( pi * s ) );
      double dfc = -0.5 * pi * sin( pi * s ) / rc;
      if( b.dcut > 0.0 && r > rc - b.dcut )
      {
        const double ph = pi * ( r - ( rc - b.dcut ) ) / b.dcut;
        const double sw = 0.5 * ( 1.0 + cos( ph ) );
        const double dsw = -0.5 * pi * sin( ph ) / b.dcut;
        dfc = dfc * sw + fc * dsw;
        fc = fc * sw;
      }
      g[0] = fc;
      dg[0] = dfc;
      if( b.nbase == 1 ) return;
      const double lam = b.lambda;
      const double e = exp( -lam * ( s - 1.0 ) );
      const double den = expm1( lam );
      const double x = 1.0 - 2.0 * ( e - 1.0 ) / den;
      const double dx = 2.0 * lam * e / ( den * rc );
      double t0 = 1.0, t1 = x, d0 = 0.0, d1 = dx;
      for(int k=1;k<b.nbase;k++)
      {
        if( k > 1 )
        {
          const double t2 = 2.0 * x * t1 - t0;
          const double d2 = 2.0 * ( dx * t1 + x * d1 ) - d0;
          t0 = t1; t1 = t2; d0 = d1; d1 = d2;
        }
        const double v = 0.5 * ( 1.0 - t1 ), dv = -0.5 * d1;
        g[k] = v * fc;
        dg[k] = dv * fc + v * dfc;
      }
    }

    // polynomial cutoff, 1 below r_in - delta_in, 0 above r_in
    ONIKA_HOST_DEVICE_FUNC inline void cutoff_poly( double r, double r_in, double delta_in, double& fc, double& dfc )
    {
      if( r <= r_in - delta_in ) { fc = 1.0; dfc = 0.0; }
      else if( r >= r_in ) { fc = 0.0; dfc = 0.0; }
      else
      {
        const double x = 1.0 - 2.0 * ( 1.0 + ( r - r_in ) / delta_in );
        const double x2 = x * x, x3 = x2 * x, x4 = x2 * x2, x5 = x4 * x;
        fc = 0.5 + 7.5 / 2.0 * ( x / 4.0 - x3 / 6.0 + x5 / 20.0 );
        dfc = -7.5 / delta_in * ( 0.25 - x2 / 2.0 + x4 / 4.0 );
      }
    }

    // ChebPow: g_k = (1 - T_{k+1}(x)) / 2, x = 1 - 2 (1 - r/rc)^lambda
    ONIKA_HOST_DEVICE_FUNC inline void cheb_pow( const AceBond& b, double r, double* g, double* dg )
    {
      double y = 1.0 - r / b.rc;
      double dy = pow( y , b.lambda - 1.0 );
      y = dy * y;
      dy = -b.lambda / b.rc * dy;
      const double x = 2.0 * ( 1.0 - y ) - 1.0, dx = -2.0 * dy, twox = 2.0 * x;
      double t0 = 1.0, t1 = x, u0 = 1.0, u1 = twox;   // T_m, U_m (dT_m / dx = m U_{m-1})
      for(int n=1;n<=b.nbase;n++)
      {
        // here t1 = T_n, u0 = U_{n-1}
        g[n-1] = 0.5 - 0.5 * t1;
        dg[n-1] = -0.5 * ( n * u0 ) * dx;
        const double t2 = twox * t1 - t0, u2 = twox * u1 - u0;
        t0 = t1; t1 = t2; u0 = u1; u1 = u2;
      }
    }

    ONIKA_HOST_DEVICE_FUNC inline double ace_sinc( double x ) { return x != 0.0 ? sin( x ) / x : 1.0; }
    ONIKA_HOST_DEVICE_FUNC inline double ace_dsinc( double x ) { return x != 0.0 ? ( cos( x ) * x - sin( x ) ) / ( x * x ) : 0.0; }
    ONIKA_HOST_DEVICE_FUNC inline void sbessel_aux( double x, double rc, int n, double& f, double& df )
    {
      const double pi = M_PI;
      const double n1 = n + 1, n2 = n + 2;
      const double s = ( n % 2 == 0 ? 1.0 : -1.0 ) * sqrt( 2.0 ) * pi / pow( rc , 1.5 ) * n1 * n2 / sqrt( n1 * n1 + n2 * n2 );
      f = s * ( ace_sinc( x * n1 * pi / rc ) + ace_sinc( x * n2 * pi / rc ) );
      df = s * ( ace_dsinc( x * n1 * pi / rc ) * n1 * pi / rc + ace_dsinc( x * n2 * pi / rc ) * n2 * pi / rc );
    }

    // simplified spherical Bessel functions (orthogonalised recursion)
    ONIKA_HOST_DEVICE_FUNC inline void sbessel( const AceBond& b, double r, double* g, double* dg )
    {
      double f, df;
      sbessel_aux( r, b.rc, 0, f, df );
      g[0] = f; dg[0] = df;
      double d_prev = 1.0;
      for(int n=1;n<b.nbase;n++)
      {
        const double nn = n, n2 = n + 2, n1 = n + 1;
        const double en = ( nn * nn ) * ( n2 * n2 ) / ( 4.0 * ( n1 * n1 * n1 * n1 ) + 1.0 );
        const double dn = 1.0 - en / d_prev;
        sbessel_aux( r, b.rc, n, f, df );
        const double a = 1.0 / sqrt( dn ), c = sqrt( en / d_prev );
        g[n] = a * ( f + c * g[n-1] );
        dg[n] = a * ( df + c * dg[n-1] );
        d_prev = dn;
      }
    }

    // radial base g_k(r), dg_k/dr, k < b.nbase (r < b.rc), inner cutoff included
    ONIKA_HOST_DEVICE_FUNC inline void radial_base( const AceBond& b, double r, double* g, double* dg )
    {
      if( b.inner && r <= b.rc_in - b.dc_in )
      {
        for(int k=0;k<b.nbase;k++) { g[k] = 0.0; dg[k] = 0.0; }
        return;
      }
      if( b.radkind == kRadChebPow ) cheb_pow( b, r, g, dg );
      else if( b.radkind == kRadSBessel ) sbessel( b, r, g, dg );
      else cheb_exp_cos( b, r, g, dg );
      if( b.inner && ( b.rc_in > 0.0 || b.dc_in > 0.0 ) )
      {
        double fc, dfc;
        cutoff_poly( r, b.rc_in, b.dc_in, fc, dfc );
        fc = 1.0 - fc;
        dfc = -dfc;
        for(int k=0;k<b.nbase;k++) { const double v = g[k] * fc; dg[k] = dg[k] * fc + g[k] * dfc; g[k] = v; }
      }
    }

    // core repulsion cr(r) = prehc exp(-lambdahc r^2) / r times the cosine envelope (and the distance inner cutoff)
    ONIKA_HOST_DEVICE_FUNC inline void core_repulsion( const AceBond& b, double r, double& cr, double& dcr )
    {
      const double pi = M_PI;
      const double pre = fabs( b.prehc ), lam = fabs( b.lambdahc );
      const double r2 = r * r, lr2 = lam * r2;
      if( lr2 < 50.0 )
      {
        const double y = exp( -lr2 );
        cr = pre * y / r;
        dcr = -pre * y * ( 2.0 * lr2 + 1.0 ) / r2;
        const double x0 = r / b.rc;
        const double env = 0.5 * ( 1.0 + cos( pi * x0 ) );
        const double denv = -0.5 * sin( pi * x0 ) * pi / b.rc;
        dcr = cr * denv + dcr * env;
        cr = cr * env;
      }
      else { cr = 0.0; dcr = 0.0; }
      if( b.inner )
      {
        double fc, dfc;
        cutoff_poly( r, b.rc_in, b.dc_in, fc, dfc );
        const double v = cr * fc;
        dcr = dcr * fc + cr * dfc;
        cr = v;
      }
    }

    // embedding F(rho), dF/drho (without the weight)
    ONIKA_HOST_DEVICE_FUNC inline void embedding( int kind, double rho, double m, double& F, double& DF )
    {
      if( kind == kEmbFinnisSinclairShiftedScaled )
      {
        if( fabs( m - 1.0 ) < 1e-10 ) { F = rho; DF = 1.0; return; }
        const double a = fabs( rho );
        const double exprho = exp( -a );
        const double nx = 1.0 / m;
        const double xoff = pow( nx , nx / ( 1.0 - nx ) ) * exprho;
        const double yoff = pow( nx , 1.0 / ( 1.0 - nx ) ) * exprho;
        const double sgn = rho < 0.0 ? -1.0 : 1.0;
        F = sgn * ( pow( xoff + a , m ) - yoff );
        DF = yoff + m * ( -xoff + 1.0 ) * pow( xoff + a , m - 1.0 );
        return;
      }
      if( m == 1.0 ) { F = rho; DF = 1.0; return; }   // linear (FinnisSinclair with m = 1 is the identity to round-off)
      const double w = 1.e6, eps = 1e-10;
      const double lambda = pow( 1.0 / w , m - 1.0 );
      if( fabs( rho ) > eps )
      {
        const double a = fabs( rho );
        const double am = pow( a , m );
        const double wa = w * a;
        const double w3x3 = wa * wa * wa;
        const double sgn = rho < 0.0 ? -1.0 : 1.0;
        const double g = w3x3 > 30.0 ? 0.0 : exp( -w3x3 );
        const double omg = 1.0 - g;
        F = sgn * ( omg * am + lambda * g * a );
        const double dg = -3.0 * w * w * w * a * a * g;
        DF = m * pow( a , m - 1.0 ) * omg - am * dg + lambda * dg * a + lambda * g;
      }
      else { F = lambda * rho; DF = lambda; }
    }

    // location of r in the spline table of a bond: interval k (>= 1), local coordinate; false below the table
    struct SplinePos
    {
      int k = 0;
      double x = 0.0, x2 = 0.0, x3 = 0.0;
      double scale = 0.0;
      ONIKA_HOST_DEVICE_FUNC inline bool locate(const AceBond& b, double r)
      {
        scale = b.scale;
        const double t = r * scale;
        k = int( t );
        if( k <= 0 ) return false;
        if( k > b.nint ) k = b.nint;
        x = t - k;
        x2 = x * x;
        x3 = x2 * x;
        return true;
      }
      // value, derivative of function f of a table with nf functions
      ONIKA_HOST_DEVICE_FUNC inline void eval(const double* spl, int nf, int f, double& v, double& d) const
      {
        const double* c = spl + ( size_t(k) * nf + f ) * 4;
        v = c[0] + c[1] * x + c[2] * x2 + c[3] * x3;
        d = ( c[1] + 2.0 * c[2] * x + 3.0 * c[3] * x2 ) * scale;
      }
    };

  }
}

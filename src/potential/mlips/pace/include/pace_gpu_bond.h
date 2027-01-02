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

// Per-bond arithmetic of the PACE GPU kernels (pace_gpu.h), usable on the host for checks.
//
// Radial table (pace_gpu_tables.h): row k = spline interval k of all the functions of a bond, 4 cubic coefficients each,
//   R_nl = sum_k c_nlk g_k (l outer, n inner), then the base functions g_k, then the core repulsion. The splines being
//   linear in their coefficients, contracting the coefficients once replaces a contraction per bond (round-off).
// Harmonics: Y_lm = N_lm Q_lm(uz) (ux + i uy)^m, Q_lm the monic associated Legendre recurrence
//   Q_mm = 1, Q_lm = uz Q_{l-1,m} - c_lm Q_{l-2,m}, c_lm = ((l-1)^2 - m^2) / ((2l-3)(2l-1)): compile-time constants. Q_lm
//   being monic and proportional to d^m P_l / dz^m, dQ_lm / dz = (l - m) Q_{l,m+1}: no recurrence for the derivatives. The
//   norms N_lm are applied once per atom, to the sums (basis) or to the weights dE/dA (forces).

#include <onika/cuda/cuda.h>
#include <cstddef>

namespace exaStamp
{
  namespace pace_gpu
  {
    ONIKA_HOST_DEVICE_FUNC inline constexpr double pace_cq(int l, int m)
    {
      return double( ( l - 1 ) * ( l - 1 ) - m * m ) / double( ( 2 * l - 3 ) * ( 2 * l - 1 ) );
    }

    // offsets in a row of the radial table, in doubles
    template<int LM, int NR, int NB>
    struct PaceRow
    {
      static constexpr int R(int l, int n) { return 4 * ( l * NR + n ); }
      static constexpr int BASE = 4 * NR * ( LM + 1 );
      static constexpr int CORE = BASE + 4 * NB;
      static constexpr int SIZE = CORE + 4;
    };

    // interval k and position x of r. Below the table (r < rc / nint, ~1e-3 Angstrom) the first interval is extrapolated
    ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) int pace_interval( double r, double scale, int nint, double& x )
    {
      const double t = r * scale;
      int k = int( t );
      if( k < 1 ) k = 1;
      if( k > nint ) k = nint;
      x = t - k;
      return k;
    }

    ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) double pace_cubic( const double* c, double x )
    {
      return c[0] + x * ( c[1] + x * ( c[2] + x * c[3] ) );
    }

    // sums of one degree L: ar/ai[n][m] += R_nL Q_Lm (ux + i uy)^m
    template<int LM, int NR, int NB, int L>
    ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void pace_bond_basis( const double* row, double x, double ux, double uy, double uz,
                                                                                       double (&ar)[NR][L+1], double (&ai)[NR][L+1] )
    {
      using Row = PaceRow<LM,NR,NB>;
      double R[NR];
#     pragma unroll
      for(int n=0;n<NR;n++) R[n] = pace_cubic( row + Row::R(L,n) , x );
      double pr = 1.0, pi = 0.0;     // (ux + i uy)^m
#     pragma unroll
      for(int m=0;m<=L;m++)
      {
        if( m == 1 ) { pr = ux; pi = uy; }
        else if( m > 1 ) { const double a = pr; pr = ux * a - uy * pi; pi = ux * pi + uy * a; }
        double q = 1.0, q1 = 0.0;    // Q_lm, Q_{l-1,m}
#       pragma unroll
        for(int l=m+1;l<=L;l++)
        {
          const double v = ( l == m + 1 ) ? uz : uz * q - pace_cq(l,m) * q1;
          q1 = q; q = v;
        }
        const double yr = q * pr, yi = q * pi;
#       pragma unroll
        for(int n=0;n<NR;n++) { ar[n][m] += R[n] * yr; if( m > 0 ) ai[n][m] += R[n] * yi; }
      }
    }

    // f = d(E_i) / d(r_ij). w: weights times norms, [NB] rank 1 then (re, im) at NB + 2 (lmh(l,m) NR + n); hd: dE/d(rho_core).
    // l outer, m inner (descending, Q_{l,m+1} gives dQ_lm): only the radial functions of the current l are live
    template<int LM, int NR, int NB>
    ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void pace_bond_force( const double* row, double x, double scale, const double* w, double hd,
                                                                                       double ux, double uy, double uz, double inv_r, double (&f)[3] )
    {
      using Row = PaceRow<LM,NR,NB>;
      const double x2 = 2.0 * x, x3 = 3.0 * x * x;
      double rad = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;   // d/dr (divided by scale), d/du
      {
        const double* c = row + Row::CORE;
        rad = hd * ( c[1] + x2 * c[2] + x3 * c[3] );
      }
#     pragma unroll
      for(int k=0;k<NB;k++)
      {
        const double* c = row + Row::BASE + 4 * k;
        rad += w[k] * ( c[1] + x2 * c[2] + x3 * c[3] );
      }
      double q1[LM+1], q2[LM+1];    // Q_{l-1,m}, Q_{l-2,m}
#     pragma unroll
      for(int m=0;m<=LM;m++) { q1[m] = 0.0; q2[m] = 0.0; }
#     pragma unroll
      for(int l=0;l<=LM;l++)
      {
        double R[NR], dR[NR];
#       pragma unroll
        for(int n=0;n<NR;n++)
        {
          const double* c = row + Row::R(l,n);
          const double c1 = c[1], c2 = c[2], c3 = c[3];
          R[n] = c[0] + x * ( c1 + x * ( c2 + x * c3 ) );
          dR[n] = c1 + x2 * c2 + x3 * c3;
        }
        double qp = 0.0;     // Q_{l,m+1}
        // Horner in ux + i uy of sum_m Q D* u^m (radial), sum_m m Q S* u^(m-1) (d/dux, d/duy), sum_m dQ S* u^m (d/duz)
        double er = 0.0, ei = 0.0, pr = 0.0, pi = 0.0, zr = 0.0, zi = 0.0;
#       pragma unroll
        for(int mm=0;mm<=l;mm++)
        {
          const int m = l - mm;
          double q;
          if( l == m ) q = 1.0;
          else if( l == m + 1 ) q = uz;
          else if( l == m + 2 ) q = uz * uz - pace_cq(l,m);
          else q = uz * q1[m] - pace_cq(l,m) * q2[m];
          const double dq = ( l - m ) * qp;
          qp = q; q2[m] = q1[m]; q1[m] = q;
          const double* wl = w + NB + 2 * ( ( l * ( l + 1 ) / 2 + m ) * NR );
          double sr = 0.0, dr = 0.0, si = 0.0, di = 0.0;
#         pragma unroll
          for(int n=0;n<NR;n++)
          {
            const double wr = wl[2*n];
            sr += R[n] * wr; dr += dR[n] * wr;
            if( m > 0 ) { const double wi = wl[2*n+1]; si += R[n] * wi; di += dR[n] * wi; }
          }
          if( m == l )
          {
            er = dr; ei = -di;
            if( m > 0 ) { pr = m * sr; pi = -m * si; }
          }
          else
          {
            const double e0 = er, z0 = zr, p0 = pr;
            er = q * dr + ( ux * e0 - uy * ei );
            if( m > 0 ) ei = ( ux * ei + uy * e0 ) - q * di;     // m = 0: only the real parts are needed
            if( m == l - 1 ) { zr = dq * sr; zi = -dq * si; }
            else
            {
              zr = dq * sr + ( ux * z0 - uy * zi );
              if( m > 0 ) zi = ( ux * zi + uy * z0 ) - dq * si;
            }
            if( m > 0 )
            {
              const double mq = m * q;
              pr = mq * sr + ( ux * p0 - uy * pi );
              pi = ( ux * pi + uy * p0 ) - mq * si;
            }
          }
        }
        rad += er; gx += pr; gy -= pi; gz += zr;
      }
      // gradient along u projected on the tangent plane, divided by r
      const double s = ux * gx + uy * gy + uz * gz;
      const double a = scale * rad - s * inv_r;
      f[0] = a * ux + gx * inv_r;
      f[1] = a * uy + gy * inv_r;
      f[2] = a * uz + gz * inv_r;
    }
  }
}

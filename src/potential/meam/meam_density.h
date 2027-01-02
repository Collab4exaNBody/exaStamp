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

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_math.h>

// Electron densities of MEAM and derivatives of the embedding energy, shared by MeamPotential and MeamAlloyPotential.
//
// The densities are sums over the neighbors that are linear in their weights w_ij (screening), so that with the derivatives of F
// with respect to these sums (MeamEmbedding), the change of F with one neighbor is a polynomial of the direction of that neighbor:
// value and gradient cost one evaluation per neighbor.
// Tensor components: xx xy xz yy yz zz , xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz

namespace exaStamp
{
  // sums over the neighbors of one atom
  struct MeamDensity
  {
    double rho0 = 0.0;
    double Ta[3] = {0.,0.,0.};
    double Tab[6] = {0.,0.,0.,0.,0.,0.};
    double Tab0 = 0.0;                                      // correction term of rho2
    double Tabc[10] = {0.,0.,0.,0.,0.,0.,0.,0.,0.,0.};
    double Tabc0[3] = {0.,0.,0.};                           // correction term of rho3
    double t[3] = {0.,0.,0.};                               // sums for the averages of t1, t2, t3
    double tt[3] = {0.,0.,0.};

    // neighbor in direction (x,y,z), rho: its densities l = 0 to 3 times w_ij
    ONIKA_HOST_DEVICE_FUNC inline void add( double x, double y, double z, const double* __restrict__ rho )
    {
      rho0 += rho[0];
      Ta[0] += rho[1] * x; Ta[1] += rho[1] * y; Ta[2] += rho[1] * z;
      const double x2 = rho[2] * x, y2 = rho[2] * y;
      Tab[0] += x2 * x; Tab[1] += x2 * y; Tab[2] += x2 * z; Tab[3] += y2 * y; Tab[4] += y2 * z; Tab[5] += rho[2] * z * z;
      Tab0 += rho[2];
      const double x3 = rho[3] * x, y3 = rho[3] * y, z3 = rho[3] * z;
      Tabc0[0] += x3; Tabc0[1] += y3; Tabc0[2] += z3;
      const double xx = x3 * x, xy = x3 * y, yy = y3 * y, zz = z3 * z;
      Tabc[0] += xx * x; Tabc[1] += xx * y; Tabc[2] += xx * z; Tabc[3] += xy * y; Tabc[4] += xy * z;
      Tabc[5] += zz * x; Tabc[6] += yy * y; Tabc[7] += yy * z; Tabc[8] += zz * y; Tabc[9] += zz * z;
    }

    // squares of the densities l = 1, 2, 3
    ONIKA_HOST_DEVICE_FUNC inline void squares( double* __restrict__ q ) const
    {
      q[0] = Ta[0]*Ta[0] + Ta[1]*Ta[1] + Ta[2]*Ta[2];
      q[1] = Tab[0]*Tab[0] + Tab[3]*Tab[3] + Tab[5]*Tab[5] + 2.0 * ( Tab[1]*Tab[1] + Tab[2]*Tab[2] + Tab[4]*Tab[4] ) - Tab0*Tab0 / 3.0;
      q[2] = Tabc[0]*Tabc[0] + Tabc[6]*Tabc[6] + Tabc[9]*Tabc[9]
           + 3.0 * ( Tabc[1]*Tabc[1] + Tabc[2]*Tabc[2] + Tabc[3]*Tabc[3] + Tabc[5]*Tabc[5] + Tabc[7]*Tabc[7] + Tabc[8]*Tabc[8] )
           + 6.0 * Tabc[4]*Tabc[4] - 0.6 * ( Tabc0[0]*Tabc0[0] + Tabc0[1]*Tabc0[1] + Tabc0[2]*Tabc0[2] );
    }
  };

  // derivatives of the embedding energy of one atom. For a neighbor of densities rho_l w in direction n:
  //   dF = w [ rho_0 ( c0 + sum_l ct_l t_l + ctt_l t_l^2 ) + rho_1 c1.n + rho_2 c2:nn + rho_3 c3:nnn ]
  struct MeamEmbedding
  {
    double c0 = 0.0;
    double ct[3] = {0.,0.,0.};
    double ctt[3] = {0.,0.,0.};
    double c1[3] = {0.,0.,0.};
    double c2[6] = {0.,0.,0.,0.,0.,0.};
    double c3[10] = {0.,0.,0.,0.,0.,0.,0.,0.,0.,0.};

    // from the derivatives dq of F with respect to MeamDensity::squares
    ONIKA_HOST_DEVICE_FUNC inline void set( const MeamDensity& D, const double* __restrict__ dq )
    {
      const double a1 = 2.0 * dq[0], a2 = 2.0 * dq[1], a3 = 2.0 * dq[2];
      for(int k=0;k<3;k++) c1[k] = a1 * D.Ta[k];
      const double b2 = D.Tab0 / 3.0;                 // corrections: |n| = 1 puts them into the same polynomials
      c2[0] = a2 * ( D.Tab[0] - b2 ); c2[3] = a2 * ( D.Tab[3] - b2 ); c2[5] = a2 * ( D.Tab[5] - b2 );
      c2[1] = 2.0 * a2 * D.Tab[1]; c2[2] = 2.0 * a2 * D.Tab[2]; c2[4] = 2.0 * a2 * D.Tab[4];
      const double bx = 0.6 * D.Tabc0[0], by = 0.6 * D.Tabc0[1], bz = 0.6 * D.Tabc0[2];
      c3[0] = a3 * ( D.Tabc[0] - bx );       c3[1] = a3 * ( 3.0*D.Tabc[1] - by ); c3[2] = a3 * ( 3.0*D.Tabc[2] - bz );
      c3[3] = a3 * ( 3.0*D.Tabc[3] - bx );   c3[4] = a3 * 6.0*D.Tabc[4];          c3[5] = a3 * ( 3.0*D.Tabc[5] - bx );
      c3[6] = a3 * ( D.Tabc[6] - by );       c3[7] = a3 * ( 3.0*D.Tabc[7] - bz ); c3[8] = a3 * ( 3.0*D.Tabc[8] - by );
      c3[9] = a3 * ( D.Tabc[9] - bz );
    }

    // dF/dw for a neighbor in direction (x,y,z) (inv_r: 1 / distance) of densities rh, and its gradient (gx,gy,gz) in the position
    // of the neighbor. drh: derivatives of rh with the distance. A: coefficient of rho_0
    ONIKA_HOST_DEVICE_FUNC inline double neighbor( double A, const double* __restrict__ rh, const double* __restrict__ drh, double x, double y, double z, double inv_r,
                                                   double& gx, double& gy, double& gz ) const
    {
      const double L = c1[0]*x + c1[1]*y + c1[2]*z;

      const double Qx = 2.0*c2[0]*x + c2[1]*y + c2[2]*z;
      const double Qy = c2[1]*x + 2.0*c2[3]*y + c2[4]*z;
      const double Qz = c2[2]*x + c2[4]*y + 2.0*c2[5]*z;
      const double Q = 0.5 * ( Qx*x + Qy*y + Qz*z );

      const double xx = x*x, xy = x*y, xz = x*z, yy = y*y, yz = y*z, zz = z*z;
      const double Cx = 3.0*c3[0]*xx + 2.0*( c3[1]*xy + c3[2]*xz ) + c3[3]*yy + c3[4]*yz + c3[5]*zz;
      const double Cy = c3[1]*xx + 2.0*( c3[3]*xy + c3[7]*yz ) + c3[4]*xz + 3.0*c3[6]*yy + c3[8]*zz;
      const double Cz = c3[2]*xx + c3[4]*xy + 2.0*( c3[5]*xz + c3[8]*yz ) + c3[7]*yy + 3.0*c3[9]*zz;
      const double C = ( Cx*x + Cy*y + Cz*z ) / 3.0;

      const double E1 = rh[1]*L, E2 = rh[2]*Q, E3 = rh[3]*C;
      const double radial = drh[0]*A + drh[1]*L + drh[2]*Q + drh[3]*C - inv_r * ( E1 + 2.0*E2 + 3.0*E3 );
      const double t1 = inv_r*rh[1], t2 = inv_r*rh[2], t3 = inv_r*rh[3];
      gx = radial*x + t1*c1[0] + t2*Qx + t3*Cx;
      gy = radial*y + t1*c1[1] + t2*Qy + t3*Cy;
      gz = radial*z + t1*c1[2] + t2*Qz + t3*Cz;
      return rh[0]*A + E1 + E2 + E3;
    }
  };
}

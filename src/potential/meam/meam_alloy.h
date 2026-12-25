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

#include "meam_alloy_parameters.h"

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_math.h>
#include <onika/memory/allocator.h>

#include <cmath>
#include <cstdint>

// MEAM for several elements, with angular screening (Baskes 1997) and second neighbors (Lee and Baskes 2000): extends
// MeamPotential (one element, exponential screening). References: meam_alloy_parameters.h.
//
// Energy of atom i:   E_i = F( rho_i / rho_ref ) + 1/2 sum_j w_ij phi_ij(r_ij) ,   w_ij = S_ij fc(r_ij)
//
// The densities are sums over the neighbors that are linear in w_ij, so that with the derivatives of F with respect to these
// sums (MeamEmbedding, 23 numbers per atom), the change of F with one neighbor is a polynomial of the direction of that
// neighbor: value and gradient cost one evaluation per neighbor. Each atom adds the full gradient of its own energy
// to itself, its neighbors j and the atoms k that screen them: nothing is needed from the densities of the other atoms.
//
// Tensor components: xx xy xz yy yz zz , xxx xxy xxz xyy xyz xzz yyy yyz yzz zzz (as MeamPotential::derivedRhoS)

namespace exaStamp
{
  // smooth step: 0 for x <= 0, 1 for x >= 1, (1-(1-x)^4)^2 between; and derivative
  ONIKA_HOST_DEVICE_FUNC inline double meam_cutoff( double x )
  {
    if( x >= 1.0 ) return 1.0;
    if( x <= 0.0 ) return 0.0;
    const double a = ( 1.0 - x ) * ( 1.0 - x );
    const double b = 1.0 - a * a;
    return b * b;
  }
  ONIKA_HOST_DEVICE_FUNC inline double meam_cutoff( double x, double& df )
  {
    df = 0.0;
    if( x >= 1.0 ) return 1.0;
    if( x <= 0.0 ) return 0.0;
    const double y = 1.0 - x, a = y * y;
    const double b = 1.0 - a * a;
    df = 8.0 * b * a * y;
    return b * b;
  }

  // Ellipse through atoms i, j and k with axis ij: C = num / den, from the squared distances. false if k is not between i and j
  // (its projection is outside of the bond): it does not screen
  ONIKA_HOST_DEVICE_FUNC inline bool meam_screening_ellipse( double rij2, double rik2, double rjk2, double& num, double& den )
  {
    const double u = rik2 - rjk2;
    den = rij2 * rij2 - u * u;
    if( den <= 0.0 ) return false;
    num = 2.0 * rij2 * ( rik2 + rjk2 ) - u * u - rij2 * rij2;
    return true;
  }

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
  };

  struct MeamAlloyPotential
  {
    struct Element : public MeamParameters
    {
      Element() = default;
      double rho_scale = 1.0;
      double rho_ref = 1.0;        // background density of the reference structure
      double inv_rho_ref = 1.0;
      int G_form = 0;
    };

    Element p[MEAM_MAX_ELEMENTS];
    double Cmin[MEAM_MAX_ELEMENTS][MEAM_MAX_ELEMENTS][MEAM_MAX_ELEMENTS];       // pair (i,j) screened by k
    double inv_dC[MEAM_MAX_ELEMENTS][MEAM_MAX_ELEMENTS][MEAM_MAX_ELEMENTS];     // 1 / (Cmax-Cmin)
    double Cmax[MEAM_MAX_ELEMENTS][MEAM_MAX_ELEMENTS][MEAM_MAX_ELEMENTS];
    double rc = 0.0, rc2 = 0.0, inv_rp = 0.0;
    double Rcut = 0.0;                                                          // neighbors needed: rc and the atoms that screen
    double gsmooth = 99.0;
    int nelements = 0;
    int t_average = 0;                                                          // as MeamAlloyParameters; 2 for one element
    bool mixture_ref_t = false, dynamic_background = false, linear_negative_embedding = false;

    // pair potentials: cubic polynomials on intervals of equal length
    static constexpr int PHI_INTERVALS = 2000;
    static constexpr double PHI_RMIN = 0.3;                                     // Angstrom
    const double* phi_table = nullptr;                                          // [pairs][PHI_INTERVALS][4]
    double phi_inv_dr = 0.0;

    ONIKA_HOST_DEVICE_FUNC static inline int pair_index( int a, int b ) { return a >= b ? a*(a+1)/2 + b : b*(b+1)/2 + a; }

    // ------------------------ screening ------------------------

    // S_ij, product over the neighbors k of i. Neighbors: accessor with get(k,x,y,z) (r_k - r_i) and type(k)
    template<class NeighborsT>
    ONIKA_HOST_DEVICE_FUNC inline double screeningFunction( const NeighborsT& nbh, int n, int j, double xj, double yj, double zj, double rij2, int ti, int tj ) const
    {
      double S = 1.0;
      for(int k=0;k<n;k++)
      {
        if( k == j ) continue;
        double xk, yk, zk;
        nbh.get( k, xk, yk, zk );
        const double rik2 = xk*xk + yk*yk + zk*zk;
        const double rjk2 = (xk-xj)*(xk-xj) + (yk-yj)*(yk-yj) + (zk-zj)*(zk-zj);
        double num, den;
        if( ! meam_screening_ellipse( rij2, rik2, rjk2, num, den ) ) continue;
        const int tk = nelements > 1 ? nbh.type( k ) : 0;
        if( num >= Cmax[ti][tj][tk] * den ) continue;
        if( num <= Cmin[ti][tj][tk] * den ) return 0.0;
        S *= meam_cutoff( ( num / den - Cmin[ti][tj][tk] ) * inv_dC[ti][tj][tk] );
      }
      return S;
    }

    // Derivatives of ln(S_ikj) with respect to the squared distances. false if k does not change S_ij
    ONIKA_HOST_DEVICE_FUNC inline bool screeningDerived( double rij2, double rik2, double rjk2, int ti, int tj, int tk, double& Sij, double& Sik, double& Sjk ) const
    {
      double num, den;
      if( ! meam_screening_ellipse( rij2, rik2, rjk2, num, den ) ) return false;
      if( num >= Cmax[ti][tj][tk] * den || num <= Cmin[ti][tj][tk] * den ) return false;
      const double inv_den = 1.0 / den;
      const double C = num * inv_den;
      double dS;
      const double S = meam_cutoff( ( C - Cmin[ti][tj][tk] ) * inv_dC[ti][tj][tk] , dS );
      if( S <= 0.0 ) return false;
      const double a = 2.0 * dS * inv_dC[ti][tj][tk] * inv_den / S;       // times (dnum - C dden) / 2
      const double u = rik2 - rjk2;
      Sij = a * ( rik2 + rjk2 - rij2 * ( 1.0 + C ) );
      Sik = a * ( rij2 - u + C * u );
      Sjk = a * ( rij2 + u - C * u );
      return true;
    }

    // ------------------------ radial functions ------------------------

    // densities of an atom of element e at distance r, l = 0 to 3
    ONIKA_HOST_DEVICE_FUNC inline void rhoi( const Element& e, double r, double* __restrict__ rho ) const
    {
      const double x = r * e.r0 - 1.0;
      rho[0] = e.rho_scale * exp( -e.beta0 * x );
      rho[1] = e.rho_scale * exp( -e.beta1 * x );
      rho[2] = e.rho_scale * exp( -e.beta2 * x );
      rho[3] = e.rho_scale * exp( -e.beta3 * x );
      if( t_average == 1 ) { rho[1] *= e.t1; rho[2] *= e.t2; rho[3] *= e.t3; }
    }

    // pair potential and derivative
    ONIKA_HOST_DEVICE_FUNC inline double phi( int ti, int tj, double r, double& dphi ) const
    {
      const double s = ( r - PHI_RMIN ) * phi_inv_dr;
      int m = int( s );
      m = m < 0 ? 0 : ( m >= PHI_INTERVALS ? PHI_INTERVALS - 1 : m );
      const double x = s - m;
      const double* __restrict__ c = phi_table + 4 * ( size_t( pair_index( ti, tj ) ) * PHI_INTERVALS + m );
      dphi = ( ( 3.0 * c[3] * x + 2.0 * c[2] ) * x + c[1] ) * phi_inv_dr;
      return ( ( c[3] * x + c[2] ) * x + c[1] ) * x + c[0];
    }

    // ------------------------ embedding ------------------------

    // G(Gamma) and derivative
    ONIKA_HOST_DEVICE_FUNC inline double G( int form, double Gamma, double& dG ) const
    {
      if( form == 1 ) { const double g = exp( 0.5 * Gamma ); dG = 0.5 * g; return g; }
      if( form == 3 ) { const double x = exp( -Gamma ), g = 2.0 / ( 1.0 + x ); dG = 0.5 * g * g * x; return g; }
      if( form == -5 )
      {
        const double x = 1.0 + Gamma, g = sqrt( fabs( x ) );
        dG = g > 0.0 ? 0.5 / g : 0.0;
        return x >= 0.0 ? g : -g;
      }
      // sqrt(1+Gamma), continued for Gamma < Gs by the power law of exponent -gsmooth with the same value and slope of G^2
      const double Gs = -gsmooth / ( gsmooth + 1.0 );
      if( Gamma < Gs )
      {
        const double g = sqrt( pow( Gs / Gamma , gsmooth ) / ( gsmooth + 1.0 ) );
        dG = -0.5 * gsmooth * g / Gamma;
        return g;
      }
      const double g = sqrt( 1.0 + Gamma );
      dG = 0.5 / g;
      return g;
    }

    // F(rho) and derivative, rho relative to the reference
    ONIKA_HOST_DEVICE_FUNC inline double fEmbed( const Element& e, double rho, double& df ) const
    {
      const double a = e.A * e.Ecoh;
      if( rho > 0.0 ) { const double l = log( rho ); df = a * ( 1.0 + l ); return a * rho * l; }
      if( linear_negative_embedding ) { df = -a; return -a * rho; }
      df = 0.0;
      return 0.0;
    }

    // Embedding energy from rho0, the squares q of rho1 to rho3 and the sums (st, stt) of t; derivatives with respect to
    // rho0, q, st and stt. Used by the kernel and by the reference state of the pair potentials.
    ONIKA_HOST_DEVICE_FUNC inline double embedding( const Element& e, double rho0, const double* __restrict__ q, const double* __restrict__ st, const double* __restrict__ stt,
                                                    double& d0, double* __restrict__ dq, double* __restrict__ dst, double* __restrict__ dstt ) const
    {
      d0 = 0.0;
      for(int l=0;l<3;l++) dq[l] = dst[l] = dstt[l] = 0.0;
      if( rho0 <= 0.0 ) return 0.0;
      const double inv0 = 1.0 / rho0;
      double t[3] = { e.t1, e.t2, e.t3 };
      if( t_average == 0 )      for(int l=0;l<3;l++) t[l] = st[l] * inv0;
      else if( t_average == 1 ) for(int l=0;l<3;l++) t[l] = stt[l] > 0.0 ? st[l] / stt[l] : 0.0;

      const double Gamma = ( t[0]*q[0] + t[1]*q[1] + t[2]*q[2] ) * inv0 * inv0;
      double dG;
      const double g = G( e.G_form, Gamma, dG );

      double inv_ref = e.inv_rho_ref, dref = 0.0;      // dref: d ln(rho_ref) / dGamma_ref
      if( mixture_ref_t )
      {
        double gr = 1.0, dgr = 0.0;
        if( e.G_form > 0 ) gr = G( e.G_form, ( t[0]*e.s1 + t[1]*e.s2 + t[2]*e.s3 ) / e.s0, dgr );
        inv_ref = 1.0 / ( e.rho_scale * e.Z * gr );
        dref = dgr / gr;
      }

      const double rho = rho0 * g * inv_ref;
      double df;
      const double F = fEmbed( e, rho, df );

      const double dGamma = df * inv_ref * rho0 * dG;
      d0 = df * inv_ref * g - 2.0 * Gamma * inv0 * dGamma;
      for(int l=0;l<3;l++) dq[l] = dGamma * t[l] * inv0 * inv0;
      if( t_average != 2 )
      {
        const double sl[3] = { e.s1, e.s2, e.s3 };
        for(int l=0;l<3;l++)
        {
          double dt = dGamma * q[l] * inv0 * inv0;
          if( mixture_ref_t ) dt -= df * rho * dref * sl[l] / e.s0;
          if( t_average == 0 ) { dst[l] = dt * inv0; d0 -= dt * t[l] * inv0; }
          else if( stt[l] > 0.0 ) { dst[l] = dt / stt[l]; dstt[l] = -dt * t[l] / stt[l]; }
        }
      }
      return F;
    }

    // Embedding energy of an atom and its derivatives as coefficients of the directions of the neighbors
    ONIKA_HOST_DEVICE_FUNC inline double rho( const Element& e, const MeamDensity& D, MeamEmbedding& M ) const
    {
      double q[3], dq[3];
      D.squares( q );
      const double F = embedding( e, D.rho0, q, D.t, D.tt, M.c0, dq, M.ct, M.ctt );
      const double a1 = 2.0 * dq[0], a2 = 2.0 * dq[1], a3 = 2.0 * dq[2];
      for(int k=0;k<3;k++) M.c1[k] = a1 * D.Ta[k];
      const double b2 = D.Tab0 / 3.0;                 // corrections: |n| = 1 puts them into the same polynomials
      M.c2[0] = a2 * ( D.Tab[0] - b2 ); M.c2[3] = a2 * ( D.Tab[3] - b2 ); M.c2[5] = a2 * ( D.Tab[5] - b2 );
      M.c2[1] = 2.0 * a2 * D.Tab[1]; M.c2[2] = 2.0 * a2 * D.Tab[2]; M.c2[4] = 2.0 * a2 * D.Tab[4];
      const double bx = 0.6 * D.Tabc0[0], by = 0.6 * D.Tabc0[1], bz = 0.6 * D.Tabc0[2];
      M.c3[0] = a3 * ( D.Tabc[0] - bx );       M.c3[1] = a3 * ( 3.0*D.Tabc[1] - by ); M.c3[2] = a3 * ( 3.0*D.Tabc[2] - bz );
      M.c3[3] = a3 * ( 3.0*D.Tabc[3] - bx );   M.c3[4] = a3 * 6.0*D.Tabc[4];          M.c3[5] = a3 * ( 3.0*D.Tabc[5] - bx );
      M.c3[6] = a3 * ( D.Tabc[6] - by );       M.c3[7] = a3 * ( 3.0*D.Tabc[7] - bz ); M.c3[8] = a3 * ( 3.0*D.Tabc[8] - by );
      M.c3[9] = a3 * ( D.Tabc[9] - bz );
      return F;
    }

    // Change of the embedding energy with w_ij, for a neighbor of element e at r (x,y,z), and its gradient (gx,gy,gz) in r_j
    ONIKA_HOST_DEVICE_FUNC inline double derivedRhoS( const Element& e, const MeamEmbedding& M, double x, double y, double z, double r, double& gx, double& gy, double& gz ) const
    {
      double rh[4];
      rhoi( e, r, rh );
      const double inv_r = 1.0 / r;
      x *= inv_r; y *= inv_r; z *= inv_r;

      double A = M.c0;
      if( t_average == 0 )      A += M.ct[0]*e.t1 + M.ct[1]*e.t2 + M.ct[2]*e.t3;
      else if( t_average == 1 ) A += ( M.ct[0] + M.ctt[0]*e.t1 )*e.t1 + ( M.ct[1] + M.ctt[1]*e.t2 )*e.t2 + ( M.ct[2] + M.ctt[2]*e.t3 )*e.t3;

      const double L = M.c1[0]*x + M.c1[1]*y + M.c1[2]*z;

      const double Qx = 2.0*M.c2[0]*x + M.c2[1]*y + M.c2[2]*z;
      const double Qy = M.c2[1]*x + 2.0*M.c2[3]*y + M.c2[4]*z;
      const double Qz = M.c2[2]*x + M.c2[4]*y + 2.0*M.c2[5]*z;
      const double Q2 = Qx*x + Qy*y + Qz*z;           // 2 Q

      const double xx = x*x, xy = x*y, xz = x*z, yy = y*y, yz = y*z, zz = z*z;
      const double Cx = 3.0*M.c3[0]*xx + 2.0*( M.c3[1]*xy + M.c3[2]*xz ) + M.c3[3]*yy + M.c3[4]*yz + M.c3[5]*zz;
      const double Cy = M.c3[1]*xx + 2.0*( M.c3[3]*xy + M.c3[7]*yz ) + M.c3[4]*xz + 3.0*M.c3[6]*yy + M.c3[8]*zz;
      const double Cz = M.c3[2]*xx + M.c3[4]*xy + 2.0*( M.c3[5]*xz + M.c3[8]*yz ) + M.c3[7]*yy + 3.0*M.c3[9]*zz;
      const double C3 = Cx*x + Cy*y + Cz*z;           // 3 C

      const double E0 = rh[0]*A, E1 = rh[1]*L, E2 = 0.5*rh[2]*Q2, E3 = rh[3]*C3 / 3.0;
      const double radial = -e.r0 * ( e.beta0*E0 + e.beta1*E1 + e.beta2*E2 + e.beta3*E3 ) - inv_r * ( E1 + 2.0*E2 + 3.0*E3 );
      const double t1 = inv_r*rh[1], t2 = inv_r*rh[2], t3 = inv_r*rh[3];
      gx = radial*x + t1*M.c1[0] + t2*Qx + t3*Cx;
      gy = radial*y + t1*M.c1[1] + t2*Qy + t3*Cy;
      gz = radial*z + t1*M.c1[2] + t2*Qz + t3*Cz;
      return E0 + E1 + E2 + E3;
    }
  };

  // Host: sets the potential from the parameters, with the pair potentials from the energies of the reference structures.
  // phi_table receives the coefficients (pot.phi_table points to them).
  void meam_alloy_setup( const MeamAlloyParameters& parameters, MeamAlloyPotential& pot, onika::memory::CudaMMVector<double>& phi_table );
}

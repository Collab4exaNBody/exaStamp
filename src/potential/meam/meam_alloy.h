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
#include "meam_density.h"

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
// Each atom adds the full gradient of its own energy (see meam_density.h) to itself, its neighbors j and the atoms k that screen
// them: nothing is needed from the densities of the other atoms.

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
      M.set( D, dq );
      return F;
    }

    // Change of the embedding energy with w_ij, for a neighbor of element e at r (x,y,z), and its gradient (gx,gy,gz) in r_j
    ONIKA_HOST_DEVICE_FUNC inline double derivedRhoS( const Element& e, const MeamEmbedding& M, double x, double y, double z, double r, double& gx, double& gy, double& gz ) const
    {
      double rh[4];
      rhoi( e, r, rh );
      const double inv_r = 1.0 / r;
      const double drh[4] = { -e.r0*e.beta0*rh[0], -e.r0*e.beta1*rh[1], -e.r0*e.beta2*rh[2], -e.r0*e.beta3*rh[3] };
      double A = M.c0;
      if( t_average == 0 )      A += M.ct[0]*e.t1 + M.ct[1]*e.t2 + M.ct[2]*e.t3;
      else if( t_average == 1 ) A += ( M.ct[0] + M.ctt[0]*e.t1 )*e.t1 + ( M.ct[1] + M.ctt[1]*e.t2 )*e.t2 + ( M.ct[2] + M.ctt[2]*e.t3 )*e.t3;
      return M.neighbor( A, rh, drh, x*inv_r, y*inv_r, z*inv_r, inv_r, gx, gy, gz );
    }
  };

  // Host: sets the potential from the parameters, with the pair potentials from the energies of the reference structures.
  // phi_table receives the coefficients (pot.phi_table points to them).
  void meam_alloy_setup( const MeamAlloyParameters& parameters, MeamAlloyPotential& pot, onika::memory::CudaMMVector<double>& phi_table );
}

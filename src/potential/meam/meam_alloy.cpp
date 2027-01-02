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


// Reference states of MEAM: background densities and pair potentials (host side).
//
// The energy per atom of a reference structure is the Rose function E(r) of its first neighbor distance r. With the embedding
// energies of its atoms, from the same functions as the kernels, this gives the pair potential:
//   one element:   psi(r) = 2/Z1 ( E - F ) = phi(r) + (Z2 S / Z1) phi(a r) ,  solved by phi(r) = sum_n (-Z2 S / Z1)^n psi(a^n r)
//   two elements:  2 E = Fa + Fb + Z1 phi_ab(r) + Z2/2 ( Sa phi_aa(a r) + Sb phi_bb(a r) )
// (a: ratio of the second and first neighbor distances, S: screening of a second neighbor bond; Z2 terms with nn2 only).

#include "meam_alloy.h"
#include "meam_reference_structure.h"

#include <onika/log.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace exaStamp
{
  namespace
  {
    struct MeamReferenceState
    {
      const MeamAlloyParameters& prm;
      const MeamAlloyPotential& pot;

      // screening of a second neighbor bond between two atoms of element a, b: the other element of the structure
      double second_neighbor_screening( const MeamReferenceStructure& ref, int a, int b ) const
      {
        double S = 1.0;
        for(const auto& k : ref.second_neighbor_screening)
        {
          const int tk = k.same_element ? a : b;
          S *= meam_cutoff( ( k.C - pot.Cmin[a][a][tk] ) * pot.inv_dC[a][a][tk] );
        }
        return S;
      }

      // embedding energy of an atom of element a, with first neighbors of element b at distance r
      double embedding( const MeamReferenceStructure& ref, int a, int b, double r ) const
      {
        const auto& ea = pot.p[a];
        const auto& eb = pot.p[b];
        double rho[4];
        pot.rhoi( eb, r, rho );
        double q[3], st[3], stt[3];
        for(int l=0;l<3;l++) q[l] = ref.s[l+1] * rho[l+1] * rho[l+1];
        const double tb[3] = { eb.t1, eb.t2, eb.t3 }, ta[3] = { ea.t1, ea.t2, ea.t3 };
        double rho0 = ref.Z1 * rho[0];
        for(int l=0;l<3;l++) { st[l] = rho0 * tb[l]; stt[l] = rho0 * tb[l] * tb[l]; }
        if( prm.pair(a,b).second_neighbors )
        {
          pot.rhoi( ea, r * ref.ratio, rho );
          const double second = ref.Z2 * second_neighbor_screening( ref, a, b ) * rho[0];
          rho0 += second;
          for(int l=0;l<3;l++) { st[l] += second * ta[l]; stt[l] += second * ta[l] * ta[l]; }
        }
        double d0, dq[3], dst[3], dstt[3];
        return pot.embedding( ea, rho0, q, st, stt, d0, dq, dst, dstt );
      }

      double rose( const MeamPairParameters& p, double r ) const
      {
        const double x = r / p.re, as = p.alpha * ( x - 1.0 ), as3 = as * as * as;
        const double a3 = as < 0.0 ? p.repuls : p.attrac;
        double c = a3 * as3;
        if( prm.rose_form == 0 ) c /= x;
        else if( prm.rose_form == 1 ) c = ( -p.attrac + p.repuls / r ) * as3;
        return -p.Ecoh * ( 1.0 + as + c ) * std::exp( -as );
      }

      double phi( int a, int b, double r ) const
      {
        const auto& p = prm.pair(a,b);
        const MeamReferenceStructure ref( p.lattice, a != b );
        return phi( ref, a, b, r );
      }

      double phi( const MeamReferenceStructure& ref, int a, int b, double r ) const
      {
        const auto& p = prm.pair(a,b);
        auto psi = [&]( double d )
        {
          const double Fa = embedding( ref, a, b, d );
          const double Fb = a == b ? Fa : embedding( ref, b, a, d );
          return ( 2.0 * rose( p, d ) - Fa - Fb ) / ref.Z1;
        };
        double v = psi( r );
        if( ! p.second_neighbors ) return v;
        if( a == b )
        {
          const double c = -ref.Z2 * second_neighbor_screening( ref, a, a ) / ref.Z1;
          double cn = 1.0, d = r;
          for(int n=1;n<200 && c != 0.0;n++)
          {
            cn *= c; d *= ref.ratio;
            const double term = cn * psi( d );
            v += term;
            if( std::fabs( term ) < 1e-14 * ( 1.0 + std::fabs( v ) ) ) break;
          }
          if( ! std::isfinite( v ) ) exanb::fatal_error() << "MEAM: the second neighbor series of the pair potential of " << prm.elements[a].name << " diverges" << std::endl;
          return v;
        }
        const double d = r * ref.ratio, c = 0.5 * ref.Z2 / ref.Z1;
        return v - c * ( second_neighbor_screening( ref, a, b ) * phi( a, a, d ) + second_neighbor_screening( ref, b, a ) * phi( b, b, d ) );
      }
    };

    // universal repulsion of Ziegler, Biersack and Littmark
    double zbl( double r, int z1, int z2 )
    {
      static constexpr double c[4] = { 0.028171, 0.28022, 0.50986, 0.18175 };
      static constexpr double d[4] = { 0.20162, 0.40290, 0.94229, 3.1998 };
      static constexpr double e2 = 14.3997;           // eV.Angstrom
      const double x = r * ( std::pow( z1, 0.23 ) + std::pow( z2, 0.23 ) ) / 0.4685;
      double s = 0.0;
      for(int k=0;k<4;k++) s += c[k] * std::exp( -d[k] * x );
      return z1 * z2 * e2 / r * s;
    }

    // coefficients of the cubic spline through y (n+1 values), with third derivatives continuous at the second and last but one knots
    void spline( const std::vector<double>& y, double* c )
    {
      const int n = int( y.size() ) - 1;
      // m: second derivatives (unit intervals): m[k-1] + 4 m[k] + m[k+1] = 6 (y[k-1] - 2 y[k] + y[k+1])
      std::vector<double> m( n+1 ), rhs( n+1 ), diag( n+1, 4.0 );
      for(int k=1;k<n;k++) rhs[k] = 6.0 * ( y[k-1] - 2.0*y[k] + y[k+1] );
      // m[0] = 2 m[1] - m[2]: first row 6 m[1] = rhs[1], same at the other end
      m[1] = rhs[1] / 6.0; m[n-1] = rhs[n-1] / 6.0;
      rhs[2] -= m[1]; rhs[n-2] -= m[n-1];
      for(int k=3;k<=n-2;k++) { const double w = 1.0 / diag[k-1]; diag[k] -= w; rhs[k] -= w * rhs[k-1]; }
      m[n-2] = rhs[n-2] / diag[n-2];
      for(int k=n-3;k>=2;k--) m[k] = ( rhs[k] - m[k+1] ) / diag[k];
      m[0] = 2.0*m[1] - m[2]; m[n] = 2.0*m[n-1] - m[n-2];
      for(int k=0;k<n;k++)
      {
        c[4*k] = y[k];
        c[4*k+1] = y[k+1] - y[k] - ( 2.0*m[k] + m[k+1] ) / 6.0;
        c[4*k+2] = 0.5 * m[k];
        c[4*k+3] = ( m[k+1] - m[k] ) / 6.0;
      }
    }
  }

  void meam_alloy_setup( const MeamAlloyParameters& prm, MeamAlloyPotential& pot, onika::memory::CudaMMVector<double>& phi_table )
  {
    const int ne = prm.n();
    pot = MeamAlloyPotential{};
    pot.nelements = ne;
    pot.rc = prm.rc; pot.rc2 = prm.rc * prm.rc; pot.inv_rp = 1.0 / prm.rp;
    pot.Rcut = prm.screening_cutoff();
    pot.gsmooth = prm.gsmooth_factor;
    pot.t_average = ne == 1 ? 2 : prm.t_average;      // one element: every average is t
    pot.mixture_ref_t = prm.mixture_ref_t != 0;
    pot.dynamic_background = prm.dynamic_background != 0;
    pot.linear_negative_embedding = prm.linear_negative_embedding != 0;
    for(int a=0;a<MEAM_MAX_ELEMENTS;a++) for(int b=0;b<MEAM_MAX_ELEMENTS;b++) for(int k=0;k<MEAM_MAX_ELEMENTS;k++)
    {
      const bool used = a < ne && b < ne && k < ne;
      pot.Cmin[a][b][k] = used ? prm.Cmin[ prm.triplet(a,b,k) ] : 2.0;
      pot.Cmax[a][b][k] = used ? prm.Cmax[ prm.triplet(a,b,k) ] : 2.8;
      pot.inv_dC[a][b][k] = 1.0 / ( pot.Cmax[a][b][k] - pot.Cmin[a][b][k] );
    }

    const MeamReferenceState state{ prm, pot };
    for(int a=0;a<ne;a++)
    {
      const auto& e = prm.elements[a];
      auto& p = pot.p[a];
      static_cast<MeamParameters&>( p ) = e;
      p.rho_scale = e.rho_scale; p.G_form = e.G_form;

      // background density: rho0 G of the reference structure at equilibrium. As in the published parameter files, G = 1
      // there for the forms without exponential (ibar <= 0)
      double rho0 = e.Z, g = 1.0;
      if( ! pot.dynamic_background )
      {
        if( prm.pair(a,a).second_neighbors )
        {
          const MeamReferenceStructure ref( e.lattice );
          rho0 += ref.Z2 * state.second_neighbor_screening( ref, a, a ) * std::exp( -e.beta0 * ( ref.ratio - 1.0 ) );
        }
        double dg;
        if( e.G_form > 0 ) g = pot.G( e.G_form, ( e.t1*e.s1 + e.t2*e.s2 + e.t3*e.s3 ) / e.s0, dg );
      }
      p.rho_ref = e.rho_scale * rho0 * g;
      p.inv_rho_ref = 1.0 / p.rho_ref;
    }

    // ---- pair potentials ----
    static constexpr int N = MeamAlloyPotential::PHI_INTERVALS;
    static constexpr double r0 = MeamAlloyPotential::PHI_RMIN;
    if( prm.rc <= 2.0 * r0 ) exanb::fatal_error() << "MEAM: rc = " << prm.rc << " Angstrom is too short" << std::endl;
    const double dr = ( prm.rc - r0 ) / N;
    pot.phi_inv_dr = 1.0 / dr;
    phi_table.assign( size_t( ne*(ne+1)/2 ) * N * 4 , 0.0 );
    std::vector<double> y( N+1 );
    for(int a=0;a<ne;a++) for(int b=0;b<=a;b++)
    {
      const auto& p = prm.pair(a,b);
      const MeamReferenceStructure ref( p.lattice, a != b );
      for(int k=0;k<=N;k++)
      {
        const double r = r0 + k * dr;
        double v = 0.0, w = 1.0;                       // w: 0 at a* = -3 (ZBL), 1 at a* = -1 (Rose)
        if( p.zbl ) w = meam_cutoff( 0.5 * ( p.alpha * ( r / p.re - 1.0 ) + 3.0 ) );
        if( w > 0.0 ) v += w * state.phi( ref, a, b, r );
        if( w < 1.0 ) v += ( 1.0 - w ) * zbl( r, prm.elements[a].atomic_number, prm.elements[b].atomic_number );
        y[k] = v;
      }
      spline( y, phi_table.data() + 4 * size_t( MeamAlloyPotential::pair_index( a, b ) ) * N );
    }
    pot.phi_table = phi_table.data();
  }
}

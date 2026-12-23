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

// REBO (Brenner et al. 2002) on the reactive bond list and flat atoms (owned + ghosts). Ghost layer 3 rcmax: the
// coordinations of every atom reached by an owned bond (k, l) are complete, no ghost communication in the force.
// Kernels (one thread per atom unless noted):
//   ReboPrep      all atoms:   w(r), dw/dr, r per bond; nC, nH
//   ReboConj      all atoms:   Sp(N_ji) per bond, conj_i = sum_C w Sp
//   ReboPairList  owned atoms: list of the bonds to process, each once, C-C bonds first
//   ReboBond      one thread per listed bond: VR + b_ij VA; forces on i and j summed in registers, on their neighbours by
//                 atomics, forces along a bond accumulated as dE/dw in Cw[bond], derivatives through N_ki accumulated per atom in CdN[k] = dE/dN_k
//   ReboBondForce all atoms:   f = -(Cw[ab] + Cw[ba] + CdN[a] + CdN[b]) dw/dr along each bond
// Units: eV, angstrom (potential file), converted at the scatter.

#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_atoms.h>
#include <exaStamp/reactive/reactive_launch.h>
#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>

#include <cmath>
#include <cstdint>

#include "rebo_params.h"
#include "rebo_splines.h"

namespace exaStamp
{
  namespace rebo
  {
    static constexpr double TOL = 1.0e-9;
    static constexpr double thmin = -1.0;
    static constexpr double thmax = -0.995;

    // work arrays, kept from step to step (grow only)
    struct ReboWork
    {
      reactive::BondList bonds;
      reactive::EllSubList bond_sub;                         // ELL candidates within max rcmax + skin (bond_sublist)
      onika::memory::CudaMMVector<ReboParamsRO> params;      // [1], device addressable copy of the parameters
      onika::memory::CudaMMVector<double> x, f, eatom, nC, nH, conj, CdN;
      onika::memory::CudaMMVector<int64_t> tag;
      onika::memory::CudaMMVector<char> local;
      onika::memory::CudaMMVector<double> w, dw, r, SpN, dSpN, Cw;   // per bond
      onika::memory::CudaMMVector<int> pairs;                // [2 nbonds] (i, bond) processed by ReboBond
      reactive::DeviceArray<unsigned long long> pair_count;  // [2] C-C bonds, other bonds
    };

    struct ReboView
    {
      int n = 0;
      const ReboParamsRO* P = nullptr;
      const int* type = nullptr;
      const int64_t* first = nullptr;
      const int* nbr = nullptr;
      const int* rev = nullptr;
      const double* x = nullptr;
      const int64_t* tag = nullptr;
      const char* local = nullptr;
      double* f = nullptr;
      double* eatom = nullptr;
      double *nC = nullptr, *nH = nullptr, *conj = nullptr, *CdN = nullptr;
      double *w = nullptr, *dw = nullptr, *r = nullptr, *SpN = nullptr, *dSpN = nullptr, *Cw = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline double xd(int i, int d) const { return x[3*i+d]; }
      ONIKA_HOST_DEVICE_FUNC inline void addf(int a, double fx, double fy, double fz) const
      {
        ONIKA_CU_ATOMIC_ADD( f[3*a] , fx );
        ONIKA_CU_ATOMIC_ADD( f[3*a+1] , fy );
        ONIKA_CU_ATOMIC_ADD( f[3*a+2] , fz );
      }
      ONIKA_HOST_DEVICE_FUNC inline void addf(int a, const double* v, double s = 1.0) const { addf( a, s*v[0], s*v[1], s*v[2] ); }
    };

    // bond list filter: r < rcmax(ti, tj)
    struct KeepReboBond
    {
      const ReboParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline bool operator () ( int ti, int tj, double rsq ) const { return rsq < P->rcmaxsq[ti][tj]; }
    };

    ONIKA_HOST_DEVICE_FUNC inline double cube(double x) { return x*x*x; }
    ONIKA_HOST_DEVICE_FUNC inline double clamp1(double c) { return c > 1.0 ? 1.0 : ( c < -1.0 ? -1.0 : c ); }

    struct ReboPrepFunctor
    {
      ReboView v;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int it = v.type[i];
        double nc = 0.0, nh = 0.0;
        v.CdN[i] = 0.0;
        if( it >= 0 )
        for(int64_t q=v.first[i];q<v.first[i+1];q++)
        {
          const int j = v.nbr[q];
          const int jt = v.type[j];
          const double dx = v.xd(i,0)-v.xd(j,0), dy = v.xd(i,1)-v.xd(j,1), dz = v.xd(i,2)-v.xd(j,2);
          const double rr = sqrt( dx*dx + dy*dy + dz*dz );
          double dS;
          const double S = rebo_Sp( rr, v.P->rcmin[it][jt], v.P->rcmax[it][jt], dS );
          v.r[q] = rr; v.w[q] = S; v.dw[q] = dS; v.Cw[q] = 0.0;
          if( jt == 0 ) nc += S; else nh += S;
        }
        v.nC[i] = nc; v.nH[i] = nh;
      }
    };

    struct ReboConjFunctor
    {
      ReboView v;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        double c = 0.0;
        if( v.type[i] >= 0 )
        for(int64_t q=v.first[i];q<v.first[i+1];q++)
        {
          const int j = v.nbr[q];
          const double Nji = v.nC[j] + v.nH[j] - v.w[q];
          double dS;
          const double S = rebo_Sp( Nji, v.P->Nmin, v.P->Nmax, dS );
          v.SpN[q] = S; v.dSpN[q] = dS;
          if( v.type[j] == 0 ) c += v.w[q] * S;
        }
        v.conj[i] = c;
      }
    };

    // bond order b_ij, forces through Cw, CdN, direct atomics (neighbours of i and j) and Fi, Fj (added to, forces on i and j)
    // rij = x_i - x_j. q: bond i->j in the row of i, qr: bond j->i in the row of j.
    template<class SplineFp>
    ONIKA_HOST_DEVICE_FUNC inline double rebo_bondorder( const ReboView& v, int i, int j, int64_t q, int64_t qr,
                                                         const double rij[3], double rijmag, double VA, double Fi[3], double Fj[3] )
    {
      const ReboParamsRO& p = *v.P;
      const int itype = v.type[i], jtype = v.type[j];
      const double wij = v.w[q];
      const double NijC = v.nC[i] - ( jtype == 0 ? wij : 0.0 );
      const double NijH = v.nH[i] - ( jtype == 1 ? wij : 0.0 );
      const double NjiC = v.nC[j] - ( itype == 0 ? wij : 0.0 );
      const double NjiH = v.nH[j] - ( itype == 1 ? wij : 0.0 );
      const double NconjtmpI = v.conj[i] - ( jtype == 0 ? wij * v.SpN[q] : 0.0 );
      double dS_unused;
      const double SpNi = ( qr >= 0 ) ? v.SpN[qr] : rebo_Sp( v.nC[i] + v.nH[i] - wij, p.Nmin, p.Nmax, dS_unused );
      const double NconjtmpJ = v.conj[j] - ( itype == 0 ? wij * SpNi : 0.0 );
      double dgdc, dgdN, dN2[2], dN3[3];

      // ---------------- pij ----------------
      double Etmp = 0.0, tmp3 = 0.0;
      for(int64_t s=v.first[i];s<v.first[i+1];s++)
      {
        const int k = v.nbr[s];
        if( k == j ) continue;
        const int ktype = v.type[k];
        const double rik[3] = { v.xd(i,0)-v.xd(k,0), v.xd(i,1)-v.xd(k,1), v.xd(i,2)-v.xd(k,2) };
        const double rikmag = v.r[s];
        const double lamdajik = 4.0 * ( itype == 1 ? 1.0 : 0.0 ) * ( ( p.rho[ktype][1] - rikmag ) - ( p.rho[jtype][1] - rijmag ) );
        const double wik = v.w[s];
        const double cosjik = clamp1( ( rij[0]*rik[0] + rij[1]*rik[1] + rij[2]*rik[2] ) / ( rijmag * rikmag ) );
        const double g = rebo_gSpline<SplineFp>( cosjik, NijC + NijH, itype, p, dgdc, dgdN );
        const double ex = itype == 1 ? exp( lamdajik ) : 1.0;
        Etmp += wik * g * ex;
        tmp3 += wik * dgdN * ex;
      }
      const double PijS = rebo_PijSpline( NijC, NijH, itype, jtype, p, dN2 );
      const double pij = 1.0 / sqrt( 1.0 + Etmp + PijS );
      double tmp = -0.5 * cube( pij );
      for(int64_t s=v.first[i];s<v.first[i+1];s++)
      {
        const int k = v.nbr[s];
        if( k == j ) continue;
        const int ktype = v.type[k];
        const double rik[3] = { v.xd(i,0)-v.xd(k,0), v.xd(i,1)-v.xd(k,1), v.xd(i,2)-v.xd(k,2) };
        const double rikmag = v.r[s];
        const double lamdajik = 4.0 * ( itype == 1 ? 1.0 : 0.0 ) * ( ( p.rho[ktype][1] - rikmag ) - ( p.rho[jtype][1] - rijmag ) );
        const double wik = v.w[s];
        const double cosjik = clamp1( ( rij[0]*rik[0] + rij[1]*rik[1] + rij[2]*rik[2] ) / ( rijmag * rikmag ) );
        double dcosjikdri[3], dcosjikdrk[3], dcosjikdrj[3], fi[3], fj[3], fk[3];
        for(int d=0;d<3;d++)
        {
          dcosjikdri[d] = ( ( rij[d] + rik[d] ) / ( rijmag * rikmag ) ) - ( cosjik * ( ( rij[d] / ( rijmag * rijmag ) ) + ( rik[d] / ( rikmag * rikmag ) ) ) );
          dcosjikdrk[d] = ( -rij[d] / ( rijmag * rikmag ) ) + ( cosjik * ( rik[d] / ( rikmag * rikmag ) ) );
          dcosjikdrj[d] = ( -rik[d] / ( rijmag * rikmag ) ) + ( cosjik * ( rij[d] / ( rijmag * rijmag ) ) );
        }
        const double g = rebo_gSpline<SplineFp>( cosjik, NijC + NijH, itype, p, dgdc, dgdN );
        const double ex = itype == 1 ? exp( lamdajik ) : 1.0;
        double tmp2 = VA * 0.5 * ( tmp * wik * dgdc * ex );
        for(int d=0;d<3;d++) { fj[d] = -tmp2 * dcosjikdrj[d]; fi[d] = -tmp2 * dcosjikdri[d]; fk[d] = -tmp2 * dcosjikdrk[d]; }
        tmp2 = VA * 0.5 * ( tmp * wik * g * ex * 4.0 * ( itype == 1 ? 1.0 : 0.0 ) );
        for(int d=0;d<3;d++)
        {
          fj[d] -= tmp2 * ( -rij[d] / rijmag );
          fi[d] -= tmp2 * ( ( -rik[d] / rikmag ) + ( rij[d] / rijmag ) );
          fk[d] -= tmp2 * ( rik[d] / rikmag );
        }
        for(int d=0;d<3;d++) { Fi[d] += fi[d]; Fj[d] += fj[d]; }
        v.addf( k, fk );
        // dwik, PIJ and dgdN forces: dE/dw_ik
        ONIKA_CU_ATOMIC_ADD( v.Cw[s] , VA * 0.5 * tmp * ( g * ex + dN2[ktype] + tmp3 ) );
      }

      // ---------------- pji ----------------
      Etmp = 0.0; tmp3 = 0.0;
      for(int64_t s=v.first[j];s<v.first[j+1];s++)
      {
        const int l = v.nbr[s];
        if( l == i ) continue;
        const int ltype = v.type[l];
        const double rjl[3] = { v.xd(j,0)-v.xd(l,0), v.xd(j,1)-v.xd(l,1), v.xd(j,2)-v.xd(l,2) };
        const double rjlmag = v.r[s];
        const double lamdaijl = 4.0 * ( jtype == 1 ? 1.0 : 0.0 ) * ( ( p.rho[ltype][1] - rjlmag ) - ( p.rho[itype][1] - rijmag ) );
        const double wjl = v.w[s];
        const double cosijl = clamp1( -1.0 * ( rij[0]*rjl[0] + rij[1]*rjl[1] + rij[2]*rjl[2] ) / ( rijmag * rjlmag ) );
        const double g = rebo_gSpline<SplineFp>( cosijl, NjiC + NjiH, jtype, p, dgdc, dgdN );
        const double ex = jtype == 1 ? exp( lamdaijl ) : 1.0;
        Etmp += wjl * g * ex;
        tmp3 += wjl * dgdN * ex;
      }
      const double PjiS = rebo_PijSpline( NjiC, NjiH, jtype, itype, p, dN2 );
      const double pji = 1.0 / sqrt( 1.0 + Etmp + PjiS );
      tmp = -0.5 * cube( pji );
      for(int64_t s=v.first[j];s<v.first[j+1];s++)
      {
        const int l = v.nbr[s];
        if( l == i ) continue;
        const int ltype = v.type[l];
        const double rjl[3] = { v.xd(j,0)-v.xd(l,0), v.xd(j,1)-v.xd(l,1), v.xd(j,2)-v.xd(l,2) };
        const double rjlmag = v.r[s];
        const double lamdaijl = 4.0 * ( jtype == 1 ? 1.0 : 0.0 ) * ( ( p.rho[ltype][1] - rjlmag ) - ( p.rho[itype][1] - rijmag ) );
        const double wjl = v.w[s];
        const double cosijl = clamp1( ( -1.0 * ( rij[0]*rjl[0] + rij[1]*rjl[1] + rij[2]*rjl[2] ) ) / ( rijmag * rjlmag ) );
        double dcosijldri[3], dcosijldrj[3], dcosijldrl[3], fi[3], fj[3], fl[3];
        for(int d=0;d<3;d++)
        {
          dcosijldri[d] = ( -rjl[d] / ( rijmag * rjlmag ) ) - ( cosijl * rij[d] / ( rijmag * rijmag ) );
          dcosijldrj[d] = ( ( -rij[d] + rjl[d] ) / ( rijmag * rjlmag ) ) + ( cosijl * ( ( rij[d] / ( rijmag * rijmag ) ) - ( rjl[d] / ( rjlmag * rjlmag ) ) ) );
          dcosijldrl[d] = ( rij[d] / ( rijmag * rjlmag ) ) + ( cosijl * rjl[d] / ( rjlmag * rjlmag ) );
        }
        const double g = rebo_gSpline<SplineFp>( cosijl, NjiC + NjiH, jtype, p, dgdc, dgdN );
        const double ex = jtype == 1 ? exp( lamdaijl ) : 1.0;
        double tmp2 = VA * 0.5 * ( tmp * wjl * dgdc * ex );
        for(int d=0;d<3;d++) { fi[d] = -tmp2 * dcosijldri[d]; fj[d] = -tmp2 * dcosijldrj[d]; fl[d] = -tmp2 * dcosijldrl[d]; }
        tmp2 = VA * 0.5 * ( tmp * wjl * g * ex * 4.0 * ( jtype == 1 ? 1.0 : 0.0 ) );
        for(int d=0;d<3;d++)
        {
          fi[d] -= tmp2 * ( rij[d] / rijmag );
          fj[d] -= tmp2 * ( ( -rjl[d] / rjlmag ) - ( rij[d] / rijmag ) );
          fl[d] -= tmp2 * ( rjl[d] / rjlmag );
        }
        for(int d=0;d<3;d++) { Fi[d] += fi[d]; Fj[d] += fj[d]; }
        v.addf( l, fl );
        ONIKA_CU_ATOMIC_ADD( v.Cw[s] , VA * 0.5 * tmp * ( g * ex + dN2[ltype] + tmp3 ) );
      }

      // ---------------- piRC ----------------
      const double Nijconj = 1.0 + ( NconjtmpI * NconjtmpI ) + ( NconjtmpJ * NconjtmpJ );
      const double piRC = rebo_piRCSpline( NijC + NijH, NjiC + NjiH, Nijconj, itype, jtype, p, dN3 );

      // ---------------- Tij (C-C) ----------------
      double Tij = 0.0, dN3T[3] = { 0.0, 0.0, 0.0 };
      if( itype == 0 && jtype == 0 ) Tij = rebo_TijSpline( NijC + NijH, NjiC + NjiH, Nijconj, p, dN3T );
      Etmp = 0.0;
      if( fabs( Tij ) > TOL )
      {
        const double r32[3] = { v.xd(j,0)-v.xd(i,0), v.xd(j,1)-v.xd(i,1), v.xd(j,2)-v.xd(i,2) };
        const double r32mag = sqrt( r32[0]*r32[0] + r32[1]*r32[1] + r32[2]*r32[2] );
        const double r23[3] = { -r32[0], -r32[1], -r32[2] };
        const double r23mag = r32mag;
        for(int64_t s=v.first[i];s<v.first[i+1];s++)
        {
          const int k = v.nbr[s];
          const int ktype = v.type[k];
          if( k == j ) continue;
          const double r21[3] = { v.xd(i,0)-v.xd(k,0), v.xd(i,1)-v.xd(k,1), v.xd(i,2)-v.xd(k,2) };
          const double r21mag = sqrt( r21[0]*r21[0] + r21[1]*r21[1] + r21[2]*r21[2] );
          const double cos321 = clamp1( -1.0 * ( ( r21[0]*r32[0] ) + ( r21[1]*r32[1] ) + ( r21[2]*r32[2] ) ) / ( r21mag * r32mag ) );
          const double sin321 = sqrt( 1.0 - cos321 * cos321 );
          if( !( ( sin321 > TOL ) && ( r21mag > TOL ) ) ) continue;
          const double sink2i = 1.0 / ( sin321 * sin321 );
          const double rik2i = 1.0 / ( r21mag * r21mag );
          double rr = ( r23mag * r23mag ) - ( r21mag * r21mag );
          const double rjk[3] = { r21[0]-r23[0], r21[1]-r23[1], r21[2]-r23[2] };
          const double rjk2 = rjk[0]*rjk[0] + rjk[1]*rjk[1] + rjk[2]*rjk[2];
          const double rijrik = 2.0 * r23mag * r21mag;
          const double rik2 = r21mag * r21mag;
          const double dctik = ( -rr + rjk2 ) / ( rijrik * rik2 );
          const double dctij = ( rr + rjk2 ) / ( rijrik * r23mag * r23mag );
          const double dctjk = -2.0 / rijrik;
          double dw21;
          const double w21 = rebo_Sp( r21mag, p.rcmin[itype][ktype], p.rcmaxp[itype][ktype], dw21 );
          const double rij2 = r32mag * r32mag;
          const double costmp_k = 0.5 * ( rij2 + rik2 - rjk2 ) / r32mag / r21mag;
          double dtsjik;
          const double tspjik = rebo_Sp2( costmp_k, thmin, thmax, dtsjik );
          dtsjik = -dtsjik;

          double Fk[3] = { 0.0, 0.0, 0.0 };
          for(int64_t t=v.first[j];t<v.first[j+1];t++)
          {
            const int l = v.nbr[t];
            const int ltype = v.type[l];
            if( l == i || l == k ) continue;
            const double r34[3] = { v.xd(j,0)-v.xd(l,0), v.xd(j,1)-v.xd(l,1), v.xd(j,2)-v.xd(l,2) };
            const double r34mag = sqrt( r34[0]*r34[0] + r34[1]*r34[1] + r34[2]*r34[2] );
            const double cos234 = clamp1( ( r32[0]*r34[0] + r32[1]*r34[1] + r32[2]*r34[2] ) / ( r32mag * r34mag ) );
            const double sin234 = sqrt( 1.0 - cos234 * cos234 );
            if( !( ( sin234 > TOL ) && ( r34mag > TOL ) ) ) continue;
            const double sinl2i = 1.0 / ( sin234 * sin234 );
            const double rjl2i = 1.0 / ( r34mag * r34mag );
            double dw34;
            const double w34 = rebo_Sp( r34mag, p.rcmin[jtype][ltype], p.rcmaxp[jtype][ltype], dw34 );
            rr = ( r23mag * r23mag ) - ( r34mag * r34mag );
            const double ril[3] = { r23[0]+r34[0], r23[1]+r34[1], r23[2]+r34[2] };
            const double ril2 = ril[0]*ril[0] + ril[1]*ril[1] + ril[2]*ril[2];
            const double rijrjl = 2.0 * r23mag * r34mag;
            const double rjl2 = r34mag * r34mag;
            const double dctjl = ( -rr + ril2 ) / ( rijrjl * rjl2 );
            const double dctji = ( rr + ril2 ) / ( rijrjl * r23mag * r23mag );
            const double dctil = -2.0 / rijrjl;
            const double costmp_l = 0.5 * ( rij2 + rjl2 - ril2 ) / r32mag / r34mag;
            double dtsijl;
            const double tspijl = rebo_Sp2( costmp_l, thmin, thmax, dtsijl );
            dtsijl = -dtsijl;
            const double prefactor = VA * Tij;

            const double cross321[3] = { ( r32[1]*r21[2] ) - ( r32[2]*r21[1] ), ( r32[2]*r21[0] ) - ( r32[0]*r21[2] ), ( r32[0]*r21[1] ) - ( r32[1]*r21[0] ) };
            const double cross234[3] = { ( r23[1]*r34[2] ) - ( r23[2]*r34[1] ), ( r23[2]*r34[0] ) - ( r23[0]*r34[2] ), ( r23[0]*r34[1] ) - ( r23[1]*r34[0] ) };
            const double cwnum = cross321[0]*cross234[0] + cross321[1]*cross234[1] + cross321[2]*cross234[2];
            const double cwnom = r21mag * r34mag * r23mag * r23mag * sin321 * sin234;
            const double om1234 = cwnum / cwnom;
            const double cw = om1234;
            Etmp += ( ( 1.0 - om1234 * om1234 ) * w21 * w34 ) * ( 1.0 - tspjik ) * ( 1.0 - tspijl );

            const double dt1dik = rik2i - ( dctik * sink2i * cos321 );
            const double dt1djk = ( -dctjk * sink2i * cos321 );
            const double dt1djl = rjl2i - ( dctjl * sinl2i * cos234 );
            const double dt1dil = ( -dctil * sinl2i * cos234 );
            const double dt1dij = ( 2.0 / ( r23mag * r23mag ) ) - ( dctij * sink2i * cos321 ) - ( dctji * sinl2i * cos234 );

            const double dt2dik[3] = { ( -r23[2]*cross234[1] ) + ( r23[1]*cross234[2] ), ( -r23[0]*cross234[2] ) + ( r23[2]*cross234[0] ), ( -r23[1]*cross234[0] ) + ( r23[0]*cross234[1] ) };
            const double dt2djl[3] = { ( -r23[1]*cross321[2] ) + ( r23[2]*cross321[1] ), ( -r23[2]*cross321[0] ) + ( r23[0]*cross321[2] ), ( -r23[0]*cross321[1] ) + ( r23[1]*cross321[0] ) };
            const double dt2dij[3] = { ( r21[2]*cross234[1] ) - ( r34[2]*cross321[1] ) - ( r21[1]*cross234[2] ) + ( r34[1]*cross321[2] ),
                                       ( r21[0]*cross234[2] ) - ( r34[0]*cross321[2] ) - ( r21[2]*cross234[0] ) + ( r34[2]*cross321[0] ),
                                       ( r21[1]*cross234[0] ) - ( r34[1]*cross321[0] ) - ( r21[0]*cross234[1] ) + ( r34[0]*cross321[1] ) };

            const double aa = ( prefactor * 2.0 * cw / cwnom ) * w21 * w34 * ( 1.0 - tspjik ) * ( 1.0 - tspijl );
            const double aaa2 = -prefactor * ( 1.0 - om1234 * om1234 ) * w21 * w34;
            const double at2 = aa * cwnum;

            const double fcijpc = ( -dt1dij * at2 ) + ( aaa2 * dtsjik * dctij * ( 1.0 - tspijl ) ) + ( aaa2 * dtsijl * dctji * ( 1.0 - tspjik ) );
            const double fcikpc = ( -dt1dik * at2 ) + ( aaa2 * dtsjik * dctik * ( 1.0 - tspijl ) );
            const double fcjlpc = ( -dt1djl * at2 ) + ( aaa2 * dtsijl * dctjl * ( 1.0 - tspjik ) );
            const double fcjkpc = ( -dt1djk * at2 ) + ( aaa2 * dtsjik * dctjk * ( 1.0 - tspijl ) );
            const double fcilpc = ( -dt1dil * at2 ) + ( aaa2 * dtsijl * dctil * ( 1.0 - tspjik ) );

            double f1[3], f2[3], f3[3], f4[3];
            for(int d=0;d<3;d++)
            {
              const double F23 = ( fcijpc * r23[d] ) + ( aa * dt2dij[d] );
              const double F12 = ( fcikpc * r21[d] ) + ( aa * dt2dik[d] );
              const double F34 = ( fcjlpc * r34[d] ) + ( aa * dt2djl[d] );
              const double F31 = ( fcjkpc * rjk[d] );
              const double F24 = ( fcilpc * ril[d] );
              f1[d] = -F12 - F31;
              f2[d] = F23 + F12 + F24;
              f3[d] = -F23 + F34 + F31;
              f4[d] = -F34 - F24;
            }
            // coordination forces (rcmaxp switches)
            double tmp2 = VA * Tij * ( 1.0 - om1234 * om1234 ) * ( 1.0 - tspjik ) * ( 1.0 - tspijl ) * dw21 * w34 / r21mag;
            for(int d=0;d<3;d++) { f2[d] -= tmp2 * r21[d]; f1[d] += tmp2 * r21[d]; }
            tmp2 = VA * Tij * ( 1.0 - om1234 * om1234 ) * ( 1.0 - tspjik ) * ( 1.0 - tspijl ) * w21 * dw34 / r34mag;
            for(int d=0;d<3;d++) { f3[d] -= tmp2 * r34[d]; f4[d] += tmp2 * r34[d]; }
            for(int d=0;d<3;d++) { Fk[d] += f1[d]; Fi[d] += f2[d]; Fj[d] += f3[d]; }
            v.addf( l, f4 );
          }
          v.addf( k, Fk );
        }
      }

      // ---------------- coordination forces of piRC and Tij ----------------
      // piRC: factor 1, dN3; Tij: factor Etmp, dN3T (zero when Tij is)
      const double c0 = VA * ( dN3[0] + dN3T[0] * Etmp );
      const double c1 = VA * ( dN3[1] + dN3T[1] * Etmp );
      const double c2 = VA * ( dN3[2] + dN3T[2] * Etmp );
      for(int64_t s=v.first[i];s<v.first[i+1];s++)
      {
        const int k = v.nbr[s];
        if( k == j ) continue;
        double dwdE = c0;
        if( v.type[k] == 0 )
        {
          dwdE += c2 * ( 2.0 * NconjtmpI * v.SpN[s] );
          // N_ki = N_k - w_ik: dE/dN_k on every bond of k, removed from k-i
          const double cN = c2 * ( 2.0 * NconjtmpI * v.w[s] * v.dSpN[s] );
          if( fabs( v.dSpN[s] ) > TOL )
          {
            ONIKA_CU_ATOMIC_ADD( v.CdN[k] , cN );
            dwdE -= cN;
          }
        }
        ONIKA_CU_ATOMIC_ADD( v.Cw[s] , dwdE );
      }
      for(int64_t s=v.first[j];s<v.first[j+1];s++)
      {
        const int l = v.nbr[s];
        if( l == i ) continue;
        double dwdE = c1;
        if( v.type[l] == 0 )
        {
          dwdE += c2 * ( 2.0 * NconjtmpJ * v.SpN[s] );
          const double cN = c2 * ( 2.0 * NconjtmpJ * v.w[s] * v.dSpN[s] );
          if( fabs( v.dSpN[s] ) > TOL )
          {
            ONIKA_CU_ATOMIC_ADD( v.CdN[l] , cN );
            dwdE -= cN;
          }
        }
        ONIKA_CU_ATOMIC_ADD( v.Cw[s] , dwdE );
      }

      return ( 0.5 * ( pij + pji ) ) + piRC + ( Tij * Etmp );
    }

    // bonds of the owned atoms to process, each once: (i, bond) entries, C-C bonds from the front of list, the others from
    // its end (cap entries, at least the number of bonds), so that a group of threads works on bonds of one kind
    struct ReboPairListFunctor
    {
      ReboView v;
      int* list = nullptr;
      size_t cap = 0;
      unsigned long long* count = nullptr;     // [2]
      ONIKA_HOST_DEVICE_FUNC inline bool keep( int i, int64_t q ) const
      {
        return ! reactive::pair_skip( v.tag, v.x, i, v.nbr[q] ) && v.w[q] > TOL;
      }
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        if( !v.local[i] || v.type[i] < 0 ) return;
        unsigned int n[2] = { 0, 0 };
        for(int64_t q=v.first[i];q<v.first[i+1];q++)
          if( keep( i, q ) ) ++ n[ v.type[i] == 0 && v.type[v.nbr[q]] == 0 ? 0 : 1 ];
        size_t at[2] = { 0, 0 };
        for(int s=0;s<2;s++) if( n[s] > 0 ) at[s] = size_t( ONIKA_CU_ATOMIC_ADD( count[s] , (unsigned long long)( n[s] ) ) );
        for(int64_t q=v.first[i];q<v.first[i+1];q++)
          if( keep( i, q ) )
          {
            const int s = v.type[i] == 0 && v.type[v.nbr[q]] == 0 ? 0 : 1;
            const size_t e = s == 0 ? at[s] : cap - 1 - at[s];
            ++ at[s];
            list[2*e] = i; list[2*e+1] = int( q );
          }
      }
    };

    // FREBO: one thread per bond of the list
    template<class SplineFp>
    struct ReboBondFunctor
    {
      ReboView v;
      double* energy = nullptr;     // optional total (eV)
      const int* list = nullptr;
      size_t cap = 0, n_front = 0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t b ) const
      {
        const size_t en = b < n_front ? b : cap - 1 - ( b - n_front );
        const int i = list[2*en];
        const int64_t q = list[2*en+1];
        const int itype = v.type[i];
        const ReboParamsRO& p = *v.P;
        const int j = v.nbr[q];
        const int jtype = v.type[j];
        const double wij = v.w[q], dwij = v.dw[q], rij = v.r[q];
        const int64_t qr = v.rev[q];
        const double del[3] = { v.xd(i,0)-v.xd(j,0), v.xd(i,1)-v.xd(j,1), v.xd(i,2)-v.xd(j,2) };
        const double rsq = rij * rij;

        const double Qij = p.Q[itype][jtype], Aij = p.A[itype][jtype], alphaij = p.alpha[itype][jtype];
        const double pre = wij * Aij * exp( -alphaij * rij );
        const double VR = ( 1.0 + ( Qij / rij ) ) * pre;
        double dVRdi = pre * ( ( -alphaij ) - ( Qij / rsq ) - ( Qij * alphaij / rij ) );
        dVRdi += VR / wij * dwij;

        double VA = 0.0, dVA = 0.0;
        for(int m=0;m<3;m++)
        {
          const double term = -wij * p.BIJc[itype][jtype][m] * exp( -p.Beta[itype][jtype][m] * rij );
          VA += term;
          dVA += -p.Beta[itype][jtype][m] * term;
        }
        dVA += VA / wij * dwij;
        double Fi[3] = { 0.0, 0.0, 0.0 }, Fj[3] = { 0.0, 0.0, 0.0 };
        const double bij = rebo_bondorder<SplineFp>( v, i, j, q, qr, del, rij, VA, Fi, Fj );
        const double dVAdi = bij * dVA;

        const double fpair = -( dVRdi + dVAdi ) / rij;
        for(int d=0;d<3;d++) { Fi[d] += fpair * del[d]; Fj[d] -= fpair * del[d]; }
        v.addf( i, Fi );
        v.addf( j, Fj );
        const double e = VR + bij * VA;
        ONIKA_CU_ATOMIC_ADD( v.eatom[i] , 0.5 * e );
        ONIKA_CU_ATOMIC_ADD( v.eatom[j] , 0.5 * e );
        if( energy != nullptr ) ONIKA_CU_ATOMIC_ADD( *energy , e );
      }
    };

    // lists the bonds, then processes them
    template<class SplineFp, class LaunchT>
    static inline void rebo_bonds( const ReboView& v, ReboWork& wk, double* energy, const LaunchT& pec )
    {
      const size_t cap = wk.pairs.size() / 2;
      wk.pair_count.resize( 2, pec.gpu() );
      wk.pair_count.host()[0] = wk.pair_count.host()[1] = 0; wk.pair_count.to_device( 2 );
      pec.flat( v.n , ReboPairListFunctor{ v, wk.pairs.data(), cap, wk.pair_count.data() } , "rebo_pair_list" );
      wk.pair_count.to_host( 2 );
      const size_t ncc = size_t( wk.pair_count.host()[0] ), nother = size_t( wk.pair_count.host()[1] );
      pec.flat( ncc + nother , ReboBondFunctor<SplineFp>{ v, energy, wk.pairs.data(), cap, ncc } , "rebo_bond" );
    }

    // dE/dw of every bond (both directions) and dE/dN of both ends -> forces, each bond once.
    // A bond whose reverse is missing (ghost at the edge of the layer) is handled from the row that has it.
    struct ReboBondForceFunctor
    {
      ReboView v;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t aa ) const
      {
        const int a = int(aa);
        if( v.type[a] < 0 ) return;
        double fa[3] = { 0.0, 0.0, 0.0 };
        for(int64_t q=v.first[a];q<v.first[a+1];q++)
        {
          const int b = v.nbr[q];
          const int64_t qr = v.rev[q];
          if( qr >= 0 && reactive::pair_skip( v.tag, v.x, a, b ) ) continue;
          const double dwq = v.dw[q];
          if( dwq == 0.0 ) continue;
          const double c = v.Cw[q] + ( qr >= 0 ? v.Cw[qr] : 0.0 ) + v.CdN[a] + v.CdN[b];
          if( c == 0.0 ) continue;
          const double t = c * dwq / v.r[q];
          const double rab[3] = { v.xd(a,0)-v.xd(b,0), v.xd(a,1)-v.xd(b,1), v.xd(a,2)-v.xd(b,2) };
          for(int d=0;d<3;d++) fa[d] -= t * rab[d];
          v.addf( b, rab, t );
        }
        v.addf( a, fa );
      }
    };
  }
}

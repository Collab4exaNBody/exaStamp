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

// Torsion and 4-body conjugation from a precomputed list (same terms as TorsionFunctor of reaxff_bonded_kernels.h).
// TorsionFunctor runs one thread per atom over every bond triple i-j, i-k, j-l and most triples fail the bond order
// cutoffs: on a GPU the lanes of a wavefront wait for each other in the (long) quadruple evaluation. Here
// TorsionListFunctor first lists the work that passes the cutoffs, then
//   TorsionQuadFunctor : one thread per quadruple k-i-j-l, contributions added by atomics
//   TorsionBondFunctor : one thread per central bond i-j, contributions to i, j, k summed in registers
// The angles only enter through cosines and sines, which are computed without inverse trigonometric functions:
// sin(theta) = sqrt((1-c)(1+c)), cos(omega) from its two unnormalized components, cos(2 omega) and cos(3 omega) from
// cos(omega). Results equal those of TorsionFunctor to rounding.

#include <exaStamp/reactive/reaxff_bonded_kernels.h>
#include <exaStamp/reactive/reactive_launch.h>

namespace exaStamp
{
  namespace reaxff
  {
    using TorsionCounter = unsigned long long;

    // work of the torsion list, private to the operator
    struct TorsionWork
    {
      onika::memory::CudaMMVector<int> list;              // quadruples: [4 cap] i, qj, qk, ql ; bonds: [2 cap] i, qj
      reactive::DeviceArray<TorsionCounter> counter;      // entries wanted by the last list launch
    };

    // cutoffs of a quadruple (bonds i-j, i-k, j-l), same tests as TorsionFunctor
    ONIKA_HOST_DEVICE_FUNC inline bool torsion_keep_l( const WorkView& w, const ReaxFFParamsRO& P, int i, int k, int64_t ql, double bo_ij_ik )
    {
      const int l = w.bo_list[ql];
      const double bo_jl = w.BO[ql];
      if( l == i || l == k || bo_jl < P.thb_cut ) return false;
      return ( P.tapered && ! P.taper_products ) || bo_ij_ik * bo_jl >= P.thb_cut;
    }

    // one thread per owned atom: its quadruples (or its central bonds with at least one quadruple), stored from a
    // position taken from the shared counter; nothing is stored past cap (the caller grows the list and starts again)
    struct TorsionListFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      int* list = nullptr;
      TorsionCounter cap = 0;
      TorsionCounter* counter = nullptr;
      bool per_bond = false;

      // calls f(qj,qk,ql) for each quadruple of atom i; with per_bond, only for the first one of each central bond
      template<class F>
      ONIKA_HOST_DEVICE_FUNC inline void visit( int i, const F& f ) const
      {
        const double thb_cut = P->thb_cut;
        const int64_t b0 = w.bo_first[i], b1 = w.bo_first[i+1];
        for(int64_t qj=b0;qj<b1;qj++)
        {
          const double bo_ij = w.BO[qj];
          if( bo_ij < thb_cut ) continue;
          const int j = w.bo_list[qj];
          if( w.pair_skip( i, j ) ) continue;
          const int64_t l0 = w.bo_first[j], l1 = w.bo_first[j+1];
          bool found = false;
          for(int64_t qk=b0; qk<b1 && !( per_bond && found ); qk++)
          {
            const int k = w.bo_list[qk];
            const double bo_ik = w.BO[qk];
            if( k == j || bo_ik < thb_cut ) continue;
            for(int64_t ql=l0; ql<l1 && !( per_bond && found ); ql++)
              if( torsion_keep_l( w, *P, i, k, ql, bo_ij*bo_ik ) ) { f( qj, qk, ql ); found = true; }
          }
        }
      }

      struct Count { int* n; ONIKA_HOST_DEVICE_FUNC inline void operator () ( int64_t, int64_t, int64_t ) const { ++ *n; } };
      struct Store
      {
        int** p; int i; bool per_bond;
        ONIKA_HOST_DEVICE_FUNC inline void operator () ( int64_t qj, int64_t qk, int64_t ql ) const
        {
          int* e = *p;
          e[0] = i; e[1] = int( qj );
          if( ! per_bond ) { e[2] = int( qk ); e[3] = int( ql ); }
          *p = e + ( per_bond ? 2 : 4 );
        }
      };

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        if( !w.local[i] || w.type[i] < 0 ) return;
        int n = 0;
        visit( i, Count{ &n } );
        if( n == 0 ) return;
        const TorsionCounter at = ONIKA_CU_ATOMIC_ADD( *counter , TorsionCounter(n) );
        if( at + TorsionCounter(n) > cap ) return;
        int* p = list + at * ( per_bond ? 2 : 4 );
        visit( i, Store{ &p, i, per_bond } );
      }
    };

    // a bond a-b of a quadruple
    struct TorsionArm
    {
      double d[3];                // x_b - x_a
      double rsq, r, bo;
      double e2;                  // exp( -p_tor2 (BO - thb_cut) )
      double c15;                 // BO - thb_cut - 1.5
      double S, dS;               // tapered: switch of this bond order
      int type;                   // of atom b
      ONIKA_HOST_DEVICE_FUNC inline void set( const WorkView& w, const ReaxFFParamsRO& P, int a, int b, int64_t q )
      {
        for(int c=0;c<3;c++) d[c] = w.xd(b,c) - w.xd(a,c);
        rsq = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
        r = sqrt( rsq );
        bo = w.BO[q];
        const double boa = bo - P.thb_cut;
        e2 = exp( -P.general_prm[23] * boa );
        c15 = boa - 1.5;
        S = 1.0; dS = 0.0;
        if( P.tapered ) S = taper_up( bo, P.thb_cut, P.taper_bo * P.thb_cut, dS );
        type = w.type[b];
      }
    };

    // angle between the central bond and an end bond: cosine, sine, and the cosine derivatives with respect to the
    // atom i or j shared by the bonds (dc), and the end atom (de); that of the third atom is -( dc + de )
    struct TorsionAngle
    {
      double c, s, srnd, cot;     // srnd: sine kept away from 0, cot: cosine / srnd
      double dc[3], de[3];
      ONIKA_HOST_DEVICE_FUNC inline void set( const double* u, double u2, double ur, const double* v, double v2, double vr )
      {
        const double inv = 1.0 / ( ur * vr );
        double cc = ( u[0]*v[0] + u[1]*v[1] + u[2]*v[2] ) * inv;
        if( cc > 1.0 ) cc = 1.0;
        if( cc < -1.0 ) cc = -1.0;
        c = cc;
        s = sqrt( ( 1.0 - cc ) * ( 1.0 + cc ) );
        srnd = s <= SINE_MIN ? SINE_MIN : s;
        cot = cc / srnd;
        const double t = cc * inv * inv;
        for(int d=0;d<3;d++)
        {
          de[d] = u[d] * inv - t * u2 * v[d];
          dc[d] = -( u[d] + v[d] ) * inv + t * ( v2 * u[d] + u2 * v[d] );
        }
      }
    };

    // factors of the central bond that depend on its coordination and pi bond order
    struct TorsionCenter
    {
      double t2, df11;
      ONIKA_HOST_DEVICE_FUNC inline void set( const WorkView& w, const ReaxFFParamsRO& P, int i, int j, int64_t qj )
      {
        const double p_tor3 = P.general_prm[24], p_tor4 = P.general_prm[25];
        const double D = w.Delta_boc[i] + w.Delta_boc[j];
        const double e3 = exp( -p_tor3 * D ), e4 = exp( p_tor4 * D );
        const double inv = 1.0 / ( 1.0 + e3 + e4 );
        t2 = 2.0 - w.BO_pi[qj] - ( 2.0 + e3 ) * inv;
        df11 = ( -p_tor3 * e3 + ( p_tor3 * e3 - p_tor4 * e4 ) * ( 2.0 + e3 ) * inv ) * inv;
      }
    };

    struct TorsionTerms
    {
      double cdbopi_ij, cddelta, cdbo_ij, cdbo_ik, cdbo_jl;
      double e_tor, e_con;
      double fi[3], fj[3], fk[3], fl[3];
    };

    // quadruple k-i-j-l: ij, ik, jl the bonds, ai the angle j-i-k (bonds ij, ik), aj the angle i-j-l (bonds ji, jl)
    ONIKA_HOST_DEVICE_FUNC inline void torsion_terms( const ReaxFFParamsRO& P, int itype, const TorsionCenter& ce, const TorsionArm& ij, const TorsionArm& ik,
                                                      const TorsionArm& jl, const TorsionAngle& ai, const TorsionAngle& aj, TorsionTerms& t )
    {
      const double p_tor2 = P.general_prm[23], p_cot2 = P.general_prm[27];
      const FourBodyParam& fp = P.fb( ik.type, itype, ij.type, jl.type ).prm[0];
      const double V1 = fp.V1, V2 = fp.V2, V3 = fp.V3;

      // dihedral angle
      const double* a = ij.d; const double* b = ik.d; const double* c = jl.d;
      const double ab = a[0]*b[0] + a[1]*b[1] + a[2]*b[2], ac = a[0]*c[0] + a[1]*c[1] + a[2]*c[2], bc = b[0]*c[0] + b[1]*c[1] + b[2]*c[2];
      const double uc = ij.rsq * bc - ab * ac;
      const double us = ij.r * ( b[0] * ( a[1]*c[2] - a[2]*c[1] ) + b[1] * ( a[2]*c[0] - a[0]*c[2] ) + b[2] * ( a[0]*c[1] - a[1]*c[0] ) );
      const double un = sqrt( uc*uc + us*us );
      const double co = un > 0.0 ? uc / un : 1.0;
      const double co2 = co * co;
      const double cos2omega = 2.0 * co2 - 1.0, cos3omega = co * ( 4.0 * co2 - 3.0 );

      // energies
      const double ss = ai.s * aj.s;
      const double exp_tor1 = exp( fp.p_tor1 * ce.t2 * ce.t2 );
      const double gij = 1.0 - ij.e2, gik = 1.0 - ik.e2, gjl = 1.0 - jl.e2;
      const double fn10 = gik * gij * gjl;
      const double CV = 0.5 * ( V1 * ( 1.0 + co ) + V2 * exp_tor1 * ( 1.0 - cos2omega ) + V3 * ( 1.0 + cos3omega ) );
      const double e_tor = fn10 * ss * CV;
      const double fn12 = fp.p_cot1 * exp( -p_cot2 * ( ik.c15*ik.c15 + ij.c15*ij.c15 + jl.c15*jl.c15 ) );
      const double e_con = fn12 * ( 1.0 + ( co2 - 1.0 ) * ss );
      const double eng = e_tor + e_con;

      // switches (tapered): energy x S(BO_ij) S(BO_ik) S(BO_jl) [ x S(BO_ij BO_ik BO_jl) ]
      double sw = 1.0, dsw_ij = 0.0, dsw_ik = 0.0, dsw_jl = 0.0;
      if( P.tapered )
      {
        double dSp = 0.0;
        const double Sp = P.taper_products ? taper_up( ij.bo*ik.bo*jl.bo, P.thb_cut, P.taper_bo * P.thb_cut, dSp ) : 1.0;
        const double S3 = ij.S * ik.S * jl.S;
        sw = S3 * Sp;
        dsw_ij = ij.dS * ik.S * jl.S * Sp + S3 * dSp * ik.bo * jl.bo;
        dsw_ik = ij.S * ik.dS * jl.S * Sp + S3 * dSp * ij.bo * jl.bo;
        dsw_jl = ij.S * ik.S * jl.dS * Sp + S3 * dSp * ij.bo * ik.bo;
      }

      // derivatives with respect to the bond orders and coordinations
      const double CE2 = -fn10 * 2.0 * fp.p_tor1 * V2 * exp_tor1 * ce.t2 * ( 1.0 - co2 ) * ss;
      const double CEb = ss * CV * p_tor2;
      const double Cconj = -2.0 * p_cot2 * e_con;
      t.cdbopi_ij = sw * CE2;
      t.cddelta = sw * CE2 * ce.df11;
      t.cdbo_ik = sw * ( CEb * ik.e2 * gij * gjl + Cconj * ik.c15 ) + eng * dsw_ik;
      t.cdbo_ij = sw * ( CEb * gik * ij.e2 * gjl + Cconj * ij.c15 ) + eng * dsw_ij;
      t.cdbo_jl = sw * ( CEb * gik * gij * jl.e2 + Cconj * jl.c15 ) + eng * dsw_jl;
      t.e_tor = sw * e_tor; t.e_con = sw * e_con;

      // derivatives with respect to the two angles and the dihedral angle
      const double cs = -sw * ( fn10 * CV + fn12 * ( co2 - 1.0 ) );
      const double c74 = cs * aj.s * ai.cot, c85 = cs * ai.s * aj.cot;
      const double c96 = sw * ss * ( fn10 * ( 0.5 * V1 - 2.0 * V2 * exp_tor1 * co + 1.5 * V3 * ( cos2omega + 2.0 * co2 ) ) + 2.0 * fn12 * co );

      const double kl[3] = { b[0] - a[0] - c[0], b[1] - a[1] - c[1], b[2] - a[2] - c[2] };       // x_k - x_l
      const double rkl2 = kl[0]*kl[0] + kl[1]*kl[1] + kl[2]*kl[2];
      const double rij = ij.r, rik = ik.r, rjl = jl.r;
      const double pik = rik * ai.c, pjl = rjl * aj.c;
      const double tel = ik.rsq + ij.rsq + jl.rsq - rkl2 - 2.0 * ( rij * pik - pik * pjl + rij * pjl );
      const double inv_poem = 0.5 / ( rik * rjl * ai.srnd * aj.srnd );
      double arg = tel * inv_poem;
      if( arg > 1.0 ) arg = 1.0;
      if( arg < -1.0 ) arg = -1.0;
      const double W = 2.0 * c96 * inv_poem;
      const double A = W * ( rik + ai.c * ( pjl - rij ) - arg * rjl * ai.srnd * aj.srnd ) / rik;
      const double B = W * ( rij - pik - pjl ) / rij;
      const double C = W * ( rjl + aj.c * ( pik - rij ) - arg * rik * ai.srnd * aj.srnd ) / rjl;
      const double X = c74 - W * ( rik * ( rij - pjl ) - arg * rjl * pik * aj.srnd / ai.srnd );
      const double Y = c85 - W * ( rjl * ( rij - pik ) - arg * rik * pjl * ai.srnd / aj.srnd );
      for(int d=0;d<3;d++)
      {
        const double ajd = -( aj.dc[d] + aj.de[d] );            // derivative of cos(i-j-l) with respect to i
        const double gi = X * ai.dc[d] + Y * ajd - A * b[d] - B * a[d];
        const double gk = X * ai.de[d] + A * b[d] - W * kl[d];
        const double gl = Y * aj.de[d] + C * c[d] + W * kl[d];
        t.fi[d] = -gi; t.fk[d] = -gk; t.fl[d] = -gl;
        t.fj[d] = gi + gk + gl;
      }
    }

    // angle i-j-l from the bonds i-j and j-l: the central bond is seen from j
    ONIKA_HOST_DEVICE_FUNC inline void torsion_angle_j( const TorsionArm& ij, const TorsionArm& jl, TorsionAngle& aj )
    {
      const double ji[3] = { -ij.d[0], -ij.d[1], -ij.d[2] };
      aj.set( ji, ij.rsq, ij.r, jl.d, jl.rsq, jl.r );
    }

    // one thread per quadruple
    struct TorsionQuadFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      const int* list = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t m ) const
      {
        const int* e = list + 4*m;
        const int i = e[0], qj = e[1], qk = e[2], ql = e[3];
        const int j = w.bo_list[qj], k = w.bo_list[qk], l = w.bo_list[ql];
        TorsionArm ij, ik, jl;
        ij.set( w, *P, i, j, qj ); ik.set( w, *P, i, k, qk ); jl.set( w, *P, j, l, ql );
        TorsionCenter ce; ce.set( w, *P, i, j, qj );
        TorsionAngle ai, aj;
        ai.set( ij.d, ij.rsq, ij.r, ik.d, ik.rsq, ik.r );
        torsion_angle_j( ij, jl, aj );
        TorsionTerms t;
        torsion_terms( *P, w.type[i], ce, ij, ik, jl, ai, aj, t );
        ONIKA_CU_ATOMIC_ADD( w.Cdbopi[qj] , t.cdbopi_ij );
        ONIKA_CU_ATOMIC_ADD( w.Cdbo[qj] , t.cdbo_ij );
        ONIKA_CU_ATOMIC_ADD( w.Cdbo[qk] , t.cdbo_ik );
        ONIKA_CU_ATOMIC_ADD( w.Cdbo[ql] , t.cdbo_jl );
        ONIKA_CU_ATOMIC_ADD( w.CdDelta[i] , t.cddelta );
        ONIKA_CU_ATOMIC_ADD( w.CdDelta[j] , t.cddelta );
        const double eh = 0.5 * ( t.e_tor + t.e_con );
        ONIKA_CU_ATOMIC_ADD( w.eatom[i] , eh );
        ONIKA_CU_ATOMIC_ADD( w.eatom[j] , eh );
        for(int d=0;d<3;d++)
        {
          ONIKA_CU_ATOMIC_ADD( w.f[3*i+d] , t.fi[d] );
          ONIKA_CU_ATOMIC_ADD( w.f[3*j+d] , t.fj[d] );
          ONIKA_CU_ATOMIC_ADD( w.f[3*k+d] , t.fk[d] );
          ONIKA_CU_ATOMIC_ADD( w.f[3*l+d] , t.fl[d] );
        }
        if( w.eterms != nullptr )
        {
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_TOR] , t.e_tor );
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_CON] , t.e_con );
        }
      }
    };

    // one thread per central bond i-j with at least one quadruple
    struct TorsionBondFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      const int* list = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t m ) const
      {
        const int i = list[2*m], qj = list[2*m+1];
        const int j = w.bo_list[qj];
        const double thb_cut = P->thb_cut;
        const int64_t b0 = w.bo_first[i], b1 = w.bo_first[i+1], l0 = w.bo_first[j], l1 = w.bo_first[j+1];
        TorsionArm ij; ij.set( w, *P, i, j, qj );
        TorsionCenter ce; ce.set( w, *P, i, j, qj );
        double cdbopi = 0.0, cdbo_ij = 0.0, cddelta = 0.0, e_tor = 0.0, e_con = 0.0;
        double fi[3] = { 0.0, 0.0, 0.0 }, fj[3] = { 0.0, 0.0, 0.0 };
        for(int64_t qk=b0;qk<b1;qk++)
        {
          const int k = w.bo_list[qk];
          const double bo_ik = w.BO[qk];
          if( k == j || bo_ik < thb_cut ) continue;
          TorsionArm ik; ik.set( w, *P, i, k, qk );
          TorsionAngle ai; ai.set( ij.d, ij.rsq, ij.r, ik.d, ik.rsq, ik.r );
          double cdbo_ik = 0.0, fk[3] = { 0.0, 0.0, 0.0 };
          for(int64_t ql=l0;ql<l1;ql++)
          {
            if( ! torsion_keep_l( w, *P, i, k, ql, ij.bo*bo_ik ) ) continue;
            const int l = w.bo_list[ql];
            TorsionArm jl; jl.set( w, *P, j, l, ql );
            TorsionAngle aj; torsion_angle_j( ij, jl, aj );
            TorsionTerms t;
            torsion_terms( *P, w.type[i], ce, ij, ik, jl, ai, aj, t );
            cdbopi += t.cdbopi_ij; cdbo_ij += t.cdbo_ij; cdbo_ik += t.cdbo_ik; cddelta += t.cddelta;
            e_tor += t.e_tor; e_con += t.e_con;
            ONIKA_CU_ATOMIC_ADD( w.Cdbo[ql] , t.cdbo_jl );
            for(int d=0;d<3;d++)
            {
              fi[d] += t.fi[d]; fj[d] += t.fj[d]; fk[d] += t.fk[d];
              ONIKA_CU_ATOMIC_ADD( w.f[3*l+d] , t.fl[d] );
            }
          }
          if( cdbo_ik != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.Cdbo[qk] , cdbo_ik );
          for(int d=0;d<3;d++) if( fk[d] != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.f[3*k+d] , fk[d] );
        }
        ONIKA_CU_ATOMIC_ADD( w.Cdbopi[qj] , cdbopi );
        ONIKA_CU_ATOMIC_ADD( w.Cdbo[qj] , cdbo_ij );
        ONIKA_CU_ATOMIC_ADD( w.CdDelta[i] , cddelta );
        ONIKA_CU_ATOMIC_ADD( w.CdDelta[j] , cddelta );
        const double eh = 0.5 * ( e_tor + e_con );
        ONIKA_CU_ATOMIC_ADD( w.eatom[i] , eh );
        ONIKA_CU_ATOMIC_ADD( w.eatom[j] , eh );
        for(int d=0;d<3;d++)
        {
          ONIKA_CU_ATOMIC_ADD( w.f[3*i+d] , fi[d] );
          ONIKA_CU_ATOMIC_ADD( w.f[3*j+d] , fj[d] );
        }
        if( w.eterms != nullptr )
        {
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_TOR] , e_tor );
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_CON] , e_con );
        }
      }
    };

    // builds the list (grown and rebuilt if too short), then evaluates it; returns the number of entries
    template<class LaunchT>
    static inline size_t torsion_from_list( const WorkView& w, const ReaxFFParamsRO* P, bool per_bond, TorsionWork& tw, const LaunchT& pec )
    {
      const size_t width = per_bond ? 2 : 4;
      tw.counter.resize( 1, pec.gpu() );
      size_t cap = tw.list.size() / width, n = 0;
      if( cap == 0 ) { reactive::grow_device( tw.list, width * std::max( size_t(w.n) , size_t(1024) ) ); cap = tw.list.size() / width; }
      for(int pass=0;pass<2;pass++)
      {
        tw.counter.host()[0] = 0; tw.counter.to_device( 1 );
        pec.flat( w.n , TorsionListFunctor{ w, P, tw.list.data(), TorsionCounter(cap), tw.counter.data(), per_bond } , "reaxff_torsion_list" );
        tw.counter.to_host( 1 );
        n = size_t( tw.counter.host()[0] );
        if( n <= cap ) break;
        if( pass == 1 ) exanb::fatal_error() << "reaxff torsion list: " << n << " entries for " << cap << " after growing it" << std::endl;
        reactive::grow_device( tw.list, width * n ); cap = tw.list.size() / width;
      }
      if( per_bond ) pec.flat( n , TorsionBondFunctor{ w, P, tw.list.data() } , "reaxff_torsion" );
      else           pec.flat( n , TorsionQuadFunctor{ w, P, tw.list.data() } , "reaxff_torsion" );
      return n;
    }
  }
}

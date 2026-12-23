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

// ReaxFF bonded kernels on the flat atoms (owned + ghosts, reactive_bond_list.h; "local" = owned).
//   all atoms:   uncorrected and corrected bond orders, coordination, reverse bond derivatives, bond order forces
//   owned atoms: bond energy, over/under coordination and lone pair energies, angles, torsions, hydrogen bonds
// A pair seen from both rows is processed once (pair_skip). Forces go to owned and ghost atoms
// (update_force_energy_from_ghost afterwards). Units: kcal/mol, angstrom.

#include <exaStamp/reactive/reaxff_params.h>
#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_atoms.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/grid_algorithm.h>
#include <onika/cuda/cuda.h>
#include <onika/math/basic_types_operators.h>
#include <onika/memory/allocator.h>

#include <cmath>
#include <cstdint>

namespace exaStamp
{
  namespace reaxff
  {
    // energy terms: eb (bond), ea (over/under coordination), elp (lone pair), emol (0), ev (valence angle),
    // epen (penalty), ecoa (coalition), ehb, et (torsion), eco (conjugation)
    enum BondedTerm { E_BOND = 0, E_ATOM = 1, E_LP = 2, E_MOL = 3, E_VAL = 4, E_PEN = 5, E_COA = 6, E_HB = 7,
                      E_TOR = 8, E_CON = 9, N_BONDED_TERMS = 10 };

    // per-atom and per-bond work arrays, kept from step to step
    struct ReaxFFWork
    {
      // atoms
      onika::memory::CudaMMVector<double> x;          // [3n] positions, real frame
      onika::memory::CudaMMVector<int64_t> tag;       // [n] particle id
      onika::memory::CudaMMVector<char> local;        // [n] 1: owned
      onika::memory::CudaMMVector<double> f;          // [3n] forces (kcal/mol/ang), ghosts included
      onika::memory::CudaMMVector<double> eatom;      // [n]
      onika::memory::CudaMMVector<double> total_bo, Deltap, Deltap_boc, Delta, Delta_boc, Delta_lp, dDelta_lp, Delta_lp_temp, CdDelta;
      onika::memory::CudaMMVector<double> dDeltap_self; // [3n]
      onika::memory::CudaMMVector<double> sum_ovun;     // [3n]
      // bonds
      onika::memory::CudaMMVector<double> BO, BO_s, BO_pi, BO_pi2, dBOp, dln_BOp_pi, dln_BOp_pi2;
      onika::memory::CudaMMVector<double> C1dbo, C2dbo, C3dbo, C1dbopi, C2dbopi, C3dbopi, C4dbopi, C1dbopi2, C2dbopi2, C3dbopi2, C4dbopi2;
      onika::memory::CudaMMVector<double> Cdbo, Cdbopi, Cdbopi2;
      // energy terms (kcal/mol), reduced over the owned atoms
      onika::memory::CudaMMVector<double> eterms;
      reactive::BondList bonds;
      reactive::BondList hbonds;                      // owned or ghost H (p_hbond 1) -> acceptors (p_hbond 2) within hbond_cut
      long timestep = -1;                             // time step of the last evaluation (analysis operators check it)
      size_t n_atoms = 0;                             // flat atoms of the last evaluation (ghosts included)
      onika::memory::CudaMMVector<double> bo_band;    // [2 nt^2] KeepBond distance band (bond_distance_band)
      reactive::EllSubList bond_sub;                  // ELL candidates within the bond / hydrogen bond cutoffs + skin
      const ReaxFFParamsRO* bo_band_for = nullptr;    // parameters the band was computed for (with their cutoffs)
      double bo_band_key[3] = { -1.0, -1.0, -1.0 };   // bo_cut, bond_cut, tapered
    };

    // raw pointers of the work arrays, captured by the kernels
    struct WorkView
    {
      int n = 0;
      const int* type = nullptr;
      const int64_t* bo_first = nullptr;     // bond list offsets [n+1]
      const int* bo_list = nullptr;          // bond list neighbours
      const int* bo_rev = nullptr;
      const int64_t* hb_first = nullptr;     // hydrogen bond list offsets [n+1]
      const int* hb_list = nullptr;
      const double* x = nullptr;
      const int64_t* tag = nullptr;
      const char* local = nullptr;
      double* f = nullptr;
      double* eatom = nullptr;
      double *total_bo = nullptr, *Deltap = nullptr, *Deltap_boc = nullptr, *Delta = nullptr, *Delta_boc = nullptr, *Delta_lp = nullptr,
             *dDelta_lp = nullptr, *Delta_lp_temp = nullptr, *CdDelta = nullptr, *dDeltap_self = nullptr, *sum_ovun = nullptr;
      double *BO = nullptr, *BO_s = nullptr, *BO_pi = nullptr, *BO_pi2 = nullptr, *dBOp = nullptr, *dln_BOp_pi = nullptr, *dln_BOp_pi2 = nullptr;
      double *C1dbo = nullptr, *C2dbo = nullptr, *C3dbo = nullptr, *C1dbopi = nullptr, *C2dbopi = nullptr, *C3dbopi = nullptr, *C4dbopi = nullptr,
             *C1dbopi2 = nullptr, *C2dbopi2 = nullptr, *C3dbopi2 = nullptr, *C4dbopi2 = nullptr;
      double *Cdbo = nullptr, *Cdbopi = nullptr, *Cdbopi2 = nullptr;
      double* eterms = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline double xd(int i,int d) const { return x[3*i+d]; }

      // tag parity rule: true when the pair (i,j) is skipped from i's side
      ONIKA_HOST_DEVICE_FUNC inline bool pair_skip(int i, int j) const { return reactive::pair_skip( tag, x, i, j ); }
    };

    // uncorrected bond orders (compute_bo)
    ONIKA_HOST_DEVICE_FUNC inline void compute_bo( const ReaxFFParamsRO& P, double rij, int itype, int jtype,
                                                   double& BO_s, double& BO_pi, double& BO_pi2, double& C12, double& C34, double& C56 )
    {
      const TwoBody& t = P.tb( itype, jtype );
      if( P.atom_prm[itype].r_s > 0 && P.atom_prm[jtype].r_s > 0 )
      {
        C12 = t.p_bo1 * ( ( t.p_bo2 != 0 ) ? pow( rij / t.r_s, t.p_bo2 ) : 1.0 );
        BO_s = ( 1.0 + P.bo_cut ) * exp( C12 );
      } else BO_s = C12 = 0;
      if( P.atom_prm[itype].r_pi > 0 && P.atom_prm[jtype].r_pi > 0 )
      {
        C34 = t.p_bo3 * ( ( t.p_bo4 != 0 ) ? pow( rij / t.r_p, t.p_bo4 ) : 1.0 );
        BO_pi = exp( C34 );
      } else BO_pi = C34 = 0;
      if( P.atom_prm[itype].r_pi_pi > 0 && P.atom_prm[jtype].r_pi_pi > 0 )
      {
        C56 = t.p_bo5 * ( ( t.p_bo6 != 0 ) ? pow( rij / t.r_pp, t.p_bo6 ) : 1.0 );
        BO_pi2 = exp( C56 );
      } else BO_pi2 = C56 = 0;
    }

    // bond list filter: r <= bond_cut and BO' >= bo_cut; tapered: one of the components above
    // bo_cut (the others give a zero tapered bond order).
    // band (optional, bond_distance_band): per type pair, r^2 below which the filter is true and above which it is false,
    // the bond orders being decreasing in r; compute_bo only in between (a 2e-6 relative band around the cutoff
    // distance). Same answers, without evaluating the bond orders for every candidate within bond_cut: in a wavefront,
    // some candidate of some lane is within bond_cut at almost every step of the candidate loop.
    struct KeepBond
    {
      const ReaxFFParamsRO* P = nullptr;
      const double* band = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline bool operator () ( int itype, int jtype, double rsq ) const
      {
        if( rsq > P->bond_cut * P->bond_cut ) return false;
        if( band != nullptr )
        {
          const double* b = band + 2 * ( itype * P->nt + jtype );
          if( rsq < b[0] ) return true;
          if( rsq > b[1] ) return false;
        }
        double BO_s, BO_pi, BO_pi2, C12, C34, C56;
        compute_bo( *P, sqrt(rsq), itype, jtype, BO_s, BO_pi, BO_pi2, C12, C34, C56 );
        if( P->tapered ) return BO_s > P->bo_cut || BO_pi > P->bo_cut || BO_pi2 > P->bo_cut;
        return BO_s + BO_pi + BO_pi2 >= P->bo_cut;
      }
    };

    // KeepBond distance band of each type pair (host, from the device-addressable parameters): with the bond orders
    // decreasing in r (p_bo1,3,5 <= 0 and p_bo2,4,6 >= 0 for the components in use), the filter is true below a
    // distance r* and false above; r* by bisection on the filter itself, band [r* (1-1e-6), r* (1+1e-6)] (host and
    // device exp/pow differ by an ulp, a 1e-15 relative shift of r*). Other pairs: always the full test.
    inline void bond_distance_band( const ReaxFFParamsRO* P, onika::memory::CudaMMVector<double>& band )
    {
      const int nt = P->nt;
      const double rc = P->bond_cut, rmin = 1.0e-3;
      band.assign( 2 * size_t(nt) * nt, 0.0 );
      const KeepBond exact{ P, nullptr };
      for(int ti=0;ti<nt;ti++) for(int tj=0;tj<nt;tj++)
      {
        double* b = band.data() + 2 * ( ti * nt + tj );
        b[0] = -1.0; b[1] = 2.0 * rc * rc;     // no band: full test
        const SingleBody& ai = P->atom_prm[ti];
        const SingleBody& aj = P->atom_prm[tj];
        const TwoBody& t = P->tb( ti, tj );
        const bool mono = ( !( ai.r_s > 0 && aj.r_s > 0 ) || ( t.p_bo1 <= 0 && t.p_bo2 >= 0 && t.r_s > 0 ) )
                       && ( !( ai.r_pi > 0 && aj.r_pi > 0 ) || ( t.p_bo3 <= 0 && t.p_bo4 >= 0 && t.r_p > 0 ) )
                       && ( !( ai.r_pi_pi > 0 && aj.r_pi_pi > 0 ) || ( t.p_bo5 <= 0 && t.p_bo6 >= 0 && t.r_pp > 0 ) );
        if( ! mono || ! exact( ti, tj, rmin * rmin ) ) continue;
        if( exact( ti, tj, rc * rc ) ) { b[0] = 2.0 * rc * rc; continue; }   // true up to bond_cut
        double lo = rmin, hi = rc;              // exact(lo) true, exact(hi) false
        for(int it=0; it<200 && hi - lo > 1.0e-12 * hi; it++)
        {
          const double mid = 0.5 * ( lo + hi );
          if( exact( ti, tj, mid * mid ) ) lo = mid; else hi = mid;
        }
        const double r_lo = lo * ( 1.0 - 1.0e-6 ), r_hi = hi * ( 1.0 + 1.0e-6 );
        b[0] = r_lo * r_lo; b[1] = r_hi * r_hi;
      }
    }

    // hydrogen bond list filter: H (p_hbond 1) to acceptor (p_hbond 2) within hbond_cut
    struct KeepHBond
    {
      const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline bool operator () ( int itype, int jtype, double rsq ) const
      {
        return P->hbond_cut > 0.0 && rsq <= P->hbond_cut * P->hbond_cut && P->atom_prm[itype].p_hbond == 1 && P->atom_prm[jtype].p_hbond == 2;
      }
    };

    template<class CellsT> using GatherAtomsFunctor = reactive::GatherAtomsFunctor<CellsT>;

    // uncorrected bond orders BO', their derivatives, total_bo (all atoms)
    struct UncorrectedBondOrderFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        double dDeltap_self_i[3] = {0,0,0};
        double total_bo_i = 0;
        if( itype >= 0 )
        for(int64_t q=w.bo_first[i];q<w.bo_first[i+1];q++)
        {
          const int j = w.bo_list[q];
          const int jtype = w.type[j];
          double delij[3];
          for(int d=0;d<3;d++) delij[d] = w.xd(j,d) - w.xd(i,d);
          const double rsq = delij[0]*delij[0] + delij[1]*delij[1] + delij[2]*delij[2];
          const double rsq_inv = 1.0 / rsq;
          const double rij = sqrt( rsq );
          const TwoBody& t = P->tb( itype, jtype );
          double BO_s, BO_pi, BO_pi2, C12, C34, C56;
          compute_bo( *P, rij, itype, jtype, BO_s, BO_pi, BO_pi2, C12, C34, C56 );
          // d(component)/dr_ij = x' delij with x' = -x Cln
          double dBO_s = -BO_s * t.p_bo2 * C12 * rsq_inv;
          double dBO_pi = -BO_pi * t.p_bo4 * C34 * rsq_inv;
          double dBO_pi2 = -BO_pi2 * t.p_bo6 * C56 * rsq_inv;
          // standard form: BO_s - bo_cut (the shift of the sigma bond order)
          double shift = P->bo_cut;
          if( P->tapered )
          {
            // sigma: S(x) (x - bo_cut); pi, pipi: S(x) x; x' -> ( S(x) + (x - shift) S'(x) ) x'. Identical to the standard
            // form when all the switches are 1.
            const double xr = P->taper_bo * P->bo_cut;
            double dS, S;
            S = taper_up( BO_s, P->bo_cut, xr, dS );   dBO_s *= S + ( BO_s - P->bo_cut ) * dS; BO_s = S * ( BO_s - P->bo_cut );
            S = taper_up( BO_pi, P->bo_cut, xr, dS );  dBO_pi *= S + BO_pi * dS;               BO_pi *= S;
            S = taper_up( BO_pi2, P->bo_cut, xr, dS ); dBO_pi2 *= S + BO_pi2 * dS;             BO_pi2 *= S;
            shift = 0.0;
          }
          const double BO = BO_s + BO_pi + BO_pi2;
          w.BO_pi[q] = BO_pi;
          w.BO_pi2[q] = BO_pi2;
          const double dBOp = dBO_s + dBO_pi + dBO_pi2;
          for(int d=0;d<3;d++) dDeltap_self_i[d] += dBOp * delij[d];
          w.dln_BOp_pi[q] = dBO_pi;
          w.dln_BOp_pi2[q] = dBO_pi2;
          w.dBOp[q] = dBOp;
          w.BO[q] = BO - shift;
          w.BO_s[q] = BO_s - shift;
          total_bo_i += ( BO - shift );
        }
        for(int d=0;d<3;d++) w.dDeltap_self[3*i+d] = dDeltap_self_i[d];
        w.total_bo[i] = total_bo_i;
      }
    };

    struct DeltaPrimeFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        if( itype < 0 ) return;
        w.Deltap[i] = w.total_bo[i] - P->atom_prm[itype].valency;
        w.Deltap_boc[i] = w.total_bo[i] - P->atom_prm[itype].valency_val;
      }
    };

    // corrected bond orders and their derivative coefficients
    struct CorrectedBondOrderFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        w.CdDelta[i] = 0.0;
        if( itype < 0 ) { w.total_bo[i] = 0.0; return; }
        const double p_boc1 = P->general_prm[0];
        const double p_boc2 = P->general_prm[1];
        const double val_i = P->atom_prm[itype].valency;
        double total_bo = 0.0;
        for(int64_t q=w.bo_first[i];q<w.bo_first[i+1];q++)
        {
          const int j = w.bo_list[q];
          const int jtype = w.type[j];
          const double val_j = P->atom_prm[jtype].valency;
          const TwoBody& t = P->tb( itype, jtype );
          const double ovc = t.ovc, v13cor = t.v13cor, p_boc3 = t.p_boc3, p_boc4 = t.p_boc4, p_boc5 = t.p_boc5;

          if( ovc < 0.001 && v13cor < 0.001 )
          {
            w.C1dbo[q] = 1.0; w.C2dbo[q] = 0; w.C3dbo[q] = 0;
            w.C1dbopi[q] = 1.0; w.C2dbopi[q] = 0; w.C3dbopi[q] = 0; w.C4dbopi[q] = 0;
            w.C1dbopi2[q] = 1.0; w.C2dbopi2[q] = 0; w.C3dbopi2[q] = 0; w.C4dbopi2[q] = 0;
          }
          else
          {
            double f1, Cf1_ij, Cf1_ji;
            if( ovc >= 0.001 )
            {
              const double exp_p1i = exp( -p_boc1 * w.Deltap[i] );
              const double exp_p2i = exp( -p_boc2 * w.Deltap[i] );
              const double exp_p1j = exp( -p_boc1 * w.Deltap[j] );
              const double exp_p2j = exp( -p_boc2 * w.Deltap[j] );
              const double f2 = exp_p1i + exp_p1j;
              const double f3 = -1.0 / p_boc2 * log( 0.5 * ( exp_p2i + exp_p2j ) );
              f1 = 0.5 * ( ( val_i + f2 ) / ( val_i + f2 + f3 ) + ( val_j + f2 ) / ( val_j + f2 + f3 ) );
              const double u1_ij = val_i + f2 + f3;
              const double u1_ji = val_j + f2 + f3;
              const double Cf1A_ij = 0.5 * f3 * ( 1.0/(u1_ij*u1_ij) + 1.0/(u1_ji*u1_ji) );
              const double Cf1B_ij = -0.5 * ( (u1_ij - f3)/(u1_ij*u1_ij) + (u1_ji - f3)/(u1_ji*u1_ji) );
              Cf1_ij = 0.5 * ( -p_boc1 * exp_p1i / u1_ij - ( (val_i+f2) / (u1_ij*u1_ij) ) *
                               ( -p_boc1 * exp_p1i + exp_p2i / ( exp_p2i + exp_p2j ) ) +
                               -p_boc1 * exp_p1i / u1_ji - ( (val_j+f2) / (u1_ji*u1_ji) ) *
                               ( -p_boc1 * exp_p1i + exp_p2i / ( exp_p2i + exp_p2j ) ) );
              Cf1_ji = -Cf1A_ij * p_boc1 * exp_p1j + Cf1B_ij * exp_p2j / ( exp_p2i + exp_p2j );
            }
            else { f1 = 1.0; Cf1_ij = Cf1_ji = 0.0; }

            double f4, f5, f4f5, Cf45_ij, Cf45_ji;
            if( v13cor >= 0.001 )
            {
              const double exp_f4 = exp( -( p_boc4 * ( w.BO[q] * w.BO[q] ) - w.Deltap_boc[i] ) * p_boc3 + p_boc5 );
              const double exp_f5 = exp( -( p_boc4 * ( w.BO[q] * w.BO[q] ) - w.Deltap_boc[j] ) * p_boc3 + p_boc5 );
              f4 = 1. / ( 1. + exp_f4 );
              f5 = 1. / ( 1. + exp_f5 );
              f4f5 = f4 * f5;
              Cf45_ij = -f4 * exp_f4;
              Cf45_ji = -f5 * exp_f5;
            }
            else { f4 = f5 = f4f5 = 1.0; Cf45_ij = Cf45_ji = 0.0; }

            const double A0_ij = f1 * f4f5;
            const double A1_ij = -2 * p_boc3 * p_boc4 * w.BO[q] * ( Cf45_ij + Cf45_ji );
            const double A2_ij = Cf1_ij / f1 + p_boc3 * Cf45_ij;
            const double A2_ji = Cf1_ji / f1 + p_boc3 * Cf45_ji;
            const double A3_ij = A2_ij + Cf1_ij / f1;
            const double A3_ji = A2_ji + Cf1_ji / f1;

            w.BO[q] = w.BO[q] * A0_ij;
            w.BO_pi[q] = w.BO_pi[q] * A0_ij * f1;
            w.BO_pi2[q] = w.BO_pi2[q] * A0_ij * f1;
            w.BO_s[q] = w.BO[q] - ( w.BO_pi[q] + w.BO_pi2[q] );

            w.C1dbo[q] = A0_ij + w.BO[q] * A1_ij;
            w.C2dbo[q] = w.BO[q] * A2_ij;
            w.C3dbo[q] = w.BO[q] * A2_ji;
            w.C1dbopi[q] = f1*f1*f4*f5;
            w.C2dbopi[q] = w.BO_pi[q] * A1_ij;
            w.C3dbopi[q] = w.BO_pi[q] * A3_ij;
            w.C4dbopi[q] = w.BO_pi[q] * A3_ji;
            w.C1dbopi2[q] = f1*f1*f4*f5;
            w.C2dbopi2[q] = w.BO_pi2[q] * A1_ij;
            w.C3dbopi2[q] = w.BO_pi2[q] * A3_ij;
            w.C4dbopi2[q] = w.BO_pi2[q] * A3_ji;
          }

          if( ! P->tapered )
          {
            if( w.BO[q] < 1e-10 ) w.BO[q] = 0.0;
            if( w.BO_s[q] < 1e-10 ) w.BO_s[q] = 0.0;
            if( w.BO_pi[q] < 1e-10 ) w.BO_pi[q] = 0.0;
            if( w.BO_pi2[q] < 1e-10 ) w.BO_pi2[q] = 0.0;
          }
          total_bo += w.BO[q];
          w.Cdbo[q] = 0.0;
          w.Cdbopi[q] = 0.0;
          w.Cdbopi2[q] = 0.0;
        }
        w.total_bo[i] = total_bo;
      }
    };

    struct CoordinationFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        w.sum_ovun[3*i+1] = 0;
        w.sum_ovun[3*i+2] = 0;
        if( itype < 0 ) return;
        const SingleBody& s = P->atom_prm[itype];
        const double* general_prm = P->general_prm;
        w.Delta[i] = w.total_bo[i] - s.valency;
        const double Delta_e = w.total_bo[i] - s.valency_e;
        w.Delta_boc[i] = w.total_bo[i] - s.valency_boc;
        const double vlpex = Delta_e - 2.0 * (int)( Delta_e / 2.0 );
        const double explp1 = exp( -general_prm[15] * ( 2.0 + vlpex ) * ( 2.0 + vlpex ) );
        const double nlp = explp1 - (int)( Delta_e / 2.0 );
        w.Delta_lp[i] = s.nlp_opt - nlp;
        const double Clp = 2.0 * general_prm[15] * explp1 * ( 2.0 + vlpex );
        w.dDelta_lp[i] = Clp;
        if( s.mass > 21.0 )
        {
          const double nlp_temp = 0.5 * ( s.valency_e - s.valency );
          w.Delta_lp_temp[i] = s.nlp_opt - nlp_temp;
        }
        else w.Delta_lp_temp[i] = s.nlp_opt - nlp;
      }
    };

    // bond energy and terminal triple bond stabilisation (owned atoms)
    struct BondEnergyFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        if( !w.local[i] || itype < 0 ) return;
        const double* general_prm = P->general_prm;
        const double imass = P->atom_prm[itype].mass;
        double CdDelta_i = 0.0, ebond_sum = 0.0;
        for(int64_t q=w.bo_first[i];q<w.bo_first[i+1];q++)
        {
          const int j = w.bo_list[q];
          if( w.pair_skip( i, j ) ) continue;
          const int jtype = w.type[j];
          const double jmass = P->atom_prm[jtype].mass;
          const TwoBody& t = P->tb( itype, jtype );
          const double BO_i = w.BO[q], BO_s_i = w.BO_s[q], BO_pi_i = w.BO_pi[q], BO_pi2_i = w.BO_pi2[q];
          const double pow_BOs_be2 = ( BO_s_i == 0.0 ) ? 0.0 : pow( BO_s_i, t.p_be2 );
          const double exp_be12 = exp( t.p_be1 * ( 1.0 - pow_BOs_be2 ) );
          const double CEbo = -t.De_s * exp_be12 * ( 1.0 - t.p_be1 * t.p_be2 * pow_BOs_be2 );
          const double ebond = -t.De_s * BO_s_i * exp_be12 - t.De_p * BO_pi_i - t.De_pp * BO_pi2_i;
          w.Cdbo[q] += CEbo;
          w.Cdbopi[q] -= ( CEbo + t.De_p );
          w.Cdbopi2[q] -= ( CEbo + t.De_pp );

          double estriph = 0.0;
          if( BO_i >= 1.00 )
          {
            if( general_prm[37] == 2 || ( imass == 12.0000 && jmass == 15.9990 ) || ( jmass == 12.0000 && imass == 15.9990 ) )
            {
              const double exphu = exp( -general_prm[7] * ( BO_i - 2.50 ) * ( BO_i - 2.50 ) );
              const double exphua1 = exp( -general_prm[3] * ( w.total_bo[i] - BO_i ) );
              const double exphub1 = exp( -general_prm[3] * ( w.total_bo[j] - BO_i ) );
              const double exphuov = exp( general_prm[4] * ( w.Delta[i] + w.Delta[j] ) );
              const double hulpov = 1.0 / ( 1.0 + 25.0 * exphuov );
              estriph = general_prm[10] * exphu * hulpov * ( exphua1 + exphub1 );
              const double decobdbo = general_prm[10] * exphu * hulpov * ( exphua1 + exphub1 ) * ( general_prm[3] - 2.0 * general_prm[7] * ( BO_i - 2.50 ) );
              const double decobdboua = -general_prm[10] * exphu * hulpov * ( general_prm[3]*exphua1 + 25.0*general_prm[4]*exphuov*hulpov*( exphua1 + exphub1 ) );
              const double decobdboub = -general_prm[10] * exphu * hulpov * ( general_prm[3]*exphub1 + 25.0*general_prm[4]*exphuov*hulpov*( exphua1 + exphub1 ) );
              w.Cdbo[q] += decobdbo;
              CdDelta_i += decobdboua;
              ONIKA_CU_ATOMIC_ADD( w.CdDelta[j] , decobdboub );
            }
          }
          const double eng = ebond + estriph;
          ebond_sum += eng;
          ONIKA_CU_ATOMIC_ADD( w.eatom[i] , 0.5 * eng );
          ONIKA_CU_ATOMIC_ADD( w.eatom[j] , 0.5 * eng );
        }
        ONIKA_CU_ATOMIC_ADD( w.CdDelta[i] , CdDelta_i );
        if( w.eterms != nullptr ) ONIKA_CU_ATOMIC_ADD( w.eterms[E_BOND] , ebond_sum );
      }
    };

    // sums of the over/under coordination terms (owned atoms)
    struct OverUnderSumsFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        if( !w.local[i] || itype < 0 ) return;
        const double dfvl = ( P->atom_prm[itype].mass > 21.0 ) ? 0.0 : 1.0;
        double sum_ovun1 = 0.0, sum_ovun2 = 0.0;
        for(int64_t q=w.bo_first[i];q<w.bo_first[i+1];q++)
        {
          const int j = w.bo_list[q];
          const TwoBody& t = P->tb( itype, w.type[j] );
          sum_ovun1 += t.p_ovun1 * t.De_s * w.BO[q];
          sum_ovun2 += ( w.Delta[j] - dfvl * w.Delta_lp_temp[j] ) * ( w.BO_pi[q] + w.BO_pi2[q] );
        }
        w.sum_ovun[3*i+1] += sum_ovun1;
        w.sum_ovun[3*i+2] += sum_ovun2;
      }
    };

    // lone pair, over and under coordination energies and their derivatives (owned atoms)
    struct CoordinationEnergyFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        if( !w.local[i] || itype < 0 ) return;
        const double* general_prm = P->general_prm;
        const SingleBody& si = P->atom_prm[itype];
        const double imass = si.mass;
        const double val_i = si.valency;
        const double dfvl = ( imass > 21.0 ) ? 0.0 : 1.0;
        const bool enobonds = P->enobondsflag != 0;
        const double p_lp3 = general_prm[5];
        const double p_ovun2 = si.p_ovun2;
        const double p_ovun3 = general_prm[32];
        const double p_ovun4 = general_prm[31];
        const double p_ovun5 = si.p_ovun5;
        const double p_ovun6 = general_prm[6];
        const double p_ovun7 = general_prm[8];
        const double p_ovun8 = general_prm[9];
        const double sum_ovun1 = w.sum_ovun[3*i+1];
        const double sum_ovun2 = w.sum_ovun[3*i+2];

        // lone pair
        const double p_lp2 = si.p_lp2;
        const double expvd2 = exp( -75.0 * w.Delta_lp[i] );
        const double inv_expvd2 = 1.0 / ( 1.0 + expvd2 );
        const int64_t numbonds = w.bo_first[i+1] - w.bo_first[i];
        double e_lp = 0.0;
        if( numbonds > 0 || enobonds ) e_lp = p_lp2 * w.Delta_lp[i] * inv_expvd2;
        const double dElp = p_lp2 * inv_expvd2 + 75.0 * p_lp2 * w.Delta_lp[i] * expvd2 * inv_expvd2*inv_expvd2;
        const double CElp = dElp * w.dDelta_lp[i];
        double CdDelta_self = 0.0;
        if( numbonds > 0 || enobonds ) CdDelta_self += CElp;

        // over coordination
        const double exp_ovun1 = p_ovun3 * exp( p_ovun4 * sum_ovun2 );
        const double inv_exp_ovun1 = 1.0 / ( 1 + exp_ovun1 );
        const double Delta_lpcorr = w.Delta[i] - ( dfvl * w.Delta_lp_temp[i] ) * inv_exp_ovun1;
        const double exp_ovun2 = exp( p_ovun2 * Delta_lpcorr );
        const double inv_exp_ovun2 = 1.0 / ( 1.0 + exp_ovun2 );
        const double DlpVi = 1.0 / ( Delta_lpcorr + val_i + 1e-8 );
        const double CEover1 = Delta_lpcorr * DlpVi * inv_exp_ovun2;
        const double e_ov = sum_ovun1 * CEover1;
        const double CEover2 = sum_ovun1 * DlpVi * inv_exp_ovun2 * ( 1.0 - Delta_lpcorr * ( DlpVi + p_ovun2 * exp_ovun2 * inv_exp_ovun2 ) );
        const double CEover3 = CEover2 * ( 1.0 - dfvl * w.dDelta_lp[i] * inv_exp_ovun1 );
        const double CEover4 = CEover2 * ( dfvl * w.Delta_lp_temp[i] ) * p_ovun4 * exp_ovun1 * inv_exp_ovun1 * inv_exp_ovun1;

        // under coordination
        const double exp_ovun2n = 1.0 / exp_ovun2;
        const double exp_ovun6 = exp( p_ovun6 * Delta_lpcorr );
        const double exp_ovun8 = p_ovun7 * exp( p_ovun8 * sum_ovun2 );
        const double inv_exp_ovun2n = 1.0 / ( 1.0 + exp_ovun2n );
        const double inv_exp_ovun8 = 1.0 / ( 1.0 + exp_ovun8 );
        double e_un = 0;
        if( numbonds > 0 || enobonds ) e_un = -p_ovun5 * ( 1.0 - exp_ovun6 ) * inv_exp_ovun2n * inv_exp_ovun8;
        const double CEunder1 = inv_exp_ovun2n * ( p_ovun5 * p_ovun6 * exp_ovun6 * inv_exp_ovun8 + p_ovun2 * e_un * exp_ovun2n );
        const double CEunder2 = -e_un * p_ovun8 * exp_ovun8 * inv_exp_ovun8;
        const double CEunder3 = CEunder1 * ( 1.0 - dfvl * w.dDelta_lp[i] * inv_exp_ovun1 );
        const double CEunder4 = CEunder1 * ( dfvl * w.Delta_lp_temp[i] ) * p_ovun4 * exp_ovun1 * inv_exp_ovun1 * inv_exp_ovun1 + CEunder2;

        double e_lp_sum = e_lp;
        ONIKA_CU_ATOMIC_ADD( w.eatom[i] , e_lp + e_ov + e_un );

        CdDelta_self += CEover3;
        if( numbonds > 0 || enobonds ) CdDelta_self += CEunder3;

        double CdDelta_i = 0.0;
        for(int64_t q=w.bo_first[i];q<w.bo_first[i+1];q++)
        {
          const int j = w.bo_list[q];
          const int jtype = w.type[j];
          const double jmass = P->atom_prm[jtype].mass;
          const TwoBody& t = P->tb( itype, jtype );

          // multibody lone pair: correction for C2
          if( p_lp3 > 0.001 && imass == 12.0 && jmass == 12.0 )
          {
            const double Di = w.Delta[i];
            const double vov3 = w.BO[q] - Di - 0.040 * pow( Di, 4.0 );
            if( vov3 > 3.0 )
            {
              const double e_lph = p_lp3 * ( vov3 - 3.0 ) * ( vov3 - 3.0 );
              const double deahu2dbo = 2.0 * p_lp3 * ( vov3 - 3.0 );
              const double deahu2dsbo = 2.0 * p_lp3 * ( vov3 - 3.0 ) * ( -1.0 - 0.16 * pow( Di, 3.0 ) );
              w.Cdbo[q] += deahu2dbo;
              CdDelta_i += deahu2dsbo;
              e_lp_sum += e_lph;
              ONIKA_CU_ATOMIC_ADD( w.eatom[i] , 0.5 * e_lph );
              ONIKA_CU_ATOMIC_ADD( w.eatom[j] , 0.5 * e_lph );
            }
          }

          // over/under coordination forces merged together
          ONIKA_CU_ATOMIC_ADD( w.CdDelta[j] , ( CEover4 + CEunder4 ) * ( 1.0 - dfvl * w.dDelta_lp[j] ) * ( w.BO_pi[q] + w.BO_pi2[q] ) );
          w.Cdbo[q] += CEover1 * t.p_ovun1 * t.De_s;
          w.Cdbopi[q] += ( CEover4 + CEunder4 ) * ( w.Delta[j] - dfvl * w.Delta_lp_temp[j] );
          w.Cdbopi2[q] += ( CEover4 + CEunder4 ) * ( w.Delta[j] - dfvl * w.Delta_lp_temp[j] );
        }
        ONIKA_CU_ATOMIC_ADD( w.CdDelta[i] , CdDelta_self + CdDelta_i );

        if( w.eterms != nullptr )
        {
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_LP] , e_lp_sum );
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_ATOM] , e_ov + e_un );
        }
      }
    };

    // Valence angle, penalty and coalition energies, one thread per owned central atom i, angles j-i-k over its bond
    // pairs (k after j), all the parameter sets of a triplet.
    struct ValenceAngleFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        if( !w.local[i] || itype < 0 ) return;
        const double* general_prm = P->general_prm;
        const SingleBody& si = P->atom_prm[itype];
        const int64_t b0 = w.bo_first[i], b1 = w.bo_first[i+1];

        // compute_angular_sbo
        const double p_val8 = general_prm[33];
        const double p_val9 = general_prm[16];
        double SBOp = 0.0, prod_SBO = 1.0;
        for(int64_t q=b0;q<b1;q++)
        {
          const double bo_ij = w.BO[q];
          SBOp += ( w.BO_pi[q] + w.BO_pi2[q] );
          double temp = bo_ij * bo_ij;
          temp *= temp;
          temp *= temp;
          prod_SBO *= exp( -temp );
        }
        double vlpadj, dSBO2;
        const double Delta_e = w.total_bo[i] - si.valency_e;
        const double vlpex = Delta_e - 2.0 * (int)( Delta_e / 2.0 );
        const double explp1 = exp( -general_prm[15] * ( 2.0 + vlpex ) * ( 2.0 + vlpex ) );
        const double nlp = explp1 - (int)( Delta_e / 2.0 );
        if( vlpex >= 0.0 ) { vlpadj = 0.0; dSBO2 = prod_SBO - 1.0; }
        else { vlpadj = nlp; dSBO2 = ( prod_SBO - 1.0 ) * ( 1.0 - p_val8 * w.dDelta_lp[i] ); }
        const double SBO = SBOp + ( 1.0 - prod_SBO ) * ( -w.Delta_boc[i] - p_val8 * vlpadj );
        const double dSBO1 = -8.0 * prod_SBO * ( w.Delta_boc[i] + p_val8 * vlpadj );
        double SBO2, CSBO2;
        if( SBO <= 0.0 ) { SBO2 = 0.0; CSBO2 = 0.0; }
        else if( SBO > 0.0 && SBO <= 1.0 ) { SBO2 = pow( SBO, p_val9 ); CSBO2 = p_val9 * pow( SBO, p_val9 - 1.0 ); }
        else if( SBO > 1.0 && SBO < 2.0 ) { SBO2 = 2.0 - pow( 2.0 - SBO, p_val9 ); CSBO2 = p_val9 * pow( 2.0 - SBO, p_val9 - 1.0 ); }
        else { SBO2 = 2.0; CSBO2 = 0.0; }

        const double p_val6 = general_prm[14], p_val10 = general_prm[17];
        const double p_pen2 = general_prm[19], p_pen3 = general_prm[20], p_pen4 = general_prm[21];
        const double p_coa2 = general_prm[2], p_coa3 = general_prm[38], p_coa4 = general_prm[30];
        const double p_val3 = si.p_val3, p_val5 = si.p_val5;
        const double Delta_val = w.total_bo[i] - si.valency_val;
        const double expval6 = exp( p_val6 * w.Delta_boc[i] );
        const double thb_cut = P->thb_cut, thb_cutsq = P->thb_cutsq;
        const bool tapered = P->tapered;
        const double thb_xr = P->taper_bo * thb_cut;

        // terms of the central atom alone
        const double Delta_boc_i = w.Delta_boc[i];
        const double exp_sbo = exp( -p_val10 * ( 2.0 - SBO2 ) );
        const double exp_pen3 = exp( -p_pen3 * w.Delta[i] );
        const double exp_pen4 = exp( p_pen4 * w.Delta[i] );
        const double trm_pen34 = 1.0 + exp_pen3 + exp_pen4;
        const double f9_Dj = ( 2.0 + exp_pen3 ) / trm_pen34;
        const double Cf9j = ( -p_pen3 * exp_pen3 * trm_pen34 - ( 2.0 + exp_pen3 ) * ( -p_pen3 * exp_pen3 + p_pen4 * exp_pen4 ) ) / ( trm_pen34*trm_pen34 );
        const double exp_coa2 = exp( p_coa2 * Delta_val );

        double CdDelta_i = 0.0, fitmp[3] = {0,0,0}, sum_CEval5 = 0.0, sum_CEval6 = 0.0;
        double e_ang_sum = 0.0, e_pen_sum = 0.0, e_coa_sum = 0.0;

        for(int64_t qj=b0;qj<b1;qj++)
        {
          const int j = w.bo_list[qj];
          const double bo_ij = w.BO[qj];
          if( bo_ij <= thb_cut ) continue;
          const int jtype = w.type[j];
          double delij[3];
          for(int d=0;d<3;d++) delij[d] = w.xd(j,d) - w.xd(i,d);
          const double rsqij = delij[0]*delij[0] + delij[1]*delij[1] + delij[2]*delij[2];
          const double rij = sqrt( rsqij );
          const double BOA_ij = bo_ij - thb_cut;
          double dS_ij = 0.0;
          const double S_ij = tapered ? taper_up( bo_ij, thb_cut, thb_xr, dS_ij ) : 1.0;
          // terms of the bond ij alone
          const double tbj = w.total_bo[j] - BOA_ij;
          const double exp_pen2ij = exp( -p_pen2 * ( BOA_ij - 2.0 ) * ( BOA_ij - 2.0 ) );
          const double exp_coaij = exp( -p_coa3 * tbj * tbj - p_coa4 * ( BOA_ij - 1.5 ) * ( BOA_ij - 1.5 ) );
          const double log_ij = log( BOA_ij );
          double fj[3] = {0,0,0}, CdDelta_j = 0.0;       // force and CdDelta of j, over the angles j-i-k of this bond

          for(int64_t qk=qj+1;qk<b1;qk++)
          {
            const int k = w.bo_list[qk];
            if( k == j ) continue;
            const double bo_ik = w.BO[qk];
            if( bo_ij <= thb_cut || bo_ik <= thb_cut ) continue;
            if( ( !tapered || P->taper_products ) && bo_ij * bo_ik <= thb_cutsq ) continue;
            double dS_ik = 0.0;
            const double S_ik = tapered ? taper_up( bo_ik, thb_cut, thb_xr, dS_ik ) : 1.0;
            // tapered: energy x S(BO_ij) S(BO_ik) [ x S(BO_ij BO_ik) over thb_cutsq .. (1+taper_bo) thb_cutsq ]
            double dSp = 0.0;
            const double Sp = ( tapered && P->taper_products ) ? taper_up( bo_ij * bo_ik, thb_cutsq, P->taper_bo * thb_cutsq, dSp ) : 1.0;
            const double sw = S_ij * S_ik * Sp;
            const double dsw_ij = dS_ij * S_ik * Sp + S_ij * S_ik * dSp * bo_ik;   // d sw / d BO_ij
            const double dsw_ik = S_ij * dS_ik * Sp + S_ij * S_ik * dSp * bo_ij;
            const int ktype = w.type[k];
            const ThreeBody& th = P->th( jtype, itype, ktype );

            double delik[3];
            for(int d=0;d<3;d++) delik[d] = w.xd(k,d) - w.xd(i,d);
            const double rsqik = delik[0]*delik[0] + delik[1]*delik[1] + delik[2]*delik[2];
            const double rik = sqrt( rsqik );
            const double BOA_ik = bo_ik - thb_cut;

            double cos_theta = ( delij[0]*delik[0] + delij[1]*delik[1] + delij[2]*delik[2] ) / ( rij * rik );
            if( cos_theta > 1.0 ) cos_theta = 1.0;
            if( cos_theta < -1.0 ) cos_theta = -1.0;
            const double theta = acos( cos_theta );
            const double inv_dists = 1.0 / ( rij * rik );
            const double Cdot_inv3 = cos_theta * inv_dists * inv_dists;
            double dcos_theta_di[3], dcos_theta_dj[3], dcos_theta_dk[3];
            for(int t=0;t<3;t++)
            {
              dcos_theta_di[t] = -( delik[t] + delij[t] ) * inv_dists + Cdot_inv3 * ( rsqik * delij[t] + rsqij * delik[t] );
              dcos_theta_dj[t] = delik[t] * inv_dists - Cdot_inv3 * rsqik * delij[t];
              dcos_theta_dk[t] = delij[t] * inv_dists - Cdot_inv3 * rsqij * delik[t];
            }
            double sin_theta = sqrt( ( 1.0 - cos_theta ) * ( 1.0 + cos_theta ) );
            if( sin_theta < 1.0e-5 ) sin_theta = 1.0e-5;
            // terms of the bond ik alone
            const double tbk = w.total_bo[k] - BOA_ik;
            const double exp_pen2jk = exp( -p_pen2 * ( BOA_ik - 2.0 ) * ( BOA_ik - 2.0 ) );
            const double exp_coaik = exp( -p_coa3 * tbk * tbk - p_coa4 * ( BOA_ik - 1.5 ) * ( BOA_ik - 1.5 ) );
            const double log_ik = log( BOA_ik );

            for(int cnt=0;cnt<th.cnt;cnt++)
            {
              const ThreeBodyParam& tp = th.prm[cnt];
              if( fabs( tp.p_val1 ) <= 0.001 ) continue;
              const double p_val1 = tp.p_val1, p_val2 = tp.p_val2, p_val4 = tp.p_val4, p_val7 = tp.p_val7, theta_00 = tp.theta_00;

              // angle energy
              const double pow_ij = exp( p_val4 * log_ij );        // BOA_ij^p_val4, BOA_ij > 0
              const double exp3ij = exp( -p_val3 * pow_ij );
              const double f7_ij = 1.0 - exp3ij;
              const double Cf7ij = p_val3 * p_val4 * ( pow_ij / BOA_ij ) * exp3ij;
              const double pow_ik = exp( p_val4 * log_ik );
              const double exp3jk = exp( -p_val3 * pow_ik );
              const double f7_jk = 1.0 - exp3jk;
              const double Cf7jk = p_val3 * p_val4 * ( pow_ik / BOA_ik ) * exp3jk;
              const double expval7 = exp( -p_val7 * Delta_boc_i );
              const double trm8 = 1.0 + expval6 + expval7;
              const double f8_Dj = p_val5 - ( ( p_val5 - 1.0 ) * ( 2.0 + expval6 ) / trm8 );
              const double Cf8j = ( ( 1.0 - p_val5 ) / ( trm8*trm8 ) ) * ( p_val6 * expval6 * trm8 - ( 2.0 + expval6 ) * ( p_val6*expval6 - p_val7*expval7 ) );
              double theta_0 = 180.0 - theta_00 * ( 1.0 - exp_sbo );
              theta_0 = theta_0 * REAXFF_PI / 180.0;
              const double expval2theta = exp( -p_val2 * ( theta_0 - theta ) * ( theta_0 - theta ) );
              const double expval12theta = ( p_val1 >= 0 ) ? p_val1 * ( 1.0 - expval2theta ) : p_val1 * -expval2theta;
              const double CEval1 = Cf7ij * f7_jk * f8_Dj * expval12theta;
              const double CEval2 = Cf7jk * f7_ij * f8_Dj * expval12theta;
              const double CEval3 = Cf8j * f7_ij * f7_jk * expval12theta;
              const double CEval4 = -2.0 * p_val1 * p_val2 * f7_ij * f7_jk * f8_Dj * expval2theta * ( theta_0 - theta );
              const double Ctheta_0 = p_val10 * theta_00 * REAXFF_PI / 180.0 * exp_sbo;
              const double CEval5 = -CEval4 * Ctheta_0 * CSBO2;
              const double CEval6 = CEval5 * dSBO1;
              const double CEval7 = CEval5 * dSBO2;
              const double CEval8 = -CEval4 / sin_theta;
              const double e_ang = f7_ij * f7_jk * f8_Dj * expval12theta;

              // penalty energy
              const double p_pen1 = tp.p_pen1;
              const double e_pen = p_pen1 * f9_Dj * exp_pen2ij * exp_pen2jk;
              const double CEpen1 = e_pen * Cf9j / f9_Dj;
              const double temp = -2.0 * p_pen2 * e_pen;
              const double CEpen2 = temp * ( BOA_ij - 2.0 );
              const double CEpen3 = temp * ( BOA_ik - 2.0 );

              // coalition energy
              const double p_coa1 = tp.p_coa1;
              const double e_coa = p_coa1 / ( 1. + exp_coa2 ) * exp_coaij * exp_coaik;
              const double CEcoa1 = -2 * p_coa4 * ( BOA_ij - 1.5 ) * e_coa;
              const double CEcoa2 = -2 * p_coa4 * ( BOA_ik - 1.5 ) * e_coa;
              const double CEcoa3 = -p_coa2 * exp_coa2 * e_coa / ( 1 + exp_coa2 );
              const double CEcoa4 = -2 * p_coa3 * tbj * e_coa;
              const double CEcoa5 = -2 * p_coa3 * tbk * e_coa;

              // derivatives (row of i: this thread only); tapered: every term x sw, plus E dsw/dBO
              const double eng0 = e_ang + e_pen + e_coa;
              w.Cdbo[qj] += sw * ( CEval1 + CEpen2 + ( CEcoa1 - CEcoa4 ) ) + ( tapered ? eng0 * dsw_ij : 0.0 );
              w.Cdbo[qk] += sw * ( CEval2 + CEpen3 + ( CEcoa2 - CEcoa5 ) ) + ( tapered ? eng0 * dsw_ik : 0.0 );
              CdDelta_i += sw * ( ( CEval3 + CEval7 ) + CEpen1 + CEcoa3 );
              CdDelta_j += sw * CEcoa4;
              ONIKA_CU_ATOMIC_ADD( w.CdDelta[k] , sw * CEcoa5 );
              const double sCEval8 = sw * CEval8;
              sum_CEval5 += sw * CEval5; sum_CEval6 += sw * CEval6;
              for(int d=0;d<3;d++)
              {
                fitmp[d] -= sCEval8 * dcos_theta_di[d];
                fj[d] -= sCEval8 * dcos_theta_dj[d];
                ONIKA_CU_ATOMIC_ADD( w.f[3*k+d] , -sCEval8 * dcos_theta_dk[d] );
              }
              e_ang_sum += sw * e_ang; e_pen_sum += sw * e_pen; e_coa_sum += sw * e_coa;
            }
          }
          ONIKA_CU_ATOMIC_ADD( w.CdDelta[j] , CdDelta_j );
          for(int d=0;d<3;d++) ONIKA_CU_ATOMIC_ADD( w.f[3*j+d] , fj[d] );
        }
        // derivatives through SBO: the same factors for every angle of i, on each bond of i
        if( sum_CEval5 != 0.0 || sum_CEval6 != 0.0 )
          for(int64_t ql=b0;ql<b1;ql++)
          {
            const double temp_bo_jt = w.BO[ql];
            const double t3 = temp_bo_jt * temp_bo_jt * temp_bo_jt;
            w.Cdbo[ql] += sum_CEval6 * ( t3 * t3 * temp_bo_jt );
            w.Cdbopi[ql] += sum_CEval5;
            w.Cdbopi2[ql] += sum_CEval5;
          }
        // per-atom energy: the angle, penalty and coalition energies go to the central atom i
        ONIKA_CU_ATOMIC_ADD( w.eatom[i] , e_ang_sum + e_pen_sum + e_coa_sum );
        ONIKA_CU_ATOMIC_ADD( w.CdDelta[i] , CdDelta_i );
        for(int d=0;d<3;d++) ONIKA_CU_ATOMIC_ADD( w.f[3*i+d] , fitmp[d] );
        if( w.eterms != nullptr )
        {
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_VAL] , e_ang_sum );
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_PEN] , e_pen_sum );
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_COA] , e_coa_sum );
        }
      }
    };

    // Torsion and 4-body conjugation energies: one thread per owned
    // atom i, central bonds i-j processed once (tag parity rule), dihedrals k-i-j-l. Derivatives of other atoms' rows
    // (Cdbo(j,l)) are written by atomics.
    struct TorsionFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        if( !w.local[i] || itype < 0 ) return;
        const double* general_prm = P->general_prm;
        const double p_tor2 = general_prm[23], p_tor3 = general_prm[24], p_tor4 = general_prm[25], p_cot2 = general_prm[27];
        const double thb_cut = P->thb_cut;
        const bool tapered = P->tapered;
        const double thb_xr = P->taper_bo * thb_cut;
        const int64_t b0 = w.bo_first[i], b1 = w.bo_first[i+1];
        const double Delta_i = w.Delta_boc[i];
        double e_tor_sum = 0.0, e_con_sum = 0.0;
        // contributions to i (and below to j, k) summed in registers, added once: 4 atomics per quadruple instead of 20
        double acc_CdDelta_i = 0.0, acc_eatom_i = 0.0, acc_fi[3] = { 0.0, 0.0, 0.0 };

        for(int64_t qj=b0;qj<b1;qj++)
        {
          const int j = w.bo_list[qj];
          if( w.pair_skip( i, j ) ) continue;
          const double bo_ij = w.BO[qj];
          if( bo_ij < thb_cut ) continue;
          const int jtype = w.type[j];
          double delij[3];
          for(int d=0;d<3;d++) delij[d] = w.xd(j,d) - w.xd(i,d);
          const double rsqij = delij[0]*delij[0] + delij[1]*delij[1] + delij[2]*delij[2];
          const double rij = sqrt( rsqij );
          const double BOA_ij = bo_ij - thb_cut;
          double dS_ij = 0.0;
          const double S_ij = tapered ? taper_up( bo_ij, thb_cut, thb_xr, dS_ij ) : 1.0;
          const double Delta_j = w.Delta_boc[j];
          const double exp_tor2_ij = exp( -p_tor2 * BOA_ij );
          const double exp_cot2_ij = exp( -p_cot2 * ( BOA_ij - 1.5 ) * ( BOA_ij - 1.5 ) );
          const double exp_tor3_DiDj = exp( -p_tor3 * ( Delta_i + Delta_j ) );
          const double exp_tor4_DiDj = exp( p_tor4 * ( Delta_i + Delta_j ) );
          const double exp_tor34_inv = 1.0 / ( 1.0 + exp_tor3_DiDj + exp_tor4_DiDj );
          const double f11_DiDj = ( 2.0 + exp_tor3_DiDj ) * exp_tor34_inv;
          const int64_t l0 = w.bo_first[j], l1 = w.bo_first[j+1];
          double acc_Cdbopi_qj = 0.0, acc_Cdbo_qj = 0.0, acc_CdDelta_j = 0.0, acc_eatom_j = 0.0, acc_fj[3] = { 0.0, 0.0, 0.0 };

          for(int64_t qk=b0;qk<b1;qk++)
          {
            const int k = w.bo_list[qk];
            if( k == j ) continue;
            const double bo_ik = w.BO[qk];
            if( bo_ik < thb_cut ) continue;
            const int ktype = w.type[k];
            const double BOA_ik = bo_ik - thb_cut;
            double dS_ik = 0.0;
            const double S_ik = tapered ? taper_up( bo_ik, thb_cut, thb_xr, dS_ik ) : 1.0;
            double delik[3];
            for(int d=0;d<3;d++) delik[d] = w.xd(k,d) - w.xd(i,d);
            const double rsqik = delik[0]*delik[0] + delik[1]*delik[1] + delik[2]*delik[2];
            const double rik = sqrt( rsqik );

            double cos_ijk = ( delij[0]*delik[0] + delij[1]*delik[1] + delij[2]*delik[2] ) / ( rij * rik );
            if( cos_ijk > 1.0 ) cos_ijk = 1.0;
            if( cos_ijk < -1.0 ) cos_ijk = -1.0;
            const double theta_ijk = acos( cos_ijk );
            const double inv_dists = 1.0 / ( rij * rik );
            const double cos_ijk_tmp = cos_ijk / ( ( rij*rik ) * ( rij*rik ) );
            double dcos_ijk_di[3], dcos_ijk_dj[3], dcos_ijk_dk[3];
            for(int d=0;d<3;d++)
            {
              dcos_ijk_di[d] = -( delik[d] + delij[d] ) * inv_dists + cos_ijk_tmp * ( rsqik * delij[d] + rsqij * delik[d] );
              dcos_ijk_dj[d] = delik[d] * inv_dists - cos_ijk_tmp * rsqik * delij[d];
              dcos_ijk_dk[d] = delij[d] * inv_dists - cos_ijk_tmp * rsqij * delik[d];
            }
            const double sin_ijk = sin( theta_ijk );
            double tan_ijk_i;
            if( sin_ijk >= 0 && sin_ijk <= SINE_MIN ) tan_ijk_i = cos_ijk / SINE_MIN;
            else if( sin_ijk <= 0 && sin_ijk >= -SINE_MIN ) tan_ijk_i = -cos_ijk / SINE_MIN;
            else tan_ijk_i = cos_ijk / sin_ijk;
            const double exp_tor2_ik = exp( -p_tor2 * BOA_ik );
            const double exp_cot2_ik = exp( -p_cot2 * ( BOA_ik - 1.5 ) * ( BOA_ik - 1.5 ) );

            double acc_Cdbo_qk = 0.0, acc_fk[3] = { 0.0, 0.0, 0.0 };
            for(int64_t ql=l0;ql<l1;ql++)
            {
              const int l = w.bo_list[ql];
              if( l == i ) continue;
              const double bo_jl = w.BO[ql];
              if( l == k || bo_jl < thb_cut ) continue;
              if( ( !tapered || P->taper_products ) && bo_ij*bo_ik*bo_jl < thb_cut ) continue;
              double dS_jl = 0.0;
              const double S_jl = tapered ? taper_up( bo_jl, thb_cut, thb_xr, dS_jl ) : 1.0;
              // tapered: energy x S(BO_ij) S(BO_ik) S(BO_jl) [ x S(BO_ij BO_ik BO_jl) over thb_cut .. (1+taper_bo) thb_cut ]
              double dSp = 0.0;
              const double Sp = ( tapered && P->taper_products ) ? taper_up( bo_ij*bo_ik*bo_jl, thb_cut, thb_xr, dSp ) : 1.0;
              const double S3 = S_ij * S_ik * S_jl;
              const double sw = S3 * Sp;
              const double dsw_ij = dS_ij * S_ik * S_jl * Sp + S3 * dSp * bo_ik * bo_jl;
              const double dsw_ik = S_ij * dS_ik * S_jl * Sp + S3 * dSp * bo_ij * bo_jl;
              const double dsw_jl = S_ij * S_ik * dS_jl * Sp + S3 * dSp * bo_ij * bo_ik;
              const int ltype = w.type[l];

              double deljl[3], dellk[3];
              for(int d=0;d<3;d++) deljl[d] = w.xd(l,d) - w.xd(j,d);
              const double rsqjl = deljl[0]*deljl[0] + deljl[1]*deljl[1] + deljl[2]*deljl[2];
              const double rjl = sqrt( rsqjl );
              const double BOA_jl = bo_jl - thb_cut;

              double cos_jil = -( delij[0]*deljl[0] + delij[1]*deljl[1] + delij[2]*deljl[2] ) / ( rij * rjl );
              if( cos_jil > 1.0 ) cos_jil = 1.0;
              if( cos_jil < -1.0 ) cos_jil = -1.0;
              const double theta_jil = acos( cos_jil );
              const double inv_distjl = 1.0 / ( rij * rjl );
              const double cos_jil_tmp = cos_jil / ( ( rij*rjl ) * ( rij*rjl ) );
              double dcos_jil_di[3], dcos_jil_dj[3], dcos_jil_dk[3];
              for(int d=0;d<3;d++)
              {
                dcos_jil_di[d] = deljl[d] * inv_distjl - cos_jil_tmp * rsqjl * -delij[d];
                dcos_jil_dj[d] = ( -deljl[d] + delij[d] ) * inv_distjl - cos_jil_tmp * ( rsqjl * delij[d] + rsqij * -deljl[d] );
                dcos_jil_dk[d] = -delij[d] * inv_distjl - cos_jil_tmp * rsqij * deljl[d];
              }
              const double sin_jil = sin( theta_jil );
              double tan_jil_i;
              if( sin_jil >= 0 && sin_jil <= SINE_MIN ) tan_jil_i = cos_jil / SINE_MIN;
              else if( sin_jil <= 0 && sin_jil >= -SINE_MIN ) tan_jil_i = -cos_jil / SINE_MIN;
              else tan_jil_i = cos_jil / sin_jil;

              for(int d=0;d<3;d++) dellk[d] = w.xd(k,d) - w.xd(l,d);
              const double rsqlk = dellk[0]*dellk[0] + dellk[1]*dellk[1] + dellk[2]*dellk[2];
              const double rlk = sqrt( rsqlk );

              double sin_ijk_rnd = sin_ijk, sin_jil_rnd = sin_jil;
              if( sin_ijk >= 0 && sin_ijk <= SINE_MIN ) sin_ijk_rnd = SINE_MIN;
              else if( sin_ijk <= 0 && sin_ijk >= -SINE_MIN ) sin_ijk_rnd = -SINE_MIN;
              if( sin_jil >= 0 && sin_jil <= SINE_MIN ) sin_jil_rnd = SINE_MIN;
              else if( sin_jil <= 0 && sin_jil >= -SINE_MIN ) sin_jil_rnd = -SINE_MIN;

              const double dot_ij_jk = -( delij[0]*delik[0] + delij[1]*delik[1] + delij[2]*delik[2] );
              const double dot_ij_lj = delij[0]*deljl[0] + delij[1]*deljl[1] + delij[2]*deljl[2];
              const double dot_ik_jl = delik[0]*deljl[0] + delik[1]*deljl[1] + delik[2]*deljl[2];
              const double unnorm_cos_omega = dot_ij_jk * dot_ij_lj + rsqij * dot_ik_jl;
              double cross_ij_jl[3];
              cross_ij_jl[0] = delij[1]*deljl[2] - delij[2]*deljl[1];
              cross_ij_jl[1] = delij[2]*deljl[0] - delij[0]*deljl[2];
              cross_ij_jl[2] = delij[0]*deljl[1] - delij[1]*deljl[0];
              const double unnorm_sin_omega = -rij * ( delik[0]*cross_ij_jl[0] + delik[1]*cross_ij_jl[1] + delik[2]*cross_ij_jl[2] );
              const double omega = atan2( unnorm_sin_omega, unnorm_cos_omega );

              const double htra = rik + cos_ijk * ( rjl * cos_jil - rij );
              const double htrb = rij - rik * cos_ijk - rjl * cos_jil;
              const double htrc = rjl + cos_jil * ( rik * cos_ijk - rij );
              const double hthd = rik * sin_ijk_rnd * ( rij - rjl * cos_jil );
              const double hthe = rjl * sin_jil_rnd * ( rij - rik * cos_ijk );
              const double hnra = rjl * sin_ijk_rnd * sin_jil_rnd;
              const double hnrc = rik * sin_ijk_rnd * sin_jil_rnd;
              const double hnhd = rik * rjl * cos_ijk * sin_jil_rnd;
              const double hnhe = rik * rjl * sin_ijk_rnd * cos_jil;
              const double tel = rik*rik + rij*rij + rjl*rjl - rlk*rlk - 2.0 * ( rik * rij * cos_ijk - rik * rjl * cos_ijk * cos_jil + rij * rjl * cos_jil );
              const double poem = 2.0 * rik * rjl * sin_ijk_rnd * sin_jil_rnd;
              const double inv_poem = 1.0 / poem;
              double arg = tel * inv_poem;
              if( arg > 1.0 ) arg = 1.0;
              if( arg < -1.0 ) arg = -1.0;
              const double cos_omega = cos( omega );
              const double cos2omega = cos( 2. * omega );
              const double cos3omega = cos( 3. * omega );

              const FourBodyParam& fp = P->fb( ktype, itype, jtype, ltype ).prm[0];
              const double p_tor1 = fp.p_tor1, p_cot1 = fp.p_cot1, V1 = fp.V1, V2 = fp.V2, V3 = fp.V3;
              const double t2 = 2.0 - w.BO_pi[qj] - f11_DiDj;
              const double exp_tor1 = exp( p_tor1 * t2 * t2 );
              const double exp_tor2_jl = exp( -p_tor2 * BOA_jl );
              const double exp_cot2_jl = exp( -p_cot2 * ( BOA_jl - 1.5 ) * ( BOA_jl - 1.5 ) );
              const double fn10 = ( 1.0 - exp_tor2_ik ) * ( 1.0 - exp_tor2_ij ) * ( 1.0 - exp_tor2_jl );
              const double CV = 0.5 * ( V1 * ( 1.0 + cos_omega ) + V2 * exp_tor1 * ( 1.0 - cos2omega ) + V3 * ( 1.0 + cos3omega ) );
              const double e_tor = fn10 * sin_ijk * sin_jil * CV;
              const double dfn11 = ( -p_tor3 * exp_tor3_DiDj + ( p_tor3 * exp_tor3_DiDj - p_tor4 * exp_tor4_DiDj ) * ( 2.0 + exp_tor3_DiDj ) * exp_tor34_inv ) * exp_tor34_inv;
              const double CEtors1 = sin_ijk * sin_jil * CV;
              const double CEtors2 = -fn10 * 2.0 * p_tor1 * V2 * exp_tor1 * t2 * ( 1.0 - cos_omega*cos_omega ) * sin_ijk * sin_jil;
              const double CEtors3 = CEtors2 * dfn11;
              const double CEtors4 = CEtors1 * p_tor2 * exp_tor2_ik * ( 1.0 - exp_tor2_ij ) * ( 1.0 - exp_tor2_jl );
              const double CEtors5 = CEtors1 * p_tor2 * ( 1.0 - exp_tor2_ik ) * exp_tor2_ij * ( 1.0 - exp_tor2_jl );
              const double CEtors6 = CEtors1 * p_tor2 * ( 1.0 - exp_tor2_ik ) * ( 1.0 - exp_tor2_ij ) * exp_tor2_jl;
              const double cmn = -fn10 * CV;
              const double CEtors7 = cmn * sin_jil * tan_ijk_i;
              const double CEtors8 = cmn * sin_ijk * tan_jil_i;
              const double CEtors9 = fn10 * sin_ijk * sin_jil * ( 0.5 * V1 - 2.0 * V2 * exp_tor1 * cos_omega + 1.5 * V3 * ( cos2omega + 2.0 * cos_omega*cos_omega ) );

              const double fn12 = exp_cot2_ik * exp_cot2_ij * exp_cot2_jl;
              const double e_con = p_cot1 * fn12 * ( 1.0 + ( cos_omega*cos_omega - 1.0 ) * sin_ijk * sin_jil );
              const double Cconj = -2.0 * fn12 * p_cot1 * p_cot2 * ( 1.0 + ( cos_omega*cos_omega - 1.0 ) * sin_ijk * sin_jil );
              const double CEconj1 = Cconj * ( BOA_ik - 1.5e0 );
              const double CEconj2 = Cconj * ( BOA_ij - 1.5e0 );
              const double CEconj3 = Cconj * ( BOA_jl - 1.5e0 );
              const double CEconj4 = -p_cot1 * fn12 * ( cos_omega*cos_omega - 1.0 ) * sin_jil * tan_ijk_i;
              const double CEconj5 = -p_cot1 * fn12 * ( cos_omega*cos_omega - 1.0 ) * sin_ijk * tan_jil_i;
              const double CEconj6 = 2.0 * p_cot1 * fn12 * cos_omega * sin_ijk * sin_jil;

              const double eng0 = e_tor + e_con;
              acc_Cdbopi_qj += sw * CEtors2;
              acc_CdDelta_j += sw * CEtors3;
              acc_CdDelta_i += sw * CEtors3;
              acc_Cdbo_qk += sw * ( CEtors4 + CEconj1 ) + ( tapered ? eng0 * dsw_ik : 0.0 );
              acc_Cdbo_qj += sw * ( CEtors5 + CEconj2 ) + ( tapered ? eng0 * dsw_ij : 0.0 );
              ONIKA_CU_ATOMIC_ADD( w.Cdbo[ql] , sw * ( CEtors6 + CEconj3 ) + ( tapered ? eng0 * dsw_jl : 0.0 ) );

              const double coeff74 = sw * ( CEtors7 + CEconj4 );
              const double coeff85 = sw * ( CEtors8 + CEconj5 );
              const double coeff96 = sw * ( CEtors9 + CEconj6 );
              const double inv_rij = 1.0 / rij, inv_rik = 1.0 / rik, inv_rjl = 1.0 / rjl;
              const double inv_sin_ijk_rnd = 1.0 / sin_ijk_rnd, inv_sin_jil_rnd = 1.0 / sin_jil_rnd;

              for(int d=0;d<3;d++)
              {
                double dcos_omega_dk = ( ( htra - arg*hnra ) * inv_rik ) * delik[d] - dellk[d];
                dcos_omega_dk += ( hthd - arg*hnhd ) * inv_sin_ijk_rnd * -dcos_ijk_dk[d];
                dcos_omega_dk *= 2.0 * inv_poem;
                double dcos_omega_di = -( ( htra - arg*hnra ) * inv_rik ) * delik[d] - htrb * inv_rij * delij[d];
                dcos_omega_di += -( hthd - arg*hnhd ) * inv_sin_ijk_rnd * dcos_ijk_di[d];
                dcos_omega_di += -( hthe - arg*hnhe ) * inv_sin_jil_rnd * dcos_jil_di[d];
                dcos_omega_di *= 2.0 * inv_poem;
                double dcos_omega_dj = -( ( htrc - arg*hnrc ) * inv_rjl ) * deljl[d] + htrb * inv_rij * delij[d];
                dcos_omega_dj += -( hthd - arg*hnhd ) * inv_sin_ijk_rnd * dcos_ijk_dj[d];
                dcos_omega_dj += -( hthe - arg*hnhe ) * inv_sin_jil_rnd * dcos_jil_dj[d];
                dcos_omega_dj *= 2.0 * inv_poem;
                double dcos_omega_dl = ( ( htrc - arg*hnrc ) * inv_rjl ) * deljl[d] + dellk[d];
                dcos_omega_dl += ( hthe - arg*hnhe ) * inv_sin_jil_rnd * -dcos_jil_dk[d];
                dcos_omega_dl *= 2.0 * inv_poem;

                double fi_tmp = coeff74 * dcos_ijk_di[d];
                double fj_tmp = coeff74 * dcos_ijk_dj[d];
                double fk_tmp = coeff74 * dcos_ijk_dk[d];
                fi_tmp += coeff85 * dcos_jil_di[d];
                fj_tmp += coeff85 * dcos_jil_dj[d];
                double fl_tmp = coeff85 * dcos_jil_dk[d];
                fi_tmp += coeff96 * dcos_omega_di;
                fj_tmp += coeff96 * dcos_omega_dj;
                fk_tmp += coeff96 * dcos_omega_dk;
                fl_tmp += coeff96 * dcos_omega_dl;
                acc_fi[d] -= fi_tmp;
                acc_fj[d] -= fj_tmp;
                acc_fk[d] -= fk_tmp;
                ONIKA_CU_ATOMIC_ADD( w.f[3*l+d] , -fl_tmp );
              }
              const double eng = sw * eng0;
              acc_eatom_i += 0.5 * eng;
              acc_eatom_j += 0.5 * eng;
              e_tor_sum += sw * e_tor; e_con_sum += sw * e_con;
            }
            if( acc_Cdbo_qk != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.Cdbo[qk] , acc_Cdbo_qk );
            for(int d=0;d<3;d++) if( acc_fk[d] != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.f[3*k+d] , acc_fk[d] );
          }
          if( acc_Cdbopi_qj != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.Cdbopi[qj] , acc_Cdbopi_qj );
          if( acc_Cdbo_qj != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.Cdbo[qj] , acc_Cdbo_qj );
          if( acc_CdDelta_j != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.CdDelta[j] , acc_CdDelta_j );
          if( acc_eatom_j != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.eatom[j] , acc_eatom_j );
          for(int d=0;d<3;d++) if( acc_fj[d] != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.f[3*j+d] , acc_fj[d] );
        }
        if( acc_CdDelta_i != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.CdDelta[i] , acc_CdDelta_i );
        if( acc_eatom_i != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.eatom[i] , acc_eatom_i );
        for(int d=0;d<3;d++) if( acc_fi[d] != 0.0 ) ONIKA_CU_ATOMIC_ADD( w.f[3*i+d] , acc_fi[d] );
        if( w.eterms != nullptr )
        {
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_TOR] , e_tor_sum );
          ONIKA_CU_ATOMIC_ADD( w.eterms[E_CON] , e_con_sum );
        }
      }
    };

    // hydrogen bonds j-i...k, i an owned H, j bonded to i (BO >= HBOND_BO_MIN, p_hbond 2), k in the
    // hydrogen bond list of i
    struct HydrogenBondFunctor
    {
      WorkView w; const ReaxFFParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        const int itype = w.type[i];
        if( !w.local[i] || itype < 0 ) return;
        if( P->atom_prm[itype].p_hbond != 1 ) return;
        double fitmp[3] = {0,0,0};
        double e_hb_sum = 0.0;
        for(int64_t qk=w.hb_first[i];qk<w.hb_first[i+1];qk++)
        {
          const int k = w.hb_list[qk];
          const int64_t ktag = w.tag[k];
          const int ktype = w.type[k];
          double delik[3];
          for(int d=0;d<3;d++) delik[d] = w.xd(k,d) - w.xd(i,d);
          const double rsqik = delik[0]*delik[0] + delik[1]*delik[1] + delik[2]*delik[2];
          const double rik = sqrt( rsqik );
          for(int64_t qj=w.bo_first[i];qj<w.bo_first[i+1];qj++)
          {
            const int j = w.bo_list[qj];
            const int jtype = w.type[j];
            const double bo_ij = w.BO[qj];
            if( !( P->atom_prm[jtype].p_hbond == 2 && bo_ij >= HBOND_BO_MIN ) ) continue;
            if( w.tag[j] == ktag ) continue;
            double delij[3];
            for(int d=0;d<3;d++) delij[d] = w.xd(j,d) - w.xd(i,d);
            const double rsqij = delij[0]*delij[0] + delij[1]*delij[1] + delij[2]*delij[2];
            const double rij = sqrt( rsqij );
            double cos_theta = ( delij[0]*delik[0] + delij[1]*delik[1] + delij[2]*delik[2] ) / ( rij * rik );
            if( cos_theta > 1.0 ) cos_theta = 1.0;
            if( cos_theta < -1.0 ) cos_theta = -1.0;
            const double theta = acos( cos_theta );
            const double inv_dists = 1.0 / ( rij * rik );
            const double Cdot_inv3 = cos_theta * inv_dists * inv_dists;
            double dcos_theta_di[3], dcos_theta_dj[3], dcos_theta_dk[3];
            for(int d=0;d<3;d++)
            {
              dcos_theta_di[d] = -( delik[d] + delij[d] ) * inv_dists + Cdot_inv3 * ( rsqik * delij[d] + rsqij * delik[d] );
              dcos_theta_dj[d] = delik[d] * inv_dists - Cdot_inv3 * rsqik * delij[d];
              dcos_theta_dk[d] = delij[d] * inv_dists - Cdot_inv3 * rsqij * delik[d];
            }
            const HBond& h = P->hb( jtype, itype, ktype );
            const double sin_theta2 = sin( theta / 2.0 );
            double sin_xhz4 = sin_theta2 * sin_theta2;
            sin_xhz4 *= sin_xhz4;
            const double cos_xhz1 = ( 1.0 - cos_theta );
            const double exp_hb2 = exp( -h.p_hb2 * bo_ij );
            const double exp_hb3 = exp( -h.p_hb3 * ( h.r0_hb / rik + rik / h.r0_hb - 2.0 ) );
            const double e_hb = h.p_hb1 * ( 1.0 - exp_hb2 ) * exp_hb3 * sin_xhz4;
            const double CEhb1 = h.p_hb1 * h.p_hb2 * exp_hb2 * exp_hb3 * sin_xhz4;
            const double CEhb2 = -h.p_hb1 / 2.0 * ( 1.0 - exp_hb2 ) * exp_hb3 * cos_xhz1;
            double CEhb3 = -h.p_hb3 * ( -h.r0_hb / ( rik*rik ) + 1.0 / h.r0_hb ) * e_hb;
            // tapered: energy x S(BO_ij) S(r_ik)
            double sw = 1.0, dsw_bo = 0.0;
            if( P->tapered )
            {
              double dSb, dSr;
              const double Sb = taper_up( bo_ij, HBOND_BO_MIN, P->taper_bo * HBOND_BO_MIN, dSb );
              const double Sr = taper_down( rik, P->hbond_cut, P->taper_hb * P->hbond_cut, dSr );
              sw = Sb * Sr;
              dsw_bo = e_hb * dSb * Sr;
              CEhb3 = sw * CEhb3 + e_hb * Sb * dSr;
            }
            w.Cdbo[qj] += sw * CEhb1 + dsw_bo;
            const double sCEhb2 = sw * CEhb2;
            for(int d=0;d<3;d++)
            {
              double fi_tmp = sCEhb2 * dcos_theta_di[d];
              const double fj_tmp = sCEhb2 * dcos_theta_dj[d];
              double fk_tmp = sCEhb2 * dcos_theta_dk[d];
              fi_tmp -= CEhb3 / rik * delik[d];
              fk_tmp += CEhb3 / rik * delik[d];
              fitmp[d] -= fi_tmp;
              ONIKA_CU_ATOMIC_ADD( w.f[3*j+d] , -fj_tmp );
              ONIKA_CU_ATOMIC_ADD( w.f[3*k+d] , -fk_tmp );
            }
            // per-atom energy: the hydrogen bond energy is split in thirds between H (i), donor (j) and acceptor (k)
            const double e_hb3 = sw * e_hb / 3.0;
            ONIKA_CU_ATOMIC_ADD( w.eatom[i] , e_hb3 );
            ONIKA_CU_ATOMIC_ADD( w.eatom[j] , e_hb3 );
            ONIKA_CU_ATOMIC_ADD( w.eatom[k] , e_hb3 );
            e_hb_sum += sw * e_hb;
          }
        }
        for(int d=0;d<3;d++) ONIKA_CU_ATOMIC_ADD( w.f[3*i+d] , fitmp[d] );
        if( w.eterms != nullptr ) ONIKA_CU_ATOMIC_ADD( w.eterms[E_HB] , e_hb_sum );
      }
    };

    // dE/dBO of the pairs processed from i's side added to the reverse bond (all atoms)
    struct ReverseBondDerivFunctor
    {
      WorkView w;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        if( w.type[i] < 0 ) return;
        for(int64_t q=w.bo_first[i];q<w.bo_first[i+1];q++)
        {
          const int j = w.bo_list[q];
          if( ! w.pair_skip( i, j ) ) continue;   // pair processed from j's side
          const int r = w.bo_rev[q];
          if( r < 0 ) continue;
          ONIKA_CU_ATOMIC_ADD( w.Cdbo[r] , w.Cdbo[q] );
          ONIKA_CU_ATOMIC_ADD( w.Cdbopi[r] , w.Cdbopi[q] );
          ONIKA_CU_ATOMIC_ADD( w.Cdbopi2[r] , w.Cdbopi2[q] );
        }
      }
    };

    // dE/dBO and dE/dDelta to forces (all atoms)
    struct BondOrderForceFunctor
    {
      WorkView w;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        if( w.type[i] < 0 ) return;
        const double CdDelta_i = w.CdDelta[i];
        double fitmp[3] = {0,0,0};
        const double* dDs_i = w.dDeltap_self + 3*i;
        for(int64_t q=w.bo_first[i];q<w.bo_first[i+1];q++)
        {
          const int j = w.bo_list[q];
          if( w.pair_skip( i, j ) ) continue;
          const double CdDelta_j = w.CdDelta[j];
          const double* dDs_j = w.dDeltap_self + 3*j;
          double delij[3];
          for(int d=0;d<3;d++) delij[d] = w.xd(j,d) - w.xd(i,d);

          const double Cdbo_ij = w.Cdbo[q];
          const double coef_C1dbo = w.C1dbo[q] * Cdbo_ij;
          const double coef_C2dbo = w.C2dbo[q] * Cdbo_ij;
          const double coef_C3dbo = w.C3dbo[q] * Cdbo_ij;
          const double Cdbopi_ij = w.Cdbopi[q];
          const double coef_C1dbopi = w.C1dbopi[q] * Cdbopi_ij;
          const double coef_C2dbopi = w.C2dbopi[q] * Cdbopi_ij;
          const double coef_C3dbopi = w.C3dbopi[q] * Cdbopi_ij;
          const double coef_C4dbopi = w.C4dbopi[q] * Cdbopi_ij;
          const double Cdbopi2_ij = w.Cdbopi2[q];
          const double coef_C1dbopi2 = w.C1dbopi2[q] * Cdbopi2_ij;
          const double coef_C2dbopi2 = w.C2dbopi2[q] * Cdbopi2_ij;
          const double coef_C3dbopi2 = w.C3dbopi2[q] * Cdbopi2_ij;
          const double coef_C4dbopi2 = w.C4dbopi2[q] * Cdbopi2_ij;
          const double coeff_CdDelta_ij = CdDelta_i + CdDelta_j;
          const double coef_C1dDelta = w.C1dbo[q] * coeff_CdDelta_ij;
          const double coef_C2dDelta = w.C2dbo[q] * coeff_CdDelta_ij;
          const double coef_C3dDelta = w.C3dbo[q] * coeff_CdDelta_ij;

          double dln_BOp_pi[3], dln_BOp_pi2[3], dBOp_i[3], temp[3];
          for(int d=0;d<3;d++) dln_BOp_pi[d] = w.dln_BOp_pi[q] * delij[d];
          for(int d=0;d<3;d++) dln_BOp_pi2[d] = w.dln_BOp_pi2[q] * delij[d];
          for(int d=0;d<3;d++) dBOp_i[d] = w.dBOp[q] * delij[d];

          // forces on i
          for(int d=0;d<3;d++)
          {
            temp[d] =  coef_C1dbo * dBOp_i[d];
            temp[d] += coef_C2dbo * dDs_i[d];
            temp[d] += coef_C1dDelta * dBOp_i[d];
            temp[d] += coef_C2dDelta * dDs_i[d];
            temp[d] += coef_C1dbopi * dln_BOp_pi[d];
            temp[d] += coef_C2dbopi * dBOp_i[d];
            temp[d] += coef_C3dbopi * dDs_i[d];
            temp[d] += coef_C1dbopi2 * dln_BOp_pi2[d];
            temp[d] += coef_C2dbopi2 * dBOp_i[d];
            temp[d] += coef_C3dbopi2 * dDs_i[d];
            fitmp[d] -= temp[d];
          }

          // forces on j
          for(int d=0;d<3;d++)
          {
            temp[d] = -coef_C1dbo * dBOp_i[d];
            temp[d] += coef_C3dbo * dDs_j[d];
            temp[d] -= coef_C1dDelta * dBOp_i[d];
            temp[d] += coef_C3dDelta * dDs_j[d];
            temp[d] -= coef_C1dbopi * dln_BOp_pi[d];
            temp[d] -= coef_C2dbopi * dBOp_i[d];
            temp[d] += coef_C4dbopi * dDs_j[d];
            temp[d] -= coef_C1dbopi2 * dln_BOp_pi2[d];
            temp[d] -= coef_C2dbopi2 * dBOp_i[d];
            temp[d] += coef_C4dbopi2 * dDs_j[d];
            ONIKA_CU_ATOMIC_ADD( w.f[3*j+d] , -temp[d] );
          }

          // forces on k: i neighbour
          const double coef_all_i = -coef_C2dbo - coef_C2dDelta - coef_C3dbopi - coef_C3dbopi2;
          for(int64_t s=w.bo_first[i];s<w.bo_first[i+1];s++)
          {
            const int k = w.bo_list[s];
            for(int d=0;d<3;d++)
            {
              const double delik = w.xd(k,d) - w.xd(i,d);
              ONIKA_CU_ATOMIC_ADD( w.f[3*k+d] , -( coef_all_i * w.dBOp[s] * delik ) );
            }
          }

          // forces on k: j neighbour
          const double coef_all_j = -coef_C3dbo - coef_C3dDelta - coef_C4dbopi - coef_C4dbopi2;
          for(int64_t s=w.bo_first[j];s<w.bo_first[j+1];s++)
          {
            const int k = w.bo_list[s];
            for(int d=0;d<3;d++)
            {
              const double deljk = w.xd(k,d) - w.xd(j,d);
              ONIKA_CU_ATOMIC_ADD( w.f[3*k+d] , -( coef_all_j * w.dBOp[s] * deljk ) );
            }
          }
        }
        for(int d=0;d<3;d++) ONIKA_CU_ATOMIC_ADD( w.f[3*i+d] , fitmp[d] );
      }
    };

    template<class CellsT, bool HasVirial = false> using ScatterAtomsFunctor = reactive::ScatterAtomsFunctor<CellsT,HasVirial>;
  }
}

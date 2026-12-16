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

// ReaxFF force field parameters, in ffield units (kcal/mol, angstrom, e). ReaxFFParams holds the ffield element types;
// ReaxFFParamsRO is the device copy for the exaStamp species (potential types), as flat arrays:
// pair_prm[ti*nt+tj], angle_prm[(ti*nt+tj)*nt+tk], torsion_prm[((ti*nt+tj)*nt+tk)*nt+tl], hbond_prm like angle_prm.

#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>

#include <algorithm>
#include <string>
#include <vector>

namespace exaStamp
{
  namespace reaxff
  {
    static constexpr double REAXFF_PI = 3.14159265;         // truncated pi of the reference ReaxFF codes
    static constexpr double COULOMB_KCAL_ANG = 332.06371;            // e^2/(4 pi eps0) in kcal/mol.ang
    static constexpr double EV_TO_KCALMOL = 23.02;        // eV -> kcal/mol factor of chi, eta
    static constexpr double HBOND_BO_MIN = 1e-2;
    static constexpr double SINE_MIN = 1e-10;
    static constexpr int MAX_ANGLE_SETS = 5;

    // Tapered ReaxFF (Furman & Wales, J. Phys. Chem. Lett. 10, 7215 (2019)): 7th-order switch from 0 (x <= xmin) to
    // 1 (x >= xmin + xr), zero first to third derivatives at both ends; dS = dS/dx
    ONIKA_HOST_DEVICE_FUNC inline double taper_up( double x, double xmin, double xr, double& dS )
    {
      if( x <= xmin ) { dS = 0.0; return 0.0; }
      if( x >= xmin + xr ) { dS = 0.0; return 1.0; }
      const double u = ( x - xmin ) / xr, v = 1.0 - u;
      const double u3 = u * u * u;
      dS = 140.0 * u3 * v * v * v / xr;
      return u3 * u * ( 35.0 + u * ( -84.0 + u * ( 70.0 - 20.0 * u ) ) );
    }
    // switch from 1 (x <= xmax - xr) to 0 (x >= xmax)
    ONIKA_HOST_DEVICE_FUNC inline double taper_down( double x, double xmax, double xr, double& dS )
    {
      const double s = taper_up( x, xmax - xr, xr, dS );
      dS = -dS;
      return 1.0 - s;
    }
    static constexpr int MAX_TORSION_SETS = 5;

    struct SingleBody
    {
      char name[4] = {0,0,0,0};
      double r_s = 0, valency = 0, mass = 0, r_vdw = 0, epsilon = 0, gamma = 0, r_pi = 0, valency_e = 0, nlp_opt = 0;
      double alpha = 0, gamma_w = 0, valency_boc = 0, p_ovun5 = 0, chi = 0, eta = 0;
      int p_hbond = 0;                // 1: H, 2: H-bonding atom (O, N, S, P), 0: other
      double r_pi_pi = 0, p_lp2 = 0, b_o_131 = 0, b_o_132 = 0, b_o_133 = 0, bcut_acks2 = 0;
      double p_ovun2 = 0, p_val3 = 0, valency_val = 0, p_val5 = 0, rcore2 = 0, ecore2 = 0, acore2 = 0;
      double lgcij = 0, lgre = 0;
    };

    struct TwoBody
    {
      double p_bo1 = 0, p_bo2 = 0, p_bo3 = 0, p_bo4 = 0, p_bo5 = 0, p_bo6 = 0;
      double r_s = 0, r_p = 0, r_pp = 0;
      double p_boc3 = 0, p_boc4 = 0, p_boc5 = 0;
      double p_be1 = 0, p_be2 = 0, De_s = 0, De_p = 0, De_pp = 0;
      double p_ovun1 = 0;
      double D = 0, alpha = 0, r_vdW = 0, gamma_w = 0, rcore = 0, ecore = 0, acore = 0, lgcij = 0, lgre = 0;
      double gamma = 0;               // gamma^-3
      double v13cor = 0, ovc = 0;
    };

    struct ThreeBodyParam { double theta_00 = 0, p_val1 = 0, p_val2 = 0, p_val4 = 0, p_val7 = 0, p_pen1 = 0, p_coa1 = 0; };
    struct ThreeBody { int cnt = 0; ThreeBodyParam prm[MAX_ANGLE_SETS]; };
    struct HBond { double r0_hb = -1.0, p_hb1 = 0, p_hb2 = 0, p_hb3 = 0; };
    struct FourBodyParam { double V1 = 0, V2 = 0, V3 = 0, p_tor1 = 0, p_cot1 = 0; };
    struct FourBody { int cnt = 0; FourBodyParam prm[MAX_TORSION_SETS]; };

    // host side, as read from the ffield file (all its element types)
    struct ReaxFFParams
    {
      std::vector<double> general_prm;         // general parameters of the ffield file, in file order
      int vdw_type = 0;               // 1: shielding, 2: inner wall, 3: both
      int nt = 0;
      std::vector<SingleBody> atom_prm;    // [nt]
      std::vector<TwoBody> pair_prm;       // [nt*nt]
      std::vector<ThreeBody> angle_prm;    // [nt^3]
      std::vector<HBond> hbond_prm;         // [nt^3]
      std::vector<FourBody> torsion_prm;      // [nt^4]
      std::vector<std::string> warnings;

      // control values derived from the general parameters
      inline double bo_cut() const { return 0.01 * general_prm.at(29); }
      inline double nonb_low() const { return general_prm.at(11); }
      inline double nonb_cut() const { return general_prm.at(12); }

      // ffield type of an element name (case insensitive, ffield names are stored uppercase), -1 if absent
      int type_of(const std::string& element) const;
    };

    // Parses a ReaxFF ffield file (lgvdw not supported). Throws std::runtime_error on a format error.
    ReaxFFParams read_ffield( const std::string& filename );

    // device-addressable copy for a list of potential types (each the ffield type of an exaStamp species)
    struct ReaxFFParamsRO
    {
      int nt = 0;
      int vdw_type = 0;
      const double* general_prm = nullptr;
      const SingleBody* atom_prm = nullptr;
      const TwoBody* pair_prm = nullptr;
      const ThreeBody* angle_prm = nullptr;
      const HBond* hbond_prm = nullptr;
      const FourBody* torsion_prm = nullptr;
      double bo_cut = 0, thb_cut = 0.001, thb_cutsq = 0.00001, hbond_cut = 7.5, bond_cut = 5.0, nonb_low = 0, nonb_cut = 10.0;
      double Tap[8] = {0,0,0,0,0,0,0,0};   // taper polynomial coefficients (Init_Taper)
      int enobondsflag = 1;
      int tapered = 0;                     // Furman-Wales tapered bond orders, valence, torsion and hydrogen bond terms
      double taper_bo = 3.0;               // bond order switch width / bond order cutoff
      double taper_hb = 0.9;               // hydrogen bond distance switch width / hbond_cut
      int taper_products = 0;              // switches at the bond order product cutoffs instead of removing them

      ONIKA_HOST_DEVICE_FUNC inline const TwoBody& tb(int i,int j) const { return pair_prm[i*nt+j]; }
      ONIKA_HOST_DEVICE_FUNC inline const ThreeBody& th(int i,int j,int k) const { return angle_prm[(i*nt+j)*nt+k]; }
      ONIKA_HOST_DEVICE_FUNC inline const HBond& hb(int i,int j,int k) const { return hbond_prm[(i*nt+j)*nt+k]; }
      ONIKA_HOST_DEVICE_FUNC inline const FourBody& fb(int i,int j,int k,int l) const { return torsion_prm[((i*nt+j)*nt+k)*nt+l]; }
    };

    // storage of the device copy
    struct ReaxFFParamsStorage
    {
      onika::memory::CudaMMVector<double> general_prm;
      onika::memory::CudaMMVector<SingleBody> atom_prm;
      onika::memory::CudaMMVector<TwoBody> pair_prm;
      onika::memory::CudaMMVector<ThreeBody> angle_prm;
      onika::memory::CudaMMVector<HBond> hbond_prm;
      onika::memory::CudaMMVector<FourBody> torsion_prm;
      onika::memory::CudaMMVector<ReaxFFParamsRO> ro;   // one element, the view itself (device addressable)
    };

    // control options (defaults of the reference ReaxFF codes)
    struct ReaxFFControl
    {
      double hbond_cut = 7.5;
      double bond_cut = 5.0;
      double thb_cut = 0.001;
      double thb_cutsq = 0.00001;
      bool enobonds = true;           // lone pair / under-coordination energy of atoms without bonds
      bool tapered = false;           // tapered ReaxFF (Furman & Wales 2019)
      double taper_bo = 3.0;          // bond order switch width, in units of the bond order cutoff
      double taper_hb = 0.9;          // hydrogen bond distance switch width, in units of hbond_cut
      bool taper_products = false;    // tapered: switches at the product cutoffs (thb_cutsq, thb_cut) instead of none
    };

    // builds the device copy for the potential types ptype_to_ffield[t] (t = 0 .. ntypes-1), with the taper
    // coefficients and the cutoffs; returns a pointer to the device-addressable view
    const ReaxFFParamsRO* make_params_ro( const ReaxFFParams& p, const std::vector<int>& ptype_to_ffield, const ReaxFFControl& ctrl, ReaxFFParamsStorage& st );
  }
}

namespace exaStamp
{
  namespace reaxff
  {
    // what reaxff_init hands to the ReaxFF operators: the parsed ffield, the exaStamp species -> potential type map
    // and the device copy. ro() refreshes the device view so that it always points into this object's storage.
    struct ReaxFFContext
    {
      ReaxFFParams params;
      ReaxFFControl control;
      std::vector<int> species_type;      // exaStamp species -> potential type (-1: not in ReaxFF)
      std::vector<int> ptype_to_ffield;   // potential type -> ffield type
      ReaxFFParamsStorage storage;
      bool initialized = false;

      const void* ro_built_for = nullptr;   // storage.atom_prm.data() when the device view was built (host side, no managed access)
      inline const ReaxFFParamsRO* ro()
      {
        if( ro_built_for == nullptr || ro_built_for != static_cast<const void*>( storage.atom_prm.data() ) || storage.ro.empty() )
        {
          make_params_ro( params, ptype_to_ffield, control, storage );
          ro_built_for = storage.atom_prm.data();
        }
        return storage.ro.data();
      }
      inline void invalidate_ro() { ro_built_for = nullptr; }
      inline int ntypes() const { return int( ptype_to_ffield.size() ); }
      inline double cutmax() const
      {
        const double nonb = params.general_prm.size() > 12 ? params.nonb_cut() : 10.0;
        return std::max( { nonb, control.hbond_cut, control.bond_cut } );
      }
    };
  }
}

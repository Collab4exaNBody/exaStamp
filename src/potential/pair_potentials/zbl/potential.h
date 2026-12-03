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

#include <cmath>
#include <limits>
#include <utility>
#include <yaml-cpp/yaml.h>
#include <exaStamp/yaml_check_keys.h>
#include <onika/physics/units.h>
#include <exaStamp/potential_factory/pair_potential.h>
#include <onika/physics/constants.h>

#include <onika/cuda/cuda.h>
#include <onika/flat_tuple.h>

namespace exaStamp
{
using namespace exanb;

// ZBL Parameters
struct ZBLParms
{
  // static constexpr double e = 1.6e-19;
  // static constexpr double ct1 = 9.e9; // 1 / (4*M_PI*e0)

  // static constexpr double a1   = 0.4685;
  // static constexpr double a2   = 0.23;
  // static constexpr double phi1 = 0.18175;
  // static constexpr double phi2 = 3.19980;
  // static constexpr double phi3 = 0.50986;
  // static constexpr double phi4 = 0.94229;
  // static constexpr double phi5 = 0.28022;
  // static constexpr double phi6 = 0.40290;
  // static constexpr double phi7 = 0.02817;
  // static constexpr double phi8 = 0.20162;

  double r1;
  double rc;
  bool fp32 = false;   // optional key fp32: evaluate the pair function in single precision (r, force and energy
                       // accumulation stay in double), like LAMMPS-KOKKOS mixed precision

  static constexpr double pzbl = 0.23;
  static constexpr double a0 = 0.46850;
  static constexpr double c1 = 0.02817;
  static constexpr double c2 = 0.28022;
  static constexpr double c3 = 0.50986;
  static constexpr double c4 = 0.18175;
  static constexpr double d1 = 0.20162;
  static constexpr double d2 = 0.40290;
  static constexpr double d3 = 0.94229;
  static constexpr double d4 = 3.19980;
  
};
}

// Yaml conversion operators, allows to read potential parameters from config file
namespace YAML
{
  template<> struct convert<exaStamp::ZBLParms>
  {
    static bool decode(const Node& node, exaStamp::ZBLParms& v)
    {
      using onika::physics::Quantity;
      v = exaStamp::ZBLParms{};
      if( !node.IsMap() ) { return false; }
      exaStamp::check_yaml_keys( node , { "r1", "rc", "fp32" } , "zbl parameters" );
      if( ! node["r1"] ) { return false; }
      if( ! node["rc"] ) { return false; }
      v.r1 = node["r1"].as<Quantity>().convert();
      v.rc = node["rc"].as<Quantity>().convert();
      if( node["fp32"] ) v.fp32 = node["fp32"].as<bool>();
      return true;
    }
  };
}

namespace exaStamp
{
using namespace exanb;

// math functions in the precision T (single precision versions on host and device)
template<class T> ONIKA_HOST_DEVICE_FUNC inline T zbl_exp(T x) { if constexpr ( sizeof(T) == 4 ) return expf(x); else return exp(x); }
template<class T> ONIKA_HOST_DEVICE_FUNC inline T zbl_pow(T x, T y) { if constexpr ( sizeof(T) == 4 ) return powf(x,y); else return pow(x,y); }
template<class T> ONIKA_HOST_DEVICE_FUNC inline T zbl_sqrt(T x) { if constexpr ( sizeof(T) == 4 ) return sqrtf(x); else return sqrt(x); }

template<class T>
ONIKA_HOST_DEVICE_FUNC inline T e_zbl(const ZBLParms& p, T r, T d1a, T d2a, T d3a, T d4a, T zze)
{
  T rinv = T(1)/r;

  T sum = T(p.c1)*zbl_exp(-d1a*r);
  sum += T(p.c2)*zbl_exp(-d2a*r);
  sum += T(p.c3)*zbl_exp(-d3a*r);
  sum += T(p.c4)*zbl_exp(-d4a*r);

  return zze*sum*rinv;
}

template<class T>
ONIKA_HOST_DEVICE_FUNC inline T dzbldr(const ZBLParms& p, T r, T d1a, T d2a, T d3a, T d4a, T zze)
{
  T rinv = T(1)/r;

  T e1 = zbl_exp(-d1a*r);
  T e2 = zbl_exp(-d2a*r);
  T e3 = zbl_exp(-d3a*r);
  T e4 = zbl_exp(-d4a*r);

  T sum = T(p.c1)*e1;
  sum += T(p.c2)*e2;
  sum += T(p.c3)*e3;
  sum += T(p.c4)*e4;

  T sum_p = -T(p.c1)*d1a*e1;
  sum_p -= T(p.c2)*d2a*e2;
  sum_p -= T(p.c3)*d3a*e3;
  sum_p -= T(p.c4)*d4a*e4;

  return zze*(sum_p - sum*rinv)*rinv;
}

template<class T>
ONIKA_HOST_DEVICE_FUNC inline T d2zbldr2(const ZBLParms& p, T r, T d1a, T d2a, T d3a, T d4a, T zze)
{
  T rinv = T(1)/r;

  T e1 = zbl_exp(-d1a*r);
  T e2 = zbl_exp(-d2a*r);
  T e3 = zbl_exp(-d3a*r);
  T e4 = zbl_exp(-d4a*r);

  T sum = T(p.c1)*e1;
  sum += T(p.c2)*e2;
  sum += T(p.c3)*e3;
  sum += T(p.c4)*e4;

  T sum_p = T(p.c1)*e1*d1a;
  sum_p += T(p.c2)*e2*d2a;
  sum_p += T(p.c3)*e3*d3a;
  sum_p += T(p.c4)*e4*d4a;

  T sum_pp = T(p.c1)*e1*d1a*d1a;
  sum_pp += T(p.c2)*e2*d2a*d2a;
  sum_pp += T(p.c3)*e3*d3a*d3a;
  sum_pp += T(p.c4)*e4*d4a*d4a;

  return zze*(sum_pp + T(2)*sum_p*rinv + T(2)*sum*rinv*rinv)*rinv;
}

// ZBL with the switching polynomial between r1 and rc, all in precision T:
//   e = t^3 (sw3 + sw4 t) + sw5, dedr = t^2 (sw1 + sw2 t), t = r - r1, with e = -Fc, dedr = -Fc', d2edr2 = -Fc''
//   at t = tc = rc - r1:  A = (-3Fc' + tc Fc'')/tc^2 , B = (2Fc' - tc Fc'')/tc^3 , C = -Fc + tc/2 Fc' - tc^2/12 Fc''
template<class T>
ONIKA_HOST_DEVICE_FUNC inline void zbl_compute_energy_t(const ZBLParms& p, unsigned int za, unsigned int zb, T rij, T& e, T& de)
{
  const T qqr2e = T(14.399645);
  const T qelectron = T(1);

  T ainv = ( zbl_pow( T(za) , T(p.pzbl) ) + zbl_pow( T(zb) , T(p.pzbl) ) ) / T(p.a0);

  T d1a = T(p.d1)*ainv;
  T d2a = T(p.d2)*ainv;
  T d3a = T(p.d3)*ainv;
  T d4a = T(p.d4)*ainv;
  T zze = T(za) * T(zb) * qqr2e * qelectron * qelectron;

  T cut_global = T(p.rc);
  T cut_inner = T(p.r1);
  T tc = cut_global-cut_inner;
  T fc = e_zbl(p, cut_global, d1a, d2a, d3a, d4a, zze);
  T fcp = dzbldr(p, cut_global, d1a, d2a, d3a, d4a, zze);
  T fcpp = d2zbldr2(p, cut_global, d1a, d2a, d3a, d4a, zze);

  T swa = (-T(3)*fcp + tc*fcpp)/(tc*tc);
  T swb = ( T(2)*fcp - tc*fcpp)/(tc*tc*tc);
  T swc = -fc + (tc/T(2))*fcp - (tc*tc/T(12))*fcpp;

  T sw1 = swa;
  T sw2 = swb;
  T sw3 = swa/T(3);
  T sw4 = swb/T(4);
  T sw5 = swc;

  T rsq = rij * rij;
  T cut_innersq = cut_inner * cut_inner;
  T cut_globalsq = cut_global * cut_global;

  if (rsq < cut_globalsq) {
    T r = zbl_sqrt(rsq);
    de = dzbldr(p,r,d1a,d2a,d3a,d4a,zze);
    if (rsq > cut_innersq) {
      T t = r - cut_inner;
      de += t*t * (sw1 + sw2*t);
    }
    e = e_zbl(p, r, d1a, d2a, d3a, d4a, zze);
    e += sw5;
    if (rsq > cut_innersq) {
      T t = r - cut_inner;
      e += t*t*t * (sw3 + sw4*t);
    }
  }
}

ONIKA_HOST_DEVICE_FUNC inline void zbl_compute_energy(const ZBLParms& p, const PairPotentialMinimalParameters& pair, double rij, double& e, double& de)
{
  assert( rij > 0. );
  static const double conv_energy_inv =  1e-4 * onika::physics::elementaryCharge / onika::physics::atomicMass;
  if( p.fp32 )
  {
    float ef = 0.0f , def = 0.0f;
    zbl_compute_energy_t<float>( p, pair.m_atom_a.m_z, pair.m_atom_b.m_z, float(rij), ef, def );
    e = double(ef) * conv_energy_inv;
    de = double(def) * conv_energy_inv;
  }
  else
  {
    zbl_compute_energy_t<double>( p, pair.m_atom_a.m_z, pair.m_atom_b.m_z, rij, e, de );
    e *= conv_energy_inv;
    de *= conv_energy_inv;
  }
}

}

#define USTAMP_POTENTIAL_NAME     zbl
#define USTAMP_POTENTIAL_PARAMS   ZBLParms
#define USTAMP_POTENTIAL_COMPUTE  zbl_compute_energy

// only atom z are meaningful for zbl
#define USTAMP_POTENTIAL_PAIR_PARAMS_EXTRACT(p) onika::make_flat_tuple(p.m_atom_a.m_z,p.m_atom_b.m_z)

#define USTAMP_POTENTIAL_ENABLE_CUDA 1

// static inline double zbl_V(const ZBLParms& p, const exanb::PairPotentialParameters& pair, double rij )
// {
//   return p.ct1 * ( pair.m_atom_a.m_z * pair.m_atom_b.m_z * p.e * p.e ) / rij ;
// }

// static inline double zbl_dV(const ZBLParms& p, const exanb::PairPotentialParameters& pair, double rij )
// {
//   return - p.ct1 * ( pair.m_atom_a.m_z * pair.m_atom_b.m_z * p.e * p.e ) / ( rij * rij );
// }

// static inline double zbl_ddV(const ZBLParms& p, const exanb::PairPotentialParameters& pair, double rij )
// {
//   return 2. * p.ct1 * ( pair.m_atom_a.m_z * pair.m_atom_b.m_z * p.e * p.e * p.e ) / ( rij * rij * rij );
// }

// static inline double zbl_Phi(const ZBLParms& p, double rij, double a )
// {
//   double x = rij / a;
//   return p.phi1 * std::exp( -p.phi2 * x)
//        + p.phi3 * std::exp( -p.phi4 * x)
//        + p.phi5 * std::exp( -p.phi6 * x)
//        + p.phi7 * std::exp( -p.phi8 * x) ;
// }

// static inline double zbl_dPhi(const ZBLParms& p, double rij, double a )
// {
//   double x = rij / a;
//   return ( - p.phi1 * p.phi2 * std::exp( -p.phi2 * x)
//            - p.phi3 * p.phi4 * std::exp( -p.phi4 * x)
//            - p.phi5 * p.phi6 * std::exp( -p.phi6 * x)
//            - p.phi7 * p.phi8 * std::exp( -p.phi8 * x) )
//          / a;
// }

// static inline double zbl_ddPhi(const ZBLParms& p, double rij, double a )
// {
//   double x = rij / a;
//   return ( - p.phi1 * p.phi2 * p.phi2 * std::exp( -p.phi2 * x)
//            - p.phi3 * p.phi4 * p.phi4 * std::exp( -p.phi4 * x)
//            - p.phi5 * p.phi6 * p.phi6 * std::exp( -p.phi6 * x)
//            - p.phi7 * p.phi8 * p.phi8 * std::exp( -p.phi8 * x) )
//          / ( a * a );
// }

// static inline double zbl_E(const ZBLParms& p, const exanb::PairPotentialParameters& pair, double rij, double a )
// {
//   return zbl_V(p,pair,rij) * zbl_Phi(p,rij,a) ;
// }

// static inline double zbl_dE(const ZBLParms& p, const exanb::PairPotentialParameters& pair, double rij, double a )
// {
//   return zbl_dV(p,pair,rij) * zbl_Phi(p,rij,a) + zbl_V(p,pair,rij) * zbl_dPhi(p,rij,a);
// }

// static inline double zbl_ddE(const ZBLParms& p, const exanb::PairPotentialParameters& pair, double rij, double a )
// {
//   return        zbl_ddV(p,pair,rij) * zbl_Phi(p,rij,a)
//         + 2.0 * zbl_dV(p,pair,rij)  * zbl_dPhi(p,rij,a)
//         +       zbl_V(p,pair,rij)   * zbl_ddPhi(p,rij,a);
// }

// static inline void initialize_ABC(const ZBLParms& p, const exanb::PairPotentialParameters& pair, double a, double& A, double& B, double& C)
// {
//   double rc_r1 = p.rc - p.r1;
//   double rc_r1_2 = rc_r1 * rc_r1;
//   double rc_r1_3 = rc_r1_2 * rc_r1;
  
//   double E_rc = zbl_E(p,pair,p.rc,a);
//   double dE_rc = zbl_dE(p,pair,p.rc,a);
//   double ddE_rc = zbl_ddE(p,pair,p.rc,a);
  
//   A = ( -3.0 * dE_rc + rc_r1 * ddE_rc ) / rc_r1_2;
//   B = ( 2.0 * dE_rc - rc_r1 * ddE_rc ) / rc_r1_3;
//   C = -E_rc + 0.5*rc_r1*dE_rc - (1.0/12.0) * rc_r1_2 * ddE_rc;
// }

// static inline double zbl_dS(const ZBLParms& p, double rij, double A, double B, double C)
// {
//   if( rij < p.r1 )
//   {
//     return 0.0;
//   }
//   else
//   {
//     if( rij > p.rc ) { rij = p.rc; }
//     double rij_r1 = rij - p.r1;
//     double rij_r1_2 = rij_r1 * rij_r1;
//     double rij_r1_3 = rij_r1_2 * rij_r1;
//     return A*rij_r1_2 + B*rij_r1_3;
//   }
// }

// static inline double zbl_S(const ZBLParms& p, double rij, double A, double B, double C)
// {
//   if( rij < p.r1 )
//   {
//     return C;
//   }
//   else
//   {
//     if( rij > p.rc ) { rij = p.rc; }
//     double rij_r1 = rij - p.r1;
//     double rij_r1_2 = rij_r1 * rij_r1;
//     double rij_r1_3 = rij_r1_2 * rij_r1;
//     double rij_r1_4 = rij_r1_2 * rij_r1_2;
//     return (A/3.0)*rij_r1_3 + (B/4.0)*rij_r1_4 + C;
//   }
// }

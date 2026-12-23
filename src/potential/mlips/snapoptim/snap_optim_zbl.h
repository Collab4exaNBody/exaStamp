/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements.  See the NOTICE file
distributed with this work for additional information
regarding copyright ownership.  The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License.  You may obtain a copy of the License at

  http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied.  See the License for the
specific language governing permissions and limitations
under the License.
*/
#pragma once

// Optional ZBL repulsion of snap_force_optim (slot zbl: { r1, rc }), same function as zbl_multi_force (pair_potentials/zbl,
// LAMMPS pair_style zbl): ZBL screened Coulomb, brought to zero (value, first and second derivatives) between r1 and rc.
// It uses the packed positions, the neighbor index list and the accumulators of the SNAP kernels: no other pack, list
// or unpack. The SNAP pair list cannot be used, it stops at the SNAP cutoff, which may be shorter than rc.

#include <yaml-cpp/yaml.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_math.h>
#include <onika/log.h>
#include <onika/physics/units.h>
#include <onika/physics/constants.h>
#include <onika/parallel/block_parallel_for.h>
#include <exaStamp/yaml_check_keys.h>

#include "snap_optim_kernels.h"

#include <cmath>
#include <vector>

namespace exaStamp
{
  namespace snap_optim
  {
    struct SnapOptimZblParams
    {
      double r1 = 0.0;  // start of the switching function
      double rc = 0.0;  // cutoff
    };

    // coefficients of one species pair, energies in internal units
    struct SnapOptimZblPair
    {
      double c[4];   // zze * c_k
      double d[4];   // d_k / a
      double sw1, sw2, sw3, sw4, sw5;
    };

    // unswitched ZBL: returns the energy, de = dE/dr
    ONIKA_HOST_DEVICE_FUNC inline double zbl_unswitched( const SnapOptimZblPair& p, double r, double& de )
    {
      const double rinv = 1.0 / r;
      double s = 0.0 , sp = 0.0;
      for(int k=0;k<4;k++)
      {
        const double t = p.c[k] * exp( - p.d[k] * r );
        s += t;
        sp -= p.d[k] * t;
      }
      const double e = s * rinv;
      de = ( sp - e ) * rinv;
      return e;
    }

    inline SnapOptimZblPair make_zbl_pair( double za, double zb, const SnapOptimZblParams& prm )
    {
      static constexpr double ck[4] = { 0.02817 , 0.28022 , 0.50986 , 0.18175 };
      static constexpr double dk[4] = { 0.20162 , 0.40290 , 0.94229 , 3.19980 };
      static constexpr double pzbl = 0.23 , a0 = 0.46850 , qqr2e = 14.399645;   // ang, eV.ang
      const double conv = 1e-4 * onika::physics::elementaryCharge / onika::physics::atomicMass;   // eV to internal, as in zbl_multi_force
      const double ainv = ( std::pow( za , pzbl ) + std::pow( zb , pzbl ) ) / a0;
      SnapOptimZblPair p = {};
      for(int k=0;k<4;k++) { p.c[k] = za * zb * qqr2e * conv * ck[k]; p.d[k] = dk[k] * ainv; }

      // Fc, Fc', Fc'' at rc
      const double rc = prm.rc , rinv = 1.0 / rc , tc = rc - prm.r1;
      double fcp = 0.0;
      const double fc = zbl_unswitched( p , rc , fcp );
      double s = 0.0 , sp = 0.0 , spp = 0.0;
      for(int k=0;k<4;k++) { const double t = p.c[k] * std::exp( - p.d[k] * rc ); s += t; sp += p.d[k] * t; spp += p.d[k] * p.d[k] * t; }
      const double fcpp = ( spp + 2.0 * sp * rinv + 2.0 * s * rinv * rinv ) * rinv;
      p.sw1 = ( -3.0 * fcp + tc * fcpp ) / ( tc * tc );
      p.sw2 = (  2.0 * fcp - tc * fcpp ) / ( tc * tc * tc );
      p.sw3 = p.sw1 / 3.0;
      p.sw4 = p.sw2 / 4.0;
      p.sw5 = -fc + ( tc / 2.0 ) * fcp - ( tc * tc / 12.0 ) * fcpp;
      return p;
    }

    // all species pairs, [ta*n+tb]
    template<class SpeciesT>
    inline std::vector<SnapOptimZblPair> make_zbl_pairs( const SpeciesT& species, const SnapOptimZblParams& prm )
    {
      const size_t n = species.size();
      std::vector<SnapOptimZblPair> pairs;
      for(size_t a=0;a<n;a++)
      {
        if( species[a].m_z == 0 ) onika::fatal_error() << "snap_force_optim: zbl needs the atomic number z of species " << species[a].name() << std::endl;
        for(size_t b=0;b<n;b++) pairs.push_back( make_zbl_pair( species[a].m_z , species[b].m_z , prm ) );
      }
      return pairs;
    }

    // ---------------------------------------------------------------------------------------------------------
    // per step: block of AtomsPerBlock consecutive owned atoms, one atom per thread, over its full neighbor index list
    // (coalesced: consecutive owned atoms of a cell are consecutive in the list). Each pair is computed from both
    // sides, only atom i is written: no atomics. Launched after the SNAP kernels, which assign the energies.
    template<bool HasXForm, bool HasVirial>
    struct SnapOptimZblFunctor
    {
      static inline constexpr int AtomsPerBlock = 64;

      const SnapOptimZblPair * m_pairs = nullptr;  // [ti*m_nspecies+tj]
      int m_nspecies = 0;
      double m_r1 = 0.0;
      double m_rc = 0.0;
      const uint32_t * m_owned = nullptr;
      size_t m_nowned = 0;
      const PackedPosition * m_pos = nullptr;
      const uint32_t * m_nbh = nullptr;
      const uint32_t * m_count = nullptr;
      size_t m_stride = 0;
      LinearXForm m_xform = {};
      Vec3d * m_force = nullptr;
      double * m_energy = nullptr;   // null: no energy this step
      Mat3d * m_virial = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t b ) const
      {
        for(int a=ONIKA_CU_THREAD_IDX; a<AtomsPerBlock; a+=ONIKA_CU_BLOCK_SIZE)
        {
          const size_t k = size_t(b) * AtomsPerBlock + a;
          if( k >= m_nowned ) continue;
          const size_t i = m_owned[k];
          const PackedPosition pi = m_pos[i];
          const SnapOptimZblPair * __restrict__ row = m_pairs + int( pi.type ) * m_nspecies;
          const unsigned int nn = m_count[i];
          double fx = 0.0 , fy = 0.0 , fz = 0.0 , ep = 0.0;
          double v[9] = { 0. , 0. , 0. , 0. , 0. , 0. , 0. , 0. , 0. };
          for(unsigned int nb=0; nb<nn; nb++)
          {
            const PackedPosition pj = m_pos[ m_nbh[ size_t(nb) * m_stride + i ] ];
            Vec3d dr = { pj.x - pi.x , pj.y - pi.y , pj.z - pi.z };
            if constexpr ( HasXForm ) dr = m_xform.transformCoord( dr );
            const double rsq = dr.x*dr.x + dr.y*dr.y + dr.z*dr.z;
            if( ! ( rsq < m_rc*m_rc && rsq > 1.e-20 ) ) continue;
            const SnapOptimZblPair & p = row[ int( pj.type ) ];
            const double r = sqrt( rsq );
            double de = 0.0;
            double e = zbl_unswitched( p , r , de ) + p.sw5;
            if( r > m_r1 )
            {
              const double t = r - m_r1;
              de += t*t * ( p.sw1 + p.sw2*t );
              e += t*t*t * ( p.sw3 + p.sw4*t );
            }
            const double s = de / r;
            const double gx = s * dr.x , gy = s * dr.y , gz = s * dr.z;
            fx += gx; fy += gy; fz += gz;
            ep += 0.5 * e;
            if constexpr ( HasVirial )
            {
              v[0] -= 0.5*gx*dr.x; v[1] -= 0.5*gx*dr.y; v[2] -= 0.5*gx*dr.z;
              v[3] -= 0.5*gy*dr.x; v[4] -= 0.5*gy*dr.y; v[5] -= 0.5*gy*dr.z;
              v[6] -= 0.5*gz*dr.x; v[7] -= 0.5*gz*dr.y; v[8] -= 0.5*gz*dr.z;
            }
          }
          m_force[i].x += fx; m_force[i].y += fy; m_force[i].z += fz;
          if( m_energy != nullptr ) m_energy[i] += ep;
          if constexpr ( HasVirial )
          {
            if( m_virial != nullptr )
            {
              double * w = & m_virial[i].m11;   // Mat3d: m11 m12 m13 m21 ... row-major
              for(int c=0;c<9;c++) w[c] += v[c];
            }
          }
        }
      }
    };

  }
}

namespace onika
{
  namespace parallel
  {
    template<bool X, bool V> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimZblFunctor<X,V> > { static inline constexpr bool CudaCompatible = true; };
  }
}

namespace YAML
{
  template<> struct convert< exaStamp::snap_optim::SnapOptimZblParams >
  {
    static inline bool decode( const Node& node , exaStamp::snap_optim::SnapOptimZblParams& v )
    {
      using onika::physics::Quantity;
      if( ! node.IsMap() ) return false;
      exaStamp::check_yaml_keys( node , { "r1" , "rc" } , "snap_force_optim zbl" );
      if( ! node["r1"] || ! node["rc"] ) return false;
      v.r1 = node["r1"].as<Quantity>().convert();
      v.rc = node["rc"].as<Quantity>().convert();
      if( ! ( v.r1 >= 0.0 && v.rc > v.r1 ) ) onika::fatal_error() << "snap_force_optim zbl: needs 0 <= r1 < rc" << std::endl;
      return true;
    }
  };
}

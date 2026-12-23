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

// Option zbl_in_force of snap_force_optim: table of the ZBL constants of the pairs of types and pair list kernel
// that also takes the neighbors inside the ZBL cutoff but outside the SNAP pair list. The ZBL kernel of the default
// path (slot zbl without zbl_in_force) is in snap_optim_zbl.h.

#pragma once

#include <onika/cuda/cuda.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <onika/physics/constants.h>
#include <exanb/core/xform.h>

#include "../../pair_potentials/zbl/potential.h"
// potential.h is also the parameter file of the pair potential template: drop its template selectors
#undef USTAMP_POTENTIAL_NAME
#undef USTAMP_POTENTIAL_PARAMS
#undef USTAMP_POTENTIAL_COMPUTE
#undef USTAMP_POTENTIAL_PAIR_PARAMS_EXTRACT
#undef USTAMP_POTENTIAL_ENABLE_CUDA

#include "snap_optim_kernels.h"

namespace exaStamp
{
  namespace snap_optim
  {
    using namespace exanb;

    // ---------------------------------------------------------------------------------------------------------
    // Option zbl_in_force: the ZBL term of the pairs of the SNAP pair list is computed by the force kernel
    // (force_lane_block), which reads the geometry of each pair anyway, with the constants of the pair of types from
    // a table (snap_optim_zbl_pair.h). No ZBL kernel, no second pass over the neighbor lists and positions.

    // the table: constants of zbl_compute_energy_t for each pair of types, computed with the functions of potential.h
    inline ZblPairTable zbl_pair_table( const ZBLParms& p, const unsigned int * z, int ntypes, double scale )
    {
      ZblPairTable t = {};
      t.on = true;
      t.ntypes = ntypes;
      t.r1 = p.r1;
      t.rc = p.rc;
      t.scale = scale;
      for(int e=0;e<3;e++)
      {
        const int ta = ( e == 2 ) ? 0 : e , tb = ( e == 2 ) ? 1 : e;
        if( ta >= ntypes || tb >= ntypes ) continue;
        const unsigned int za = z[ta] , zb = z[tb];   // ordered by type, as zbl_multi_force
        ZblPairConst & c = t.c[e];
        const double qqr2e = 14.399645;
        const double qelectron = 1.0;
        const double ainv = ( zbl_pow( double(za) , double(p.pzbl) ) + zbl_pow( double(zb) , double(p.pzbl) ) ) / double(p.a0);
        c.c1 = p.c1; c.c2 = p.c2; c.c3 = p.c3; c.c4 = p.c4;
        c.d1a = double(p.d1)*ainv;
        c.d2a = double(p.d2)*ainv;
        c.d3a = double(p.d3)*ainv;
        c.d4a = double(p.d4)*ainv;
        c.zze = double(za) * double(zb) * qqr2e * qelectron * qelectron;
        const double tc = p.rc - p.r1;
        const double fc = e_zbl<double>( p, p.rc, c.d1a, c.d2a, c.d3a, c.d4a, c.zze );
        const double fcp = dzbldr<double>( p, p.rc, c.d1a, c.d2a, c.d3a, c.d4a, c.zze );
        const double fcpp = d2zbldr2<double>( p, p.rc, c.d1a, c.d2a, c.d3a, c.d4a, c.zze );
        const double swa = (-3.0*fcp + tc*fcpp)/(tc*tc);
        const double swb = ( 2.0*fcp - tc*fcpp)/(tc*tc*tc);
        const double swc = -fc + (tc/2.0)*fcp - (tc*tc/12.0)*fcpp;
        c.sw1 = swa;
        c.sw2 = swb;
        c.sw3 = swa/3.0;
        c.sw4 = swb/4.0;
        c.sw5 = swc;
      }
      return t;
    }

    // zbl_in_force: pair list kernel (SnapOptimPairListFunctor, same pair list, pair geometry and U accumulator)
    // that also takes the neighbors inside the ZBL cutoff but outside the SNAP pair list (ZBL cutoff larger than the
    // SNAP cutoff of the pair; few of them or none): their ZBL force and virial are added to the buffers of the atom
    // here (the buffers are zeroed by the pack kernel, nothing else has written them yet) and their ZBL energy goes to
    // m_zbl_e[k], which the force kernel adds to the energy buffer after the Y kernel has assigned it.
    template<class RealT, int TwoJ, bool HasXForm, bool HasVirial>
    struct SnapOptimPairListZblFunctor
    {
      static inline constexpr int NH = half_size(TwoJ);
      static inline constexpr int MaxNeighbors = 256;

      SnapOptimTablesView m_t;
      const uint32_t * m_owned = nullptr;
      const PackedPosition * m_pos = nullptr;
      const uint32_t * m_nbh = nullptr;
      const uint32_t * m_count = nullptr;
      size_t m_stride = 0;
      LinearXForm m_xform = {};
      uint32_t * m_pair_j = nullptr; // [k*m_pair_width+n]
      uint32_t * m_npair = nullptr;  // [k]
      unsigned int m_pair_width = 0;
      Cplx<RealT> * m_uh = nullptr;  // [k*NH+h], zeroed here (nullptr: not zeroed, the U kernel overwrites it)
      double * m_geom = nullptr;     // optional [(k*m_pair_width+n)*5]: a_r, a_i, b_r, b_i, sfac*w of pair n
      ForceLaneGeom * m_fgeom = nullptr;   // optional [k*m_pair_width+n], needs m_geom (force_lane_geom with u_lane_geom)
      // ZBL
      ZblPairTable m_zbl = {};
      Vec3d * m_force = nullptr;     // [global particle index]
      double * m_zbl_e = nullptr;    // [k], null if no energy requested
      Mat3d * m_virial = nullptr;    // null without virial field

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t k ) const
      {
        const int tid = ONIKA_CU_THREAD_IDX;
        const int bs = ONIKA_CU_BLOCK_SIZE;
        ONIKA_CU_BLOCK_SHARED uint8_t s_inside[MaxNeighbors];   // 1: in the pair list, 2: outside the pair list and inside the ZBL cutoff
        ONIKA_CU_BLOCK_SHARED uint32_t s_nbh[MaxNeighbors];
        const size_t i = m_owned[k];
        const PackedPosition pi = m_pos[i];
        const int itype = int( pi.type );
        const unsigned int nn = m_count[i];
        const double rc2 = m_zbl.rc * m_zbl.rc;
        for(unsigned int nb=tid; nb<nn; nb+=bs)
        {
          PairGeometry g; double rcut;
          const uint32_t jg = m_nbh[ size_t(nb) * m_stride + i ];
          const PackedPosition pj = m_pos[ jg ];
          s_nbh[nb] = jg;
          const bool inside = pair_geometry<HasXForm>( m_t, pi, itype, pj, m_xform, g, rcut );
          uint8_t flag = inside ? 1 : 0;
          if( ! inside )
          {
            Vec3d dr = { pj.x - pi.x , pj.y - pi.y , pj.z - pi.z };
            if constexpr ( HasXForm ) dr = m_xform.transformCoord( dr );
            const double d2 = dr.x*dr.x + dr.y*dr.y + dr.z*dr.z;
            if( d2 <= rc2 && d2 > 0.0 ) flag = 2;
          }
          s_inside[nb] = flag;
        }
        if( m_uh != nullptr ) for(int h=tid; h<NH; h+=bs) m_uh[ size_t(k) * NH + h ] = Cplx<RealT>{ RealT(0) , RealT(0) };
        ONIKA_CU_BLOCK_SYNC();
        if( m_geom != nullptr ) for(unsigned int nb=tid; nb<nn; nb+=bs) if( s_inside[nb] == 1 )
        {
          unsigned int p = 0;
          for(unsigned int q=0; q<nb; q++) p += ( s_inside[q] & 1 );   // position in the pair list
          PairGeometry g; double rcut;
          pair_geometry<HasXForm>( m_t, pi, itype, m_pos[ s_nbh[nb] ], m_xform, g, rcut );
          double * __restrict__ o = m_geom + ( size_t(k) * m_pair_width + p ) * 5;
          o[0] = g.a_r; o[1] = g.a_i; o[2] = g.b_r; o[3] = g.b_i; o[4] = g.sfac_w;
          if( m_fgeom != nullptr ) m_fgeom[ size_t(k) * m_pair_width + p ] = force_lane_geometry_pg( m_t , g , rcut , int( m_pos[ s_nbh[nb] ].type ) );
        }
        if( tid == 0 )
        {
          unsigned int np = 0;
          bool any = false;
          double fx = 0.0 , fy = 0.0 , fz = 0.0 , ep = 0.0;
          Mat3d vir = { 0.,0.,0., 0.,0.,0., 0.,0.,0. };
          for(unsigned int nb=0; nb<nn; nb++)
          {
            const uint8_t flag = s_inside[nb];
            if( flag == 1 ) m_pair_j[ size_t(k) * m_pair_width + (np++) ] = s_nbh[nb];
            else if( flag == 2 )
            {
              // as the ZBL kernel
              const PackedPosition pj = m_pos[ s_nbh[nb] ];
              Vec3d dr = { pj.x - pi.x , pj.y - pi.y , pj.z - pi.z };
              if constexpr ( HasXForm ) dr = m_xform.transformCoord( dr );
              const double r = sqrt( dr.x*dr.x + dr.y*dr.y + dr.z*dr.z );
              double e = 0.0 , de = 0.0;
              zbl_pair_eval( m_zbl , itype , int( pj.type ) , r , e , de );
              de /= r;
              const Vec3d fe = { de * dr.x , de * dr.y , de * dr.z };
              fx += fe.x;
              fy += fe.y;
              fz += fe.z;
              ep += .5 * e;
              if constexpr ( HasVirial ) vir += tensor(fe,dr) * -0.5;
              any = true;
            }
          }
          m_npair[k] = np;
          if( any )
          {
            m_force[i].x += fx; m_force[i].y += fy; m_force[i].z += fz;
            if constexpr ( HasVirial ) m_virial[i] += vir;
          }
          if( m_zbl_e != nullptr ) m_zbl_e[k] = ep;
        }
      }
    };

  }
}

namespace onika
{
  namespace parallel
  {
    template<class R, int T, bool X, bool V> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimPairListZblFunctor<R,T,X,V> > { static inline constexpr bool CudaCompatible = true; };
  }
}

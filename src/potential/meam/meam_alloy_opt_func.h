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

#include "meam_alloy.h"

#include <exaStamp/ell_neighbors.h>
#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_launch.h>

#include <algorithm>
#include <cfloat>
#include <cstdint>
#include <memory>

// Kernels of meam_alloy_force_opt: same energy and forces as MeamAlloyForceComputeFunctor, in three passes over the atoms.
//
//   1. MeamScreenFunctor, single precision: which neighbors are not screened (4 of 35 in SiC), and which (pair, screening atom)
//      need the exact screening function: partial screening, or too close to a limit for single precision.
//   2. MeamPairFunctor, double precision, on these neighbors only: screening, densities, embedding, forces at constant screening.
//   3. MeamTripleFunctor, double precision: forces through the screening, for the (pair, screening atom) of pass 1 only.
//
// Pass 1 never decides within its error bound, so that the results are those of double precision.

namespace exaStamp
{
  struct alignas(16) MeamFloat4 { float x, y, z, w; };

  struct MeamOptView
  {
    static constexpr int ELEMENT_SHIFT = 28;            // atom and its element in one word
    static constexpr uint32_t INDEX_MASK = ( 1u << ELEMENT_SHIFT ) - 1u;
    static constexpr int SLOT_BITS = 16;                // triple: ( pair << SLOT_BITS ) | position of the screening atom in the row
    static constexpr uint32_t SLOT_MASK = ( 1u << SLOT_BITS ) - 1u;

    // rows by slices (see MeamNeighborsView), of 32 atoms on a GPU: the threads of a warp read one block of memory
    uint32_t* j = nullptr;                              // neighbors within Rcut
    MeamFloat4* d = nullptr;                            // r_j - r_i , element
    uint32_t* count = nullptr;
    uint32_t* pj = nullptr;                             // unscreened neighbors (pairs), same coding as j
    double* ps = nullptr;                               // pass 2: screening of the pair, then its derivative factor for pass 3
    uint32_t* npairs = nullptr;
    uint32_t* tri = nullptr;                            // triples, in the order of the pairs
    uint32_t* ntri = nullptr;
    size_t cap = 0, tcap = 0;                           // row lengths
    size_t slice = 1;
    ONIKA_HOST_DEVICE_FUNC inline size_t row( size_t i ) const { return ( i / slice ) * cap * slice + i % slice; }
    ONIKA_HOST_DEVICE_FUNC inline size_t trow( size_t i ) const { return ( i / slice ) * tcap * slice + i % slice; }
  };

  struct MeamOptEmit
  {
    static constexpr bool kColumn = true;
    MeamOptView v;
    unsigned int* flags = nullptr;                      // rows over cap, longest of them
    ONIKA_HOST_DEVICE_FUNC inline bool active() const { return v.count != nullptr; }
    ONIKA_HOST_DEVICE_FUNC inline void col( size_t i, int64_t c, uint32_t jf, int, int tj, const exanb::Vec3d& r, double ) const
    {
      if( size_t(c) >= v.cap ) return;
      const size_t q = v.row( i ) + size_t(c) * v.slice;
      v.j[q] = jf | ( uint32_t(tj) << MeamOptView::ELEMENT_SHIFT );
      v.d[q] = MeamFloat4{ float( r.x ), float( r.y ), float( r.z ), float( tj ) };
    }
    ONIKA_HOST_DEVICE_FUNC inline void end_row( size_t i, int64_t entries ) const
    {
      v.count[i] = uint32_t( size_t(entries) < v.cap ? size_t(entries) : v.cap );
      if( size_t(entries) > v.cap )
      {
        ONIKA_CU_ATOMIC_ADD( flags[0] , 1u );
        ONIKA_CU_ATOMIC_MAX( flags[1] , static_cast<unsigned int>( entries ) );
      }
    }
  };

  // storage (see reactive::build_column_list), kept from step to step
  struct MeamOptNeighbors
  {
    using emit_type = MeamOptEmit;
    struct Buffers { EllBuffer<uint32_t> j, count, pj, npairs, tri, ntri; EllBuffer<MeamFloat4> d; EllBuffer<double> ps; };
    std::shared_ptr<Buffers> buffers;
    reactive::DeviceArray<unsigned int> flags;
    MeamOptView view;
    size_t cap = 0;
    size_t tcap = 16;

    inline size_t rows( size_t n ) const { return ( ( n + view.slice - 1 ) / view.slice ) * view.slice; }
    inline MeamOptEmit make_emit( size_t n, bool gpu )
    {
      if( n >= size_t( MeamOptView::INDEX_MASK ) ) exanb::fatal_error() << "MEAM: too many atoms in a sub-domain (" << n << ")" << std::endl;
      if( cap > size_t( MeamOptView::SLOT_MASK ) ) exanb::fatal_error() << "MEAM: too many neighbors (" << cap << ")" << std::endl;
      if( buffers == nullptr ) buffers = std::make_shared<Buffers>();
      view.cap = cap;
      view.slice = gpu ? 32 : 1;
      const size_t na = std::max( n , size_t(1) ), ne = std::max( rows( n ) * cap , size_t(1) );
      buffers->j.reserve( ne, gpu ); buffers->d.reserve( ne, gpu ); buffers->pj.reserve( ne, gpu ); buffers->ps.reserve( ne, gpu );
      buffers->count.reserve( na, gpu ); buffers->npairs.reserve( na, gpu ); buffers->ntri.reserve( na, gpu );
      view.j = buffers->j.data(); view.d = buffers->d.data(); view.pj = buffers->pj.data(); view.ps = buffers->ps.data();
      view.count = buffers->count.data(); view.npairs = buffers->npairs.data(); view.ntri = buffers->ntri.data();
      reserve_triples( n, gpu );
      reset_flags( gpu );
      return MeamOptEmit{ view, flags.data() };
    }
    inline void reserve_triples( size_t n, bool gpu )
    {
      view.tcap = tcap;
      buffers->tri.reserve( std::max( rows( n ) * tcap , size_t(1) ) , gpu );
      view.tri = buffers->tri.data();
    }
    inline void reset_flags( bool gpu ) { flags.resize( 2, gpu ); flags.host()[0] = flags.host()[1] = 0; flags.to_device( 2 ); }
    inline bool complete() { flags.to_host( 2 ); return flags.host()[0] == 0; }
    inline size_t longest() const { return flags.m_host[1]; }
  };

  // screening limits in single precision: { Cmin, Cmax } of (i,j,k) at ( ti*n + tj )*n + tk
  struct MeamLimits { float cmin, cmax; };

  // Pass 1. Atoms k that screen a pair are mostly the nearest neighbors of i: the 4 nearest ones, kept in registers, remove most
  // of the pairs with the same few operations for all the threads. Only the others are tested against the whole row.
  struct MeamScreenFunctor
  {
    MeamOptView v;
    const MeamLimits* __restrict__ limits = nullptr;
    const int* __restrict__ type = nullptr;
    int nelements = 1;
    float rc2 = 0.f;
    unsigned int* flags = nullptr;                      // rows of triples over tcap, longest of them

    static constexpr int NEAREST = 4;

    // 0: k has no effect on the pair, 1: k screens it completely, 2: to be computed in double precision.
    // Errors: a squared distance is known within 8 u s, with s the sum of the three and u = FLT_EPSILON/2; num and den, products of
    // two of them, within 95 u s^2 and 55 u s^2. The bound e is more than twice the error of num - C den.
    ONIKA_HOST_DEVICE_FUNC static inline int test( float rij2, float rik2, float rjk2, const MeamLimits& c )
    {
      const float s = rij2 + rik2 + rjk2;
      const float e = 128.f * FLT_EPSILON * s * s;
      const float u = rik2 - rjk2;
      const float den = rij2 * rij2 - u * u;
      const float num = 2.f * rij2 * ( rik2 + rjk2 ) - u * u - rij2 * rij2;
      const float ec = e * ( 1.f + c.cmax );
      if( den < -e || num - c.cmax * den > ec ) return 0;
      if( den > e && c.cmin * den - num > ec ) return 1;
      return 2;
    }

    // limits of the pair (i,j) for the elements of k: two of them in registers
    struct PairLimits
    {
      MeamLimits a, b;
      const MeamLimits* t;
      ONIKA_HOST_DEVICE_FUNC inline MeamLimits operator () ( float ek ) const
      {
        if( ek == 0.f ) return a;
        if( ek == 1.f ) return b;
        return t[ int( ek ) ];
      }
    };
    ONIKA_HOST_DEVICE_FUNC inline PairLimits pair_limits( int ti, float ej ) const
    {
      const MeamLimits* t = limits + ( ti * nelements + int( ej ) ) * nelements;
      return PairLimits{ t[0], t[ nelements > 1 ? 1 : 0 ], t };
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      const int n = int( v.count[i] );                  // 0 for the ghost atoms
      v.npairs[i] = 0; v.ntri[i] = 0;
      if( n == 0 ) return;
      const int ti = type[i];
      const size_t row = v.row( i ), slice = v.slice;
      const MeamFloat4* __restrict__ d = v.d + row;

      // ---- nearest neighbors ----
      MeamFloat4 q[NEAREST];
      float q2[NEAREST];
      int qk[NEAREST];
      for(int m=0;m<NEAREST;m++) { q[m] = MeamFloat4{ 0.f, 0.f, 0.f, 0.f }; q2[m] = FLT_MAX; qk[m] = -1; }
      for(int k=0;k<n;k++)
      {
        MeamFloat4 a = d[ size_t(k) * slice ];
        float a2 = a.x*a.x + a.y*a.y + a.z*a.z;
        int ak = k;
        for(int m=0;m<NEAREST;m++)
        {
          const bool s = a2 < q2[m];
          const MeamFloat4 b = q[m]; const float b2 = q2[m]; const int bk = qk[m];
          q[m].x = s ? a.x : b.x; q[m].y = s ? a.y : b.y; q[m].z = s ? a.z : b.z; q[m].w = s ? a.w : b.w; q2[m] = s ? a2 : b2; qk[m] = s ? ak : bk;
          a.x = s ? b.x : a.x; a.y = s ? b.y : a.y; a.z = s ? b.z : a.z; a.w = s ? b.w : a.w; a2 = s ? b2 : a2; ak = s ? bk : ak;
        }
      }

      // ---- pairs not screened by them: positions in the row, kept in pj ----
      uint32_t* __restrict__ pj = v.pj + row;
      int nc = 0;
      const float rc2_max = rc2 * ( 1.f + 16.f * FLT_EPSILON );     // pass 2 compares in double precision
      for(int j=0;j<n;j++)
      {
        const MeamFloat4 a = d[ size_t(j) * slice ];
        const float a2 = a.x*a.x + a.y*a.y + a.z*a.z;
        if( a2 > rc2_max ) continue;
        const PairLimits c = pair_limits( ti, a.w );
        bool screened = false;
        for(int m=0;m<NEAREST;m++)
        {
          const float x = q[m].x - a.x, y = q[m].y - a.y, z = q[m].z - a.z;
          screened = screened || ( qk[m] >= 0 && qk[m] != j && test( a2, q2[m], x*x + y*y + z*z, c( q[m].w ) ) == 1 );
        }
        if( ! screened ) { pj[ size_t(nc) * slice ] = uint32_t( j ); ++ nc; }
      }

      // ---- the others against the whole row. Few of them are screened, so two plain loops: the threads of a warp stay at the
      // same k and read consecutive addresses ----
      uint32_t* __restrict__ tri = v.tri + v.trow( i );
      int np = 0, nt = 0, longest = 0;
      for(int c=0;c<nc;c++)
      {
        const int j = int( pj[ size_t(c) * slice ] );
        const MeamFloat4 a = d[ size_t(j) * slice ];
        const float a2 = a.x*a.x + a.y*a.y + a.z*a.z;
        const PairLimits lim = pair_limits( ti, a.w );
        const int nt0 = nt;
        bool screened = false;
        for(int k=0; k<n && ! screened; k++)
        {
          const MeamFloat4 b = d[ size_t(k) * slice ];
          const float x = b.x - a.x, y = b.y - a.y, z = b.z - a.z;
          const int r = k == j ? 0 : test( a2, b.x*b.x + b.y*b.y + b.z*b.z, x*x + y*y + z*z, lim( b.w ) );
          if( r == 2 )
          {
            if( size_t(nt) < v.tcap ) tri[ size_t(nt) * slice ] = ( uint32_t( np ) << MeamOptView::SLOT_BITS ) | uint32_t( k );
            ++ nt;
          }
          screened = r == 1;
        }
        longest = nt > longest ? nt : longest;
        if( screened ) nt = nt0;                        // its triples are not needed
        else
        {
          pj[ size_t(np) * slice ] = v.j[ row + size_t(j) * slice ];   // np <= c: already read
          ++ np;
        }
      }
      v.npairs[i] = uint32_t( np );
      v.ntri[i] = uint32_t( nt );
      if( size_t(longest) > v.tcap )
      {
        ONIKA_CU_ATOMIC_ADD( flags[0] , 1u );
        ONIKA_CU_ATOMIC_MAX( flags[1] , static_cast<unsigned int>( longest ) );
      }
    }
  };

  // r_j - r_i in double precision, from the packed positions of the atoms (reactive::BondList::pos4)
  struct MeamDistance
  {
    const double* __restrict__ pos4 = nullptr;
    exanb::Mat3d xform;
    bool identity = true;
    ONIKA_HOST_DEVICE_FUNC inline exanb::Vec3d operator () ( size_t i, size_t j ) const
    {
      const double* __restrict__ a = pos4 + 4*i;
      const double* __restrict__ b = pos4 + 4*j;
      const exanb::Vec3d d = { b[0] - a[0], b[1] - a[1], b[2] - a[2] };
      if( identity ) return d;
      return xform * d;
    }
  };

  // Pass 2
  struct MeamPairFunctor
  {
    const MeamAlloyPotential* __restrict__ pot = nullptr;
    MeamOptView v;
    MeamDistance dist;
    const int* __restrict__ type = nullptr;
    double* __restrict__ f = nullptr;
    double* __restrict__ ep = nullptr;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      if( v.count[i] == 0 ) return;
      const MeamAlloyPotential& m = *pot;
      const int np = int( v.npairs[i] ), nt = int( v.ntri[i] ), ti = type[i];
      const size_t row = v.row( i ), slice = v.slice;
      const uint32_t* __restrict__ pj = v.pj + row;
      const uint32_t* __restrict__ tri = v.tri + v.trow( i );
      double* __restrict__ ps = v.ps + row;

      // ---- screening ----
      for(int c=0;c<np;c++) ps[ size_t(c) * slice ] = 1.0;
      for(int t=0;t<nt;t++)
      {
        const uint32_t w = tri[ size_t(t) * slice ];
        const size_t c = w >> MeamOptView::SLOT_BITS;
        const uint32_t wj = pj[ c * slice ], wk = v.j[ row + size_t( w & MeamOptView::SLOT_MASK ) * slice ];
        const exanb::Vec3d rj = dist( i, wj & MeamOptView::INDEX_MASK ), rk = dist( i, wk & MeamOptView::INDEX_MASK );
        const double x = rk.x - rj.x, y = rk.y - rj.y, z = rk.z - rj.z;
        double num, den;
        if( ! meam_screening_ellipse( rj.x*rj.x + rj.y*rj.y + rj.z*rj.z, rk.x*rk.x + rk.y*rk.y + rk.z*rk.z, x*x + y*y + z*z, num, den ) ) continue;
        const int tj = int( wj >> MeamOptView::ELEMENT_SHIFT ), tk = int( wk >> MeamOptView::ELEMENT_SHIFT );
        if( num >= m.Cmax[ti][tj][tk] * den ) continue;
        ps[ c * slice ] *= num <= m.Cmin[ti][tj][tk] * den ? 0.0 : meam_cutoff( ( num / den - m.Cmin[ti][tj][tk] ) * m.inv_dC[ti][tj][tk] );
      }

      // ---- densities ----
      MeamDensity D;
      for(int c=0;c<np;c++)
      {
        const double S = ps[ size_t(c) * slice ];
        if( S == 0.0 ) continue;
        const uint32_t wj = pj[ size_t(c) * slice ];
        const exanb::Vec3d d = dist( i, wj & MeamOptView::INDEX_MASK );
        const double r2 = d.x*d.x + d.y*d.y + d.z*d.z;
        if( r2 >= m.rc2 ) { ps[ size_t(c) * slice ] = 0.0; continue; }
        const auto& e = m.p[ wj >> MeamOptView::ELEMENT_SHIFT ];
        const double r = sqrt( r2 ), inv_r = 1.0 / r;
        const double w = S * meam_cutoff( ( m.rc - r ) * m.inv_rp );
        double rho[4];
        m.rhoi( e, r, rho );
        for(int l=0;l<4;l++) rho[l] *= w;
        D.add( d.x * inv_r, d.y * inv_r, d.z * inv_r, rho );
        if( m.t_average != 2 )
        {
          D.t[0] += rho[0] * e.t1; D.t[1] += rho[0] * e.t2; D.t[2] += rho[0] * e.t3;
          if( m.t_average == 1 ) { D.tt[0] += rho[0] * e.t1 * e.t1; D.tt[1] += rho[0] * e.t2 * e.t2; D.tt[2] += rho[0] * e.t3 * e.t3; }
        }
      }

      // ---- embedding ----
      MeamEmbedding M;
      double Ei = m.rho( m.p[ti], D, M );

      // ---- forces at constant screening ----
      double fx = 0.0, fy = 0.0, fz = 0.0;
      for(int c=0;c<np;c++)
      {
        const double S = ps[ size_t(c) * slice ];
        if( S == 0.0 ) continue;
        const uint32_t wj = pj[ size_t(c) * slice ];
        const size_t j = wj & MeamOptView::INDEX_MASK;
        const int tj = int( wj >> MeamOptView::ELEMENT_SHIFT );
        const exanb::Vec3d d = dist( i, j );
        const double r = sqrt( d.x*d.x + d.y*d.y + d.z*d.z );
        double dphi, gx, gy, gz, dfc;
        const double half_phi = 0.5 * m.phi( ti, tj, r, dphi );
        const double e_w = half_phi + m.derivedRhoS( m.p[tj], M, d.x, d.y, d.z, r, gx, gy, gz );   // dE_i / dw_ij
        const double fc = meam_cutoff( ( m.rc - r ) * m.inv_rp , dfc );
        const double w = S * fc;
        Ei += w * half_phi;
        const double a = ( 0.5 * w * dphi - S * dfc * m.inv_rp * e_w ) / r;
        const double fjx = w * gx + a * d.x, fjy = w * gy + a * d.y, fjz = w * gz + a * d.z;     // minus the force on j
        fx += fjx; fy += fjy; fz += fjz;
        ONIKA_CU_ATOMIC_ADD( f[3*j] , -fjx ); ONIKA_CU_ATOMIC_ADD( f[3*j+1] , -fjy ); ONIKA_CU_ATOMIC_ADD( f[3*j+2] , -fjz );
        ps[ size_t(c) * slice ] = 2.0 * w * e_w;        // for pass 3
      }
      ONIKA_CU_ATOMIC_ADD( f[3*i] , fx ); ONIKA_CU_ATOMIC_ADD( f[3*i+1] , fy ); ONIKA_CU_ATOMIC_ADD( f[3*i+2] , fz );
      ep[i] = Ei;
    }
  };

  // Pass 3
  struct MeamTripleFunctor
  {
    const MeamAlloyPotential* __restrict__ pot = nullptr;
    MeamOptView v;
    MeamDistance dist;
    const int* __restrict__ type = nullptr;
    double* __restrict__ f = nullptr;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      const int nt = int( v.ntri[i] );                  // 0 for the ghost atoms
      if( nt == 0 ) return;
      const MeamAlloyPotential& m = *pot;
      const int ti = type[i];
      const size_t row = v.row( i ), slice = v.slice;
      const uint32_t* __restrict__ tri = v.tri + v.trow( i );
      double fx = 0.0, fy = 0.0, fz = 0.0;
      double gx = 0.0, gy = 0.0, gz = 0.0;              // force on the atom j of the present pair
      size_t j = i;
      for(int t=0;t<nt;t++)
      {
        const uint32_t w = tri[ size_t(t) * slice ];
        const size_t c = w >> MeamOptView::SLOT_BITS;
        const double dE = v.ps[ row + c * slice ];
        if( dE == 0.0 ) continue;
        const uint32_t wj = v.pj[ row + c * slice ], wk = v.j[ row + size_t( w & MeamOptView::SLOT_MASK ) * slice ];
        const size_t jn = wj & MeamOptView::INDEX_MASK, k = wk & MeamOptView::INDEX_MASK;
        const exanb::Vec3d rj = dist( i, jn ), rk = dist( i, k );
        const double x = rk.x - rj.x, y = rk.y - rj.y, z = rk.z - rj.z;
        double Sij, Sik, Sjk;
        if( ! m.screeningDerived( rj.x*rj.x + rj.y*rj.y + rj.z*rj.z, rk.x*rk.x + rk.y*rk.y + rk.z*rk.z, x*x + y*y + z*z,
                                  ti, int( wj >> MeamOptView::ELEMENT_SHIFT ), int( wk >> MeamOptView::ELEMENT_SHIFT ), Sij, Sik, Sjk ) ) continue;
        if( jn != j )
        {
          if( j != i ) { ONIKA_CU_ATOMIC_ADD( f[3*j] , gx ); ONIKA_CU_ATOMIC_ADD( f[3*j+1] , gy ); ONIKA_CU_ATOMIC_ADD( f[3*j+2] , gz ); }
          gx = gy = gz = 0.0; j = jn;
        }
        Sij *= dE; Sik *= dE; Sjk *= dE;
        gx += Sjk * x - Sij * rj.x; gy += Sjk * y - Sij * rj.y; gz += Sjk * z - Sij * rj.z;
        fx += Sij * rj.x + Sik * rk.x; fy += Sij * rj.y + Sik * rk.y; fz += Sij * rj.z + Sik * rk.z;
        ONIKA_CU_ATOMIC_ADD( f[3*k] , - Sik * rk.x - Sjk * x );
        ONIKA_CU_ATOMIC_ADD( f[3*k+1] , - Sik * rk.y - Sjk * y );
        ONIKA_CU_ATOMIC_ADD( f[3*k+2] , - Sik * rk.z - Sjk * z );
      }
      if( j != i ) { ONIKA_CU_ATOMIC_ADD( f[3*j] , gx ); ONIKA_CU_ATOMIC_ADD( f[3*j+1] , gy ); ONIKA_CU_ATOMIC_ADD( f[3*j+2] , gz ); }
      ONIKA_CU_ATOMIC_ADD( f[3*i] , fx ); ONIKA_CU_ATOMIC_ADD( f[3*i+1] , fy ); ONIKA_CU_ATOMIC_ADD( f[3*i+2] , fz );
    }
  };
}

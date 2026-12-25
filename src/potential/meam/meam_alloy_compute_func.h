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
#include <exaStamp/reactive/reactive_launch.h>

#include <algorithm>
#include <cstdint>
#include <memory>

namespace exaStamp
{
  // Neighbors within MeamAlloyPotential::Rcut of the owned atoms, filled by reactive::build_column_list. Rows are stored by
  // slices: entry c of atom i at ( (i/slice)*cap + c )*slice + i%slice. slice = 8 on a GPU (consecutive threads read consecutive
  // addresses), 1 on a CPU (a row is contiguous).
  struct MeamNeighborsView
  {
    static constexpr int ELEMENT_SHIFT = 28;            // j and its element in one word
    static constexpr uint32_t INDEX_MASK = ( 1u << ELEMENT_SHIFT ) - 1u;
    uint32_t* j = nullptr;
    double* d = nullptr;                                // [3] r_j - r_i
    double* S = nullptr;                                // screening, written and read by the force kernel
    uint32_t* count = nullptr;
    size_t cap = 0;
    size_t slice = 1;
    ONIKA_HOST_DEVICE_FUNC inline size_t row( size_t i ) const { return ( i / slice ) * cap * slice + i % slice; }
  };

  // row of one atom
  struct MeamNeighborRow
  {
    const uint32_t* __restrict__ j = nullptr;
    const double* __restrict__ d = nullptr;
    size_t stride = 1;
    size_t row = 0;
    ONIKA_HOST_DEVICE_FUNC inline size_t at( int k ) const { return row + size_t(k) * stride; }
    ONIKA_HOST_DEVICE_FUNC inline void get( int k, double& x, double& y, double& z ) const
    {
      // the 3 coordinates are stored slice by slice too: x of the slice, then y, then z
      const size_t q = ( row - row % stride + size_t(k) * stride ) * 3 + row % stride;
      x = d[q]; y = d[q+stride]; z = d[q+2*stride];
    }
    ONIKA_HOST_DEVICE_FUNC inline int type( int k ) const { return int( j[at(k)] >> MeamNeighborsView::ELEMENT_SHIFT ); }
    ONIKA_HOST_DEVICE_FUNC inline size_t index( int k ) const { return j[at(k)] & MeamNeighborsView::INDEX_MASK; }
  };

  struct MeamNeighborsEmit
  {
    static constexpr bool kColumn = true;
    MeamNeighborsView v;
    unsigned int* flags = nullptr;                      // rows over cap, longest of them
    ONIKA_HOST_DEVICE_FUNC inline bool active() const { return v.count != nullptr; }
    ONIKA_HOST_DEVICE_FUNC inline void col( size_t i, int64_t c, uint32_t jf, int, int tj, const exanb::Vec3d& r, double ) const
    {
      if( size_t(c) >= v.cap ) return;
      const size_t base = ( ( i / v.slice ) * v.cap + size_t(c) ) * v.slice, lane = i % v.slice;
      v.j[ base + lane ] = jf | ( uint32_t(tj) << MeamNeighborsView::ELEMENT_SHIFT );
      double* q = v.d + 3 * base + lane;
      q[0] = r.x; q[v.slice] = r.y; q[2*v.slice] = r.z;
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
  struct MeamNeighbors
  {
    using emit_type = MeamNeighborsEmit;
    struct Buffers { EllBuffer<uint32_t> j, count; EllBuffer<double> d, S; };
    std::shared_ptr<Buffers> buffers;
    reactive::DeviceArray<unsigned int> flags;
    MeamNeighborsView view;
    size_t cap = 0;

    inline MeamNeighborsEmit make_emit( size_t n, bool gpu )
    {
      if( n >= size_t( MeamNeighborsView::INDEX_MASK ) ) exanb::fatal_error() << "MEAM: too many atoms in a sub-domain (" << n << ")" << std::endl;
      if( buffers == nullptr ) buffers = std::make_shared<Buffers>();
      view.cap = cap;
      view.slice = gpu ? 8 : 1;
      const size_t ne = std::max( ( ( n + view.slice - 1 ) / view.slice ) * view.slice * cap , size_t(1) );
      buffers->j.reserve( ne, gpu ); buffers->S.reserve( ne, gpu ); buffers->d.reserve( 3*ne, gpu );
      buffers->count.reserve( std::max( n , size_t(1) ) , gpu );
      view.j = buffers->j.data(); view.S = buffers->S.data(); view.d = buffers->d.data(); view.count = buffers->count.data();
      flags.resize( 2, gpu );
      flags.host()[0] = flags.host()[1] = 0; flags.to_device( 2 );
      return MeamNeighborsEmit{ view, flags.data() };
    }
    inline bool complete() { flags.to_host( 2 ); return flags.host()[0] == 0; }
    inline size_t longest() const { return flags.m_host[1]; }
  };

  // Energy of one owned atom and its gradient. Same order as MeamForceComputeFunctor: screening, densities, embedding, forces.
  // f: forces of all the atoms, ghosts included (sent to their owners afterwards)
  struct MeamAlloyForceComputeFunctor
  {
    const MeamAlloyPotential* __restrict__ pot = nullptr;
    MeamNeighborsView nbh;
    const int* __restrict__ type = nullptr;
    double* __restrict__ f = nullptr;
    double* __restrict__ ep = nullptr;

    ONIKA_HOST_DEVICE_FUNC inline void add_force( size_t i, double x, double y, double z ) const
    {
      ONIKA_CU_ATOMIC_ADD( f[3*i] , x );
      ONIKA_CU_ATOMIC_ADD( f[3*i+1] , y );
      ONIKA_CU_ATOMIC_ADD( f[3*i+2] , z );
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      const int n = int( nbh.count[i] );                // 0 for the ghost atoms
      if( n == 0 ) return;
      const MeamAlloyPotential& m = *pot;
      const int ti = type[i];
      const size_t first = nbh.row( i );
      const MeamNeighborRow row{ nbh.j, nbh.d, nbh.slice, first };
      double* __restrict__ S_ = nbh.S;

      // ---- screening and densities ----
      MeamDensity D;
      for(int j=0;j<n;j++)
      {
        double x, y, z;
        row.get( j, x, y, z );
        const double r2 = x*x + y*y + z*z;
        double S = 0.0;
        if( r2 < m.rc2 )
        {
          const int tj = row.type( j );
          S = m.screeningFunction( row, n, j, x, y, z, r2, ti, tj );
          if( S > 0.0 )
          {
            const auto& e = m.p[tj];
            const double r = sqrt( r2 ), inv_r = 1.0 / r;
            const double w = S * meam_cutoff( ( m.rc - r ) * m.inv_rp );
            double rho[4];
            m.rhoi( e, r, rho );
            for(int l=0;l<4;l++) rho[l] *= w;
            D.add( x * inv_r, y * inv_r, z * inv_r, rho );
            if( m.t_average != 2 )
            {
              D.t[0] += rho[0] * e.t1; D.t[1] += rho[0] * e.t2; D.t[2] += rho[0] * e.t3;
              if( m.t_average == 1 ) { D.tt[0] += rho[0] * e.t1 * e.t1; D.tt[1] += rho[0] * e.t2 * e.t2; D.tt[2] += rho[0] * e.t3 * e.t3; }
            }
          }
        }
        S_[ row.at( j ) ] = S;
      }

      // ---- embedding ----
      MeamEmbedding M;
      double Ei = m.rho( m.p[ti], D, M );

      // ---- forces ----
      double fx = 0.0, fy = 0.0, fz = 0.0;
      for(int j=0;j<n;j++)
      {
        const double S = S_[ row.at( j ) ];
        if( S == 0.0 ) continue;
        double x, y, z;
        row.get( j, x, y, z );
        const int tj = row.type( j );
        const double r2 = x*x + y*y + z*z;
        const double r = sqrt( r2 );
        double dphi, gx, gy, gz, dfc;
        const double half_phi = 0.5 * m.phi( ti, tj, r, dphi );
        const double e_w = half_phi + m.derivedRhoS( m.p[tj], M, x, y, z, r, gx, gy, gz );   // dE_i / dw_ij
        const double fc = meam_cutoff( ( m.rc - r ) * m.inv_rp , dfc );
        const double w = S * fc;
        Ei += w * half_phi;

        // at constant S
        const double c = ( 0.5 * w * dphi - S * dfc * m.inv_rp * e_w ) / r;
        double fjx = w * gx + c * x, fjy = w * gy + c * y, fjz = w * gz + c * z;     // minus the force on j
        fx += fjx; fy += fjy; fz += fjz;

        // through S
        if( S < 1.0 )
        {
          const double dE = w * e_w;
          for(int k=0;k<n;k++)
          {
            if( k == j ) continue;
            double xk, yk, zk;
            row.get( k, xk, yk, zk );
            const double xjk = xk - x, yjk = yk - y, zjk = zk - z;
            double Sij, Sik, Sjk;
            const int tk = m.nelements > 1 ? row.type( k ) : 0;
            if( ! m.screeningDerived( r2, xk*xk + yk*yk + zk*zk, xjk*xjk + yjk*yjk + zjk*zjk, ti, tj, tk, Sij, Sik, Sjk ) ) continue;
            Sij *= 2.0 * dE; Sik *= 2.0 * dE; Sjk *= 2.0 * dE;
            fjx += Sij * x - Sjk * xjk; fjy += Sij * y - Sjk * yjk; fjz += Sij * z - Sjk * zjk;
            fx += Sij * x + Sik * xk; fy += Sij * y + Sik * yk; fz += Sij * z + Sik * zk;
            add_force( row.index( k ), - Sik * xk - Sjk * xjk, - Sik * yk - Sjk * yjk, - Sik * zk - Sjk * zjk );
          }
        }
        add_force( row.index( j ), -fjx, -fjy, -fjz );
      }
      add_force( i, fx, fy, fz );
      ep[i] = Ei;
    }
  };
}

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
#include "meam_neighbors.h"

namespace exaStamp
{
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

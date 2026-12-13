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

// Proper orthogonal descriptor potential (POD parameter file + coefficient file of the POD fitting code), staged onika kernels
// on the flat bonds of mlip-utils. Notation (u = r_ij / |r_ij|, e = element of the neighbour):
//   R_m(r)          radial basis: raw Bessel / inverse-power functions with the cutoff (and fade-in), times Phi
//   A_k(u)          angular monomials u^a v^b w^c, all degrees a+b+c <= P3, by degree
//   S[e][k][m]      sum over the neighbours of element e of R_m A_k (m < nrbf3)
//   d2[m][e]        sum over the neighbours of element e of R_m (m < nrbf2)
//   d3, d4          invariant products of S of degree p: sum_k w_k S[e1] S[e2] (3-body), sum of the full contractions of
//                   three symmetric tensors S[e1] S[e2] S[e3] (4-body), symmetrised over the elements e1 <= e2 (<= e3)
//   d33, d34, d44   selected products of two 3- or 4-body descriptors (the five-, six- and seven-body descriptors)
//   E_i             c0[ti] + c[ti] . B (B = all descriptors), or with environment clusters
//                   c0 + sum_k P_k c_k[ti] . B, P_k from the inverse squared distances of the principal components
//                   Proj B to the cluster centroids
// Per chunk of central atoms:
//   basis   : d2 and S, one block per atom: radial functions of a tile of bonds in shared memory (a thread per
//             bond), then a thread per output entry
//   readout : descriptors, energy, dE/dB, then dE/dS (the force coefficients), a thread per atom
//   forces  : dE_i / dr_ij from dE/dd2 and dE/dS, one block per atom, a thread per bond
// The host path runs the same functors one atom per OpenMP thread; the sums keep the same order on host and device.
// As in the reference implementation, the 3-, 4-, 33-, 34- and 44-body descriptors of an atom are zero when it has
// fewer than 2, 3, 4, 5 and 6 neighbours.

#include <exaStamp/mlip_utils/mlip_flat_bonds.h>

#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/parallel_for.h>
#include <onika/parallel/block_parallel_for.h>

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace exaStamp
{
  namespace mlip_pod
  {
    static constexpr int kPodMaxRaw = 64;          // raw radial functions (Bessel and inverse powers)
    static constexpr int kPodMaxRadial = 32;       // radial basis functions after Phi
    static constexpr int kPodMaxClusters = 32;     // environment clusters
    static constexpr int kPodMaxComponents = 32;   // principal components
    static constexpr int kPodNumBessel = 3;        // Bessel scaling parameters
    static constexpr int kPodTile = 64;            // bonds per shared-memory tile of the device basis kernel

    // flat model tables (device addressable)
    struct PodTables
    {
      int ne = 0;                                  // elements
      int nbessel = 0, ninverse = 0, ns = 0;       // raw radial functions: Bessel degree, inverse degree, total
      int nrbfmax = 0, nrbf2 = 0, nrbf3 = 0, nrbf4 = 0;
      int nabf3 = 0, nabf4 = 0, k3 = 0, q4 = 0;    // 3-body degrees, 4-body functions, monomials, 4-body terms
      int nl1 = 0, nl2 = 0, nl3 = 0, nl4 = 0, nl33 = 0, nl34 = 0, nl44 = 0, mdesc = 0;
      int ncl = 1, ncomp = 0, ncpe = 0;            // clusters, principal components, coefficients per element
      double rin = 0.0, rcut = 0.0, scale_lj = 1.0, fade_mu = 0.0, fade_delta = 0.0;
      double alpha[kPodNumBessel] = { 1e-3, 2.0, 4.0 };
      onika::memory::CudaMMVector<double> phi;     // [m*ns + s], m < nrbfmax
      onika::memory::CudaMMVector<int> mono;       // [k3][3] exponents a b c
      onika::memory::CudaMMVector<double> pc3;     // [k3] multinomial weight
      onika::memory::CudaMMVector<int> pn3;        // [nabf3+1] first monomial of each degree
      onika::memory::CudaMMVector<int> pa4;        // [nabf4+1] first term of each 4-body function
      onika::memory::CudaMMVector<int> pb4;        // [q4][3] monomials of the term
      onika::memory::CudaMMVector<double> pc4;     // [q4] weight of the term
      onika::memory::CudaMMVector<int> x33, x34, x44;   // [nl][2] left and right descriptor of each product
      onika::memory::CudaMMVector<double> coeff;   // [ne][ncpe]
      onika::memory::CudaMMVector<double> proj;    // [ne][mdesc][ncomp]
      onika::memory::CudaMMVector<double> cent;    // [ne][ncl][ncomp]

      inline int n_basis() const { return nl2 + ne * k3 * nrbf3; }
      inline int n_s() const { return ne * k3 * nrbf3; }
    };

    struct PodView
    {
      int ne, nbessel, ninverse, ns, nrbfmax, nrbf2, nrbf3, nrbf4, nabf3, nabf4, k3, q4;
      int nl1, nl2, nl3, nl4, nl33, nl34, nl44, mdesc, ncl, ncomp, ncpe;
      double rin, rcut, scale_lj, fade_mu, fade_delta;
      double alpha[kPodNumBessel];
      const double* phi;
      const int* mono;
      const double* pc3;
      const int* pn3;
      const int* pa4;
      const int* pb4;
      const double* pc4;
      const int* x33;
      const int* x34;
      const int* x44;
      const double* coeff;
      const double* proj;
      const double* cent;

      ONIKA_HOST_DEVICE_FUNC inline int n_basis() const { return nl2 + ne * k3 * nrbf3; }
      ONIKA_HOST_DEVICE_FUNC inline int n_s() const { return ne * k3 * nrbf3; }
      // S[e][k][m] / dE/dS layout
      ONIKA_HOST_DEVICE_FUNC inline int s_index( int e, int k, int m ) const { return e + ne * ( k + k3 * m ); }
    };

    inline PodView make_view( const PodTables& T )
    {
      PodView v{ T.ne, T.nbessel, T.ninverse, T.ns, T.nrbfmax, T.nrbf2, T.nrbf3, T.nrbf4, T.nabf3, T.nabf4, T.k3, T.q4,
                 T.nl1, T.nl2, T.nl3, T.nl4, T.nl33, T.nl34, T.nl44, T.mdesc, T.ncl, T.ncomp, T.ncpe,
                 T.rin, T.rcut, T.scale_lj, T.fade_mu, T.fade_delta, { 0.0, 0.0, 0.0 },
                 T.phi.data(), T.mono.data(), T.pc3.data(), T.pn3.data(), T.pa4.data(), T.pb4.data(), T.pc4.data(),
                 T.x33.data(), T.x34.data(), T.x44.data(), T.coeff.data(), T.proj.data(), T.cent.data() };
      for(int j=0;j<kPodNumBessel;j++) v.alpha[j] = T.alpha[j];
      return v;
    }

    // per-chunk buffers, kept from step to step
    struct PodBuffers
    {
      onika::memory::CudaMMVector<double> A;    // [chunk][n_basis] d2 then S
      onika::memory::CudaMMVector<double> B;    // [chunk][mdesc] descriptors
      onika::memory::CudaMMVector<double> C;    // [chunk][mdesc] dE / dB
      onika::memory::CudaMMVector<double> F;    // [chunk][n_s] dE / dS
      onika::memory::CudaMMVector<double> W;    // descriptor gradients: [chunk][4*k3 + mdesc] scratch
      onika::memory::CudaMMVector<int> nj;      // [chunk] neighbours within the cutoff
    };

    struct PodChunk
    {
      const int* order = nullptr;   // central atoms (flat indices), ilist
      double* A = nullptr;
      double* B = nullptr;
      double* C = nullptr;
      double* F = nullptr;
      double* W = nullptr;
      int* nj = nullptr;
      int c0 = 0;
    };

    namespace pod_onika
    {
      using mlip_utils::BondsView;
      using mlip_utils::OutputsView;

      // raw radial functions g_s(r) (Bessel functions of the scaled distances, then inverse powers), times the cutoff
      // and fade-in, and their r derivatives (der)
      template<bool der>
      ONIKA_HOST_DEVICE_FUNC inline void raw_radial( const PodView& t, double dist, double* g, double* dg )
      {
        const double rmax = t.rcut - t.rin;
        const double rr = dist - t.rin;
        // cutoff exp(-1 / sqrt((1 - y^3)^2 + eps)) / exp(-1), y = (r - rin) / (rcut - rin)
        const double y = rr / rmax;
        const double omy3 = 1.0 - y * y * y;
        const double q = omy3 * omy3 + 1e-6;
        const double sq = sqrt( q );
        const double fcut = exp( 1.0 - 1.0 / sq );
        const double dfcut = der ? fcut * ( -3.0 * y * y * omy3 ) / ( rmax * q * sq ) : 0.0;
        double fin = 1.0, dfin = 0.0;
        if( t.fade_mu > 0.0 && t.fade_delta > 0.0 )
        {
          const double k = 2.0 / t.fade_delta;
          const double ex = exp( k * ( t.fade_mu - dist ) );
          fin = 1.0 / ( 1.0 + ex );
          if( der ) dfin = k * ex * fin * fin;
        }
        const double fc = fin * fcut;
        const double dfc = fin * dfcut + dfin * fcut;
        const double norm = sqrt( 2.0 / rmax );
        for(int j=0;j<kPodNumBessel;j++)
        {
          const double al = t.alpha[j];
          const double ea = exp( -al * rr / rmax );
          const double den = 1.0 / ( 1.0 - exp( -al ) );
          const double x = ( 1.0 - ea ) * den;
          const double dx = ( al / rmax ) * ea * den;
          for(int i=0;i<t.nbessel;i++)
          {
            const double a = ( i + 1 ) * M_PI;
            const double b = norm / ( i + 1 );
            const double sn = sin( a * x );
            const int s = i + t.nbessel * j;
            g[s] = b * fc * sn / rr;
            if( der ) dg[s] = b * ( dfc * sn / rr - fc * sn / ( rr * rr ) + fc * a * cos( a * x ) * dx / rr );
          }
        }
        const double xs = dist / t.scale_lj;
        double p = 1.0;
        for(int i=0;i<t.ninverse;i++)
        {
          p *= xs;
          const int s = kPodNumBessel * t.nbessel + i;
          g[s] = fc / p;
          if( der ) dg[s] = ( dfc - ( i + 1.0 ) * fc / dist ) / p;
        }
      }

      // radial basis R_m = sum_s g_s Phi[s][m], m < nrbfmax, and its derivative (der)
      template<bool der>
      ONIKA_HOST_DEVICE_FUNC inline void radial_basis( const PodView& t, double dist, double* R, double* dR )
      {
        double g[kPodMaxRaw], dg[kPodMaxRaw];
        raw_radial<der>( t, dist, g, dg );
        for(int m=0;m<t.nrbfmax;m++)
        {
          const double* ph = t.phi + size_t(m) * t.ns;
          double v = 0.0, d = 0.0;
          for(int s=0;s<t.ns;s++) { v += g[s] * ph[s]; if( der ) d += dg[s] * ph[s]; }
          R[m] = v;
          if( der ) dR[m] = d;
        }
      }

      ONIKA_HOST_DEVICE_FUNC inline double ipow( double x, int n ) { double v = 1.0; for(int k=0;k<n;k++) v *= x; return v; }

      // monomial u^a v^b w^c
      ONIKA_HOST_DEVICE_FUNC inline double monomial( const int* e, const double* u )
      {
        return ipow( u[0], e[0] ) * ipow( u[1], e[1] ) * ipow( u[2], e[2] );
      }

      // monomial and its gradient with respect to r_ij: (g - (g.u) u) / r, g = gradient in u
      ONIKA_HOST_DEVICE_FUNC inline double monomial_grad( const int* e, const double* u, double inv_r, double* grad )
      {
        const double pa = ipow( u[0], e[0] ), pb = ipow( u[1], e[1] ), pc = ipow( u[2], e[2] );
        const double gu[3] = { e[0] > 0 ? e[0] * ipow( u[0], e[0]-1 ) * pb * pc : 0.0,
                               e[1] > 0 ? e[1] * pa * ipow( u[1], e[1]-1 ) * pc : 0.0,
                               e[2] > 0 ? e[2] * pa * pb * ipow( u[2], e[2]-1 ) : 0.0 };
        const double gdu = gu[0] * u[0] + gu[1] * u[1] + gu[2] * u[2];
        for(int c=0;c<3;c++) grad[c] = ( gu[c] - gdu * u[c] ) * inv_r;
        return pa * pb * pc;
      }

      ONIKA_HOST_DEVICE_FUNC inline bool bond_ok( const BondsView& bv, int64_t b, double rc2, double& dist )
      {
        if( bv.type[ bv.j[b] ] < 0 ) return false;
        const double* d = bv.rij + 3 * b;
        const double r2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
        if( r2 >= rc2 || r2 == 0.0 ) return false;
        dist = sqrt( r2 );
        return true;
      }

      // index of the element pair e1 <= e2 and triple e1 <= e2 <= e3 (lexicographic)
      ONIKA_HOST_DEVICE_FUNC inline int pair_index( int ne, int e1, int e2 ) { return e1 * ne - e1 * ( e1 - 1 ) / 2 + ( e2 - e1 ); }

      // all descriptors B of an atom from its basis sums A (d2 then S); nj: neighbours within the cutoff
      ONIKA_HOST_DEVICE_FUNC inline void descriptors( const PodView& t, const double* A, int nj, double* B )
      {
        const int ne = t.ne;
        const double* S = A + t.nl2;
        for(int q=0;q<t.mdesc;q++) B[q] = 0.0;
        if( nj > 0 ) for(int q=0;q<t.nl2;q++) B[q] = A[q];
        double* d3 = B + t.nl2;
        double* d4 = d3 + t.nl3;
        if( t.nl3 > 0 && nj > 1 )
        {
          int pr = 0;
          for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++, pr++)
            for(int m=0;m<t.nrbf3;m++) for(int p=0;p<t.nabf3;p++)
            {
              double v = 0.0;
              for(int k=t.pn3[p];k<t.pn3[p+1];k++) v += t.pc3[k] * S[t.s_index(e1,k,m)] * S[t.s_index(e2,k,m)];
              d3[ p + t.nabf3 * ( m + t.nrbf3 * pr ) ] = v;
            }
        }
        if( t.nl4 > 0 && nj > 2 )
        {
          int tr = 0;
          for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++) for(int e3=e2;e3<ne;e3++, tr++)
            for(int m=0;m<t.nrbf4;m++) for(int p=0;p<t.nabf4;p++)
            {
              double v = 0.0;
              for(int q=t.pa4[p];q<t.pa4[p+1];q++)
              {
                const int* j = t.pb4 + 3*q;
                v += t.pc4[q] * S[t.s_index(e1,j[0],m)] * S[t.s_index(e2,j[1],m)] * S[t.s_index(e3,j[2],m)];
              }
              d4[ p + t.nabf4 * ( m + t.nrbf4 * tr ) ] = v;
            }
        }
        double* d33 = d4 + t.nl4;
        double* d34 = d33 + t.nl33;
        double* d44 = d34 + t.nl34;
        if( nj > 3 ) for(int n=0;n<t.nl33;n++) d33[n] = d3[ t.x33[2*n] ] * d3[ t.x33[2*n+1] ];
        if( nj > 4 ) for(int n=0;n<t.nl34;n++) d34[n] = d3[ t.x34[2*n] ] * d4[ t.x34[2*n+1] ];
        if( nj > 5 ) for(int n=0;n<t.nl44;n++) d44[n] = d4[ t.x44[2*n] ] * d4[ t.x44[2*n+1] ];
      }

      // environment clusters: principal components, inverse squared distances D_k to the centroids, weights P_k.
      // Returns sum_k D_k.
      ONIKA_HOST_DEVICE_FUNC inline double cluster_weights( const PodView& t, int ti, const double* B, double* pca, double* D, double* P )
      {
        const double* proj = t.proj + size_t(ti) * t.mdesc * t.ncomp;
        const double* cent = t.cent + size_t(ti) * t.ncl * t.ncomp;
        for(int n=0;n<t.ncomp;n++)
        {
          double v = 0.0;
          for(int m=0;m<t.mdesc;m++) v += proj[ n + t.ncomp * m ] * B[m];
          pca[n] = v;
        }
        double sum = 0.0;
        for(int k=0;k<t.ncl;k++)
        {
          double d2 = 1e-20;
          for(int n=0;n<t.ncomp;n++) { const double x = pca[n] - cent[ n + t.ncomp * k ]; d2 += x * x; }
          D[k] = 1.0 / d2;
          sum += D[k];
        }
        for(int k=0;k<t.ncl;k++) P[k] = D[k] / sum;
        return sum;
      }

      // dP_k from the derivative dB of the descriptors (cluster_weights' pca, D, sum)
      ONIKA_HOST_DEVICE_FUNC inline void cluster_weights_derivative( const PodView& t, int ti, const double* dB, const double* pca,
                                                                     const double* D, double sum, double* dP )
      {
        const double* proj = t.proj + size_t(ti) * t.mdesc * t.ncomp;
        const double* cent = t.cent + size_t(ti) * t.ncl * t.ncomp;
        double dpca[kPodMaxComponents];
        for(int n=0;n<t.ncomp;n++)
        {
          double v = 0.0;
          for(int m=0;m<t.mdesc;m++) v += proj[ n + t.ncomp * m ] * dB[m];
          dpca[n] = v;
        }
        double dD[kPodMaxClusters], dsum = 0.0;
        for(int k=0;k<t.ncl;k++)
        {
          double v = 0.0;
          for(int n=0;n<t.ncomp;n++) v += ( cent[ n + t.ncomp * k ] - pca[n] ) * dpca[n];
          dD[k] = 2.0 * D[k] * D[k] * v;
          dsum += dD[k];
        }
        for(int k=0;k<t.ncl;k++) dP[k] = dD[k] / sum - D[k] * dsum / ( sum * sum );
      }

      // basis sums of central atom a of the chunk. host: one thread loops over the bonds and accumulates every entry;
      // device: a thread per entry adds the bonds of a shared-memory tile, in order
      template<bool host>
      struct BasisFunctor
      {
        PodView t;
        BondsView bv;
        PodChunk ch;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int i = ch.order[ch.c0+a];
          const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
          const double rc2 = t.rcut * t.rcut;
          const int na = t.n_basis();
          double* A = ch.A + a * size_t(na);
          double R[kPodMaxRadial];
          if constexpr ( host )
          {
            for(int q=0;q<na;q++) A[q] = 0.0;
            int nj = 0;
            for(int64_t b=b0;b<b1;b++)
            {
              double dist;
              if( !bond_ok( bv, b, rc2, dist ) ) continue;
              ++nj;
              const int e = bv.type[ bv.j[b] ];
              radial_basis<false>( t, dist, R, nullptr );
              const double* d = bv.rij + 3*b;
              const double u[3] = { d[0] / dist, d[1] / dist, d[2] / dist };
              for(int m=0;m<t.nrbf2;m++) A[ m + t.nrbf2 * e ] += R[m];
              double* S = A + t.nl2;
              for(int k=0;k<t.k3;k++)
              {
                const double ak = monomial( t.mono + 3*k, u );
                for(int m=0;m<t.nrbf3;m++) S[ t.s_index(e,k,m) ] += R[m] * ak;
              }
            }
            ch.nj[a] = nj;
          }
          else
          {
            ONIKA_CU_BLOCK_SHARED double sR[kPodTile*kPodMaxRadial];
            ONIKA_CU_BLOCK_SHARED double sU[kPodTile*3];
            ONIKA_CU_BLOCK_SHARED int sE[kPodTile];
            ONIKA_CU_BLOCK_SHARED int sN;
            const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
            for(int q=tid;q<na;q+=B) A[q] = 0.0;
            if( tid == 0 ) sN = 0;
            for(int64_t t0=b0;t0<b1;t0+=kPodTile)
            {
              const int nt = int( ( b1 - t0 < kPodTile ) ? b1 - t0 : kPodTile );
              ONIKA_CU_BLOCK_SYNC();
              for(int u=tid;u<nt;u+=B)
              {
                const int64_t b = t0 + u;
                double dist;
                if( bond_ok( bv, b, rc2, dist ) )
                {
                  radial_basis<false>( t, dist, R, nullptr );
                  for(int m=0;m<t.nrbfmax;m++) sR[u*kPodMaxRadial+m] = R[m];
                  for(int c=0;c<3;c++) sU[3*u+c] = bv.rij[3*b+c] / dist;
                  sE[u] = bv.type[ bv.j[b] ];
                  ONIKA_CU_ATOMIC_ADD( sN , 1 );
                }
                else sE[u] = -1;
              }
              ONIKA_CU_BLOCK_SYNC();
              for(int q=tid;q<na;q+=B)
              {
                double v = A[q];
                if( q < t.nl2 )
                {
                  const int m = q % t.nrbf2, e = q / t.nrbf2;
                  for(int u=0;u<nt;u++) if( sE[u] == e ) v += sR[u*kPodMaxRadial+m];
                }
                else
                {
                  const int s = q - t.nl2;
                  const int e = s % t.ne, k = ( s / t.ne ) % t.k3, m = s / ( t.ne * t.k3 );
                  const int* ex = t.mono + 3*k;
                  for(int u=0;u<nt;u++) if( sE[u] == e ) v += sR[u*kPodMaxRadial+m] * monomial( ex, sU + 3*u );
                }
                A[q] = v;
              }
            }
            ONIKA_CU_BLOCK_SYNC();
            if( tid == 0 ) ch.nj[a] = sN;
          }
        }
      };

      // descriptors, energy, dE/dB, then dE/dS, a thread per central atom
      struct ReadoutFunctor
      {
        PodView t;
        BondsView bv;
        PodChunk ch;
        OutputsView out;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int i = ch.order[ch.c0+a], ti = bv.type[i], nj = ch.nj[a];
          const double* A = ch.A + a * size_t(t.n_basis());
          double* B = ch.B + a * size_t(t.mdesc);
          double* C = ch.C + a * size_t(t.mdesc);
          double* F = ch.F + a * size_t(t.n_s());
          const double* c = t.coeff + size_t(ti) * t.ncpe;
          double e = t.nl1 > 0 ? c[0] : 0.0;
          c += t.nl1;
          for(int q=0;q<t.n_s();q++) F[q] = 0.0;
          if( nj == 0 ) { out.eatom[i] += e; return; }
          descriptors( t, A, nj, B );
          if( t.ncl > 1 )
          {
            double pca[kPodMaxComponents], D[kPodMaxClusters], P[kPodMaxClusters], cp[kPodMaxClusters];
            const double sum = cluster_weights( t, ti, B, pca, D, P );
            for(int k=0;k<t.ncl;k++)
            {
              double v = 0.0;
              for(int m=0;m<t.mdesc;m++) v += c[ m + t.mdesc * k ] * B[m];
              cp[k] = v;
              e += P[k] * v;
            }
            // dE/dB = sum_k P_k c_k + sum_k cp_k dP_k/dB; dE/dD_k = cp_k / sum - (cp . D) / sum^2, then through the
            // squared distances (dD_k / dpca_n = 2 D_k^2 (cent_kn - pca_n)) and the projection
            double cpd = 0.0;
            for(int k=0;k<t.ncl;k++) cpd += cp[k] * D[k];
            double h[kPodMaxComponents];
            for(int n=0;n<t.ncomp;n++) h[n] = 0.0;
            const double* cent = t.cent + size_t(ti) * t.ncl * t.ncomp;
            for(int k=0;k<t.ncl;k++)
            {
              const double gk = ( cp[k] / sum - cpd / ( sum * sum ) ) * 2.0 * D[k] * D[k];
              for(int n=0;n<t.ncomp;n++) h[n] += gk * ( cent[ n + t.ncomp * k ] - pca[n] );
            }
            const double* proj = t.proj + size_t(ti) * t.mdesc * t.ncomp;
            for(int m=0;m<t.mdesc;m++)
            {
              double v = 0.0;
              for(int k=0;k<t.ncl;k++) v += c[ m + t.mdesc * k ] * P[k];
              for(int n=0;n<t.ncomp;n++) v += h[n] * proj[ n + t.ncomp * m ];
              C[m] = v;
            }
          }
          else
          {
            for(int m=0;m<t.mdesc;m++) { e += c[m] * B[m]; C[m] = c[m]; }
          }
          out.eatom[i] += e;

          // products: dE/d(left) += c * right, dE/d(right) += c * left
          const double* d3 = B + t.nl2;
          const double* d4 = d3 + t.nl3;
          double* C3 = C + t.nl2;
          double* C4 = C3 + t.nl3;
          const double* C33 = C4 + t.nl4;
          const double* C34 = C33 + t.nl33;
          const double* C44 = C34 + t.nl34;
          if( nj > 3 ) for(int n=0;n<t.nl33;n++) { const int l = t.x33[2*n], r = t.x33[2*n+1]; C3[l] += C33[n] * d3[r]; C3[r] += C33[n] * d3[l]; }
          if( nj > 4 ) for(int n=0;n<t.nl34;n++) { const int l = t.x34[2*n], r = t.x34[2*n+1]; C3[l] += C34[n] * d4[r]; C4[r] += C34[n] * d3[l]; }
          if( nj > 5 ) for(int n=0;n<t.nl44;n++) { const int l = t.x44[2*n], r = t.x44[2*n+1]; C4[l] += C44[n] * d4[r]; C4[r] += C44[n] * d4[l]; }

          // dE/dS
          const double* S = A + t.nl2;
          const int ne = t.ne;
          if( t.nl3 > 0 && nj > 1 )
          {
            int pr = 0;
            for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++, pr++)
              for(int m=0;m<t.nrbf3;m++) for(int p=0;p<t.nabf3;p++)
              {
                const double cb = C3[ p + t.nabf3 * ( m + t.nrbf3 * pr ) ];
                for(int k=t.pn3[p];k<t.pn3[p+1];k++)
                {
                  const double w = t.pc3[k] * cb;
                  const int s1 = t.s_index(e1,k,m), s2 = t.s_index(e2,k,m);
                  F[s1] += w * S[s2];
                  F[s2] += w * S[s1];
                }
              }
          }
          if( t.nl4 > 0 && nj > 2 )
          {
            int tr = 0;
            for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++) for(int e3=e2;e3<ne;e3++, tr++)
              for(int m=0;m<t.nrbf4;m++) for(int p=0;p<t.nabf4;p++)
              {
                const double cb = C4[ p + t.nabf4 * ( m + t.nrbf4 * tr ) ];
                for(int q=t.pa4[p];q<t.pa4[p+1];q++)
                {
                  const int* j = t.pb4 + 3*q;
                  const double w = t.pc4[q] * cb;
                  const int s1 = t.s_index(e1,j[0],m), s2 = t.s_index(e2,j[1],m), s3 = t.s_index(e3,j[2],m);
                  const double v1 = S[s1], v2 = S[s2], v3 = S[s3];
                  F[s1] += w * v2 * v3;
                  F[s2] += w * v1 * v3;
                  F[s3] += w * v1 * v2;
                }
              }
          }
        }
      };

      // dE_i / dr_ij of one bond: 2-body part from dE/dd2, the rest from dE/dS
      ONIKA_HOST_DEVICE_FUNC inline void bond_gradient( const PodView& t, const double* C, const double* F, int e, const double* d, double dist,
                                                        bool many, double* fv )
      {
        double R[kPodMaxRadial], dR[kPodMaxRadial];
        radial_basis<true>( t, dist, R, dR );
        const double inv_r = 1.0 / dist;
        const double u[3] = { d[0] * inv_r, d[1] * inv_r, d[2] * inv_r };
        double ru = 0.0;   // coefficient of u
        for(int m=0;m<t.nrbf2;m++) ru += C[ m + t.nrbf2 * e ] * dR[m];
        double g[3] = { 0.0, 0.0, 0.0 };
        if( many )
        {
          for(int k=0;k<t.k3;k++)
          {
            double ga[3];
            const double ak = monomial_grad( t.mono + 3*k, u, inv_r, ga );
            double al = 0.0, be = 0.0;
            for(int m=0;m<t.nrbf3;m++) { const double f = F[ t.s_index(e,k,m) ]; al += f * dR[m]; be += f * R[m]; }
            ru += al * ak;
            for(int c=0;c<3;c++) g[c] += be * ga[c];
          }
        }
        for(int c=0;c<3;c++) fv[c] = ru * u[c] + g[c];
      }

      // forces: dE_i / dr_ij added to j (-) and i (+), per-atom virial on i. host: one thread loops over the bonds;
      // device: a thread per bond
      template<bool host>
      struct ForcesFunctor
      {
        PodView t;
        BondsView bv;
        PodChunk ch;
        OutputsView out;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int Bs = host ? 1 : ONIKA_CU_BLOCK_SIZE, tid = host ? 0 : ONIKA_CU_THREAD_IDX;
          const int i = ch.order[ch.c0+a], nj = ch.nj[a];
          if( nj == 0 ) return;
          const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
          const double rc2 = t.rcut * t.rcut;
          const double* C = ch.C + a * size_t(t.mdesc);
          const double* F = ch.F + a * size_t(t.n_s());
          const bool many = t.nl3 > 0 && nj > 1;
          double fi[3] = { 0.0, 0.0, 0.0 }, vi[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
          for(int64_t b=b0+tid;b<b1;b+=Bs)
          {
            double dist;
            if( !bond_ok( bv, b, rc2, dist ) ) continue;
            const int j = bv.j[b];
            const double* d = bv.rij + 3*b;
            double fv[3];
            bond_gradient( t, C, F, bv.type[j], d, dist, many, fv );
            for(int c=0;c<3;c++) ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + c ] , -fv[c] );
            for(int c=0;c<3;c++) fi[c] += fv[c];
            vi[0] -= d[0] * fv[0]; vi[1] -= d[1] * fv[1]; vi[2] -= d[2] * fv[2];
            vi[3] -= d[0] * fv[1]; vi[4] -= d[0] * fv[2]; vi[5] -= d[1] * fv[2];
          }
          for(int c=0;c<3;c++) ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(i) + c ] , fi[c] );
          if( out.vatom != nullptr ) for(int c=0;c<6;c++) ONIKA_CU_ATOMIC_ADD( out.vatom[ 6 * size_t(i) + c ] , vi[c] );
        }
      };

      // derivative dB of all descriptors along one component of the vector r_ij of one bond (neighbour element e):
      // dS[e][k][m] = dR_m u_c A_k + R_m dA_k/dr_c, nonzero for element e only; Ak / gA: monomials and their gradients
      ONIKA_HOST_DEVICE_FUNC inline void descriptors_derivative( const PodView& t, const double* A, int nj, const double* B, int e, int c,
                                                                 const double* R, const double* dR, const double* u,
                                                                 const double* Ak, const double* gA, double* dB )
      {
        const int ne = t.ne;
        const double* S = A + t.nl2;
        for(int q=0;q<t.mdesc;q++) dB[q] = 0.0;
        if( nj > 0 ) for(int m=0;m<t.nrbf2;m++) dB[ m + t.nrbf2 * e ] = dR[m] * u[c];
        auto dS = [&]( int k, int m ) { return dR[m] * u[c] * Ak[k] + R[m] * gA[3*k+c]; };
        const double* d3 = B + t.nl2;
        const double* d4 = d3 + t.nl3;
        double* dd3 = dB + t.nl2;
        double* dd4 = dd3 + t.nl3;
        if( t.nl3 > 0 && nj > 1 )
        {
          int pr = 0;
          for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++, pr++)
          {
            if( e1 != e && e2 != e ) continue;
            for(int m=0;m<t.nrbf3;m++) for(int p=0;p<t.nabf3;p++)
            {
              double v = 0.0;
              for(int k=t.pn3[p];k<t.pn3[p+1];k++)
              {
                const double ds = dS(k,m);
                if( e1 == e ) v += t.pc3[k] * ds * S[t.s_index(e2,k,m)];
                if( e2 == e ) v += t.pc3[k] * S[t.s_index(e1,k,m)] * ds;
              }
              dd3[ p + t.nabf3 * ( m + t.nrbf3 * pr ) ] = v;
            }
          }
        }
        if( t.nl4 > 0 && nj > 2 )
        {
          int tr = 0;
          for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++) for(int e3=e2;e3<ne;e3++, tr++)
          {
            if( e1 != e && e2 != e && e3 != e ) continue;
            for(int m=0;m<t.nrbf4;m++) for(int p=0;p<t.nabf4;p++)
            {
              double v = 0.0;
              for(int q=t.pa4[p];q<t.pa4[p+1];q++)
              {
                const int* j = t.pb4 + 3*q;
                const double v1 = S[t.s_index(e1,j[0],m)], v2 = S[t.s_index(e2,j[1],m)], v3 = S[t.s_index(e3,j[2],m)];
                double w = 0.0;
                if( e1 == e ) w += dS(j[0],m) * v2 * v3;
                if( e2 == e ) w += v1 * dS(j[1],m) * v3;
                if( e3 == e ) w += v1 * v2 * dS(j[2],m);
                v += t.pc4[q] * w;
              }
              dd4[ p + t.nabf4 * ( m + t.nrbf4 * tr ) ] = v;
            }
          }
        }
        double* dd33 = dd4 + t.nl4;
        double* dd34 = dd33 + t.nl33;
        double* dd44 = dd34 + t.nl34;
        if( nj > 3 ) for(int n=0;n<t.nl33;n++) { const int l = t.x33[2*n], r = t.x33[2*n+1]; dd33[n] = dd3[l] * d3[r] + d3[l] * dd3[r]; }
        if( nj > 4 ) for(int n=0;n<t.nl34;n++) { const int l = t.x34[2*n], r = t.x34[2*n+1]; dd34[n] = dd3[l] * d4[r] + d3[l] * dd4[r]; }
        if( nj > 5 ) for(int n=0;n<t.nl44;n++) { const int l = t.x44[2*n], r = t.x44[2*n+1]; dd44[n] = dd4[l] * d4[r] + d4[l] * dd4[r]; }
      }

      // per-atom descriptors (P_k B_m with clusters, at m + mdesc k) and, if agg != nullptr, the force-signed aggregate
      // of their gradients: for every bond, v = d desc / dr_ij is added to agg[3q+c][i] and subtracted from agg[3q+c][j],
      // q = m + mdesc (k + ncl ti) (one set of fields per central element). A thread per central atom.
      struct DescriptorFunctor
      {
        PodView t;
        BondsView bv;
        PodChunk ch;
        double* desc = nullptr;            // [n_nodes][mdesc*ncl]
        double* const* agg = nullptr;      // [3*mdesc*ncl*ne][n_nodes], or nullptr

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int i = ch.order[ch.c0+a], ti = bv.type[i], nj = ch.nj[a];
          const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
          const double rc2 = t.rcut * t.rcut;
          const double* A = ch.A + a * size_t(t.n_basis());
          double* B = ch.B + a * size_t(t.mdesc);
          double* dB = ch.C + a * size_t(t.mdesc);
          double* W = ch.W + a * size_t( 4 * t.k3 );
          const int nd = t.mdesc * t.ncl;
          descriptors( t, A, nj, B );
          double pca[kPodMaxComponents], D[kPodMaxClusters], P[kPodMaxClusters], dP[kPodMaxClusters];
          double sum = 1.0;
          if( t.ncl > 1 ) sum = cluster_weights( t, ti, B, pca, D, P );
          else P[0] = 1.0;
          for(int k=0;k<t.ncl;k++) for(int m=0;m<t.mdesc;m++) desc[ size_t(i) * nd + m + t.mdesc * k ] = P[k] * B[m];
          if( agg == nullptr || nj == 0 ) return;
          double R[kPodMaxRadial], dR[kPodMaxRadial];
          for(int64_t b=b0;b<b1;b++)
          {
            double dist;
            if( !bond_ok( bv, b, rc2, dist ) ) continue;
            const int j = bv.j[b], e = bv.type[j];
            const double* d = bv.rij + 3*b;
            const double inv_r = 1.0 / dist;
            const double u[3] = { d[0] * inv_r, d[1] * inv_r, d[2] * inv_r };
            radial_basis<true>( t, dist, R, dR );
            double* Ak = W;
            double* gA = W + t.k3;
            for(int k=0;k<t.k3;k++) Ak[k] = monomial_grad( t.mono + 3*k, u, inv_r, gA + 3*k );
            for(int c=0;c<3;c++)
            {
              descriptors_derivative( t, A, nj, B, e, c, R, dR, u, Ak, gA, dB );
              if( t.ncl > 1 ) cluster_weights_derivative( t, ti, dB, pca, D, sum, dP );
              else dP[0] = 0.0;
              for(int k=0;k<t.ncl;k++) for(int m=0;m<t.mdesc;m++)
              {
                const double v = P[k] * dB[m] + B[m] * dP[k];
                double* const* g = agg + 3 * ( m + t.mdesc * ( k + t.ncl * ti ) );
                ONIKA_CU_ATOMIC_ADD( g[c][i] , v );
                ONIKA_CU_ATOMIC_ADD( g[c][j] , -v );
              }
            }
          }
        }
      };
    }
  }
}

namespace onika
{
  namespace parallel
  {
    template<> struct BlockParallelForFunctorTraits< exaStamp::mlip_pod::pod_onika::BasisFunctor<false> > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::mlip_pod::pod_onika::ForcesFunctor<false> > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::mlip_pod::pod_onika::ReadoutFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::mlip_pod::pod_onika::DescriptorFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

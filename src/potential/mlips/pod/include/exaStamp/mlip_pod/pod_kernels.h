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
//   A_k(u)          angular monomials u^a v^b w^c, all degrees a+b+c <= degree_3b, by degree
//   S[e][k][m]      sum over the neighbours of element e of R_m A_k (m < n_radial_3b)
//   d2[m][e]        sum over the neighbours of element e of R_m (m < n_radial_2b)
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
      int n_bessel = 0, n_inverse = 0, n_raw = 0;       // raw radial functions: Bessel degree, inverse degree, total
      int n_radial_max = 0, n_radial_2b = 0, n_radial_3b = 0, n_radial_4b = 0;
      int n_degree_3b = 0, n_angular_4b = 0, n_mono = 0, n_term4 = 0;    // 3-body degrees, 4-body functions, monomials, 4-body terms
      int n_desc_1b = 0, n_desc_2b = 0, n_desc_3b = 0, n_desc_4b = 0, n_desc_33 = 0, n_desc_34 = 0, n_desc_44 = 0, n_desc = 0;
      int n_clusters = 1, n_components = 0, n_coeff_elem = 0;            // clusters, principal components, coefficients per element
      double rin = 0.0, rcut = 0.0, scale_lj = 1.0, fade_mu = 0.0, fade_delta = 0.0;
      double alpha[kPodNumBessel] = { 1e-3, 2.0, 4.0 };
      onika::memory::CudaMMVector<double> radial_eigvec;     // [m*n_raw + s], m < n_radial_max
      onika::memory::CudaMMVector<int> mono;       // [n_mono][3] exponents a b c
      onika::memory::CudaMMVector<double> mono_weight;     // [n_mono] multinomial weight
      onika::memory::CudaMMVector<int> degree_mono_first;        // [n_degree_3b+1] first monomial of each degree
      onika::memory::CudaMMVector<int> func4_term_first;        // [n_angular_4b+1] first term of each 4-body function
      onika::memory::CudaMMVector<int> term4_monos;        // [n_term4][3] monomials of the term
      onika::memory::CudaMMVector<double> term4_weight;     // [n_term4] weight of the term
      onika::memory::CudaMMVector<int> prod_33, prod_34, prod_44;   // [nl][2] left and right descriptor of each product
      onika::memory::CudaMMVector<double> coeff;   // [ne][n_coeff_elem]
      onika::memory::CudaMMVector<double> pca_proj;    // [ne][n_desc][n_components]
      onika::memory::CudaMMVector<double> cluster_centroids;    // [ne][n_clusters][n_components]

      inline int n_basis() const { return n_desc_2b + ne * n_mono * n_radial_3b; }
      inline int n_s() const { return ne * n_mono * n_radial_3b; }
    };

    struct PodView
    {
      int ne, n_bessel, n_inverse, n_raw, n_radial_max, n_radial_2b, n_radial_3b, n_radial_4b, n_degree_3b, n_angular_4b, n_mono, n_term4;
      int n_desc_1b, n_desc_2b, n_desc_3b, n_desc_4b, n_desc_33, n_desc_34, n_desc_44, n_desc, n_clusters, n_components, n_coeff_elem;
      double rin, rcut, scale_lj, fade_mu, fade_delta;
      double alpha[kPodNumBessel];
      const double* radial_eigvec;
      const int* mono;
      const double* mono_weight;
      const int* degree_mono_first;
      const int* func4_term_first;
      const int* term4_monos;
      const double* term4_weight;
      const int* prod_33;
      const int* prod_34;
      const int* prod_44;
      const double* coeff;
      const double* pca_proj;
      const double* cluster_centroids;

      ONIKA_HOST_DEVICE_FUNC inline int n_basis() const { return n_desc_2b + ne * n_mono * n_radial_3b; }
      ONIKA_HOST_DEVICE_FUNC inline int n_s() const { return ne * n_mono * n_radial_3b; }
      // S[e][k][m] / dE/dS layout
      ONIKA_HOST_DEVICE_FUNC inline int s_index( int e, int k, int m ) const { return e + ne * ( k + n_mono * m ); }
    };

    inline PodView make_view( const PodTables& T )
    {
      PodView v{ T.ne, T.n_bessel, T.n_inverse, T.n_raw, T.n_radial_max, T.n_radial_2b, T.n_radial_3b, T.n_radial_4b, T.n_degree_3b, T.n_angular_4b, T.n_mono, T.n_term4,
                 T.n_desc_1b, T.n_desc_2b, T.n_desc_3b, T.n_desc_4b, T.n_desc_33, T.n_desc_34, T.n_desc_44, T.n_desc, T.n_clusters, T.n_components, T.n_coeff_elem,
                 T.rin, T.rcut, T.scale_lj, T.fade_mu, T.fade_delta, { 0.0, 0.0, 0.0 },
                 T.radial_eigvec.data(), T.mono.data(), T.mono_weight.data(), T.degree_mono_first.data(), T.func4_term_first.data(), T.term4_monos.data(), T.term4_weight.data(),
                 T.prod_33.data(), T.prod_34.data(), T.prod_44.data(), T.coeff.data(), T.pca_proj.data(), T.cluster_centroids.data() };
      for(int j=0;j<kPodNumBessel;j++) v.alpha[j] = T.alpha[j];
      return v;
    }

    // per-chunk buffers, kept from step to step
    struct PodBuffers
    {
      onika::memory::CudaMMVector<double> A;    // [chunk][n_basis] d2 then S
      onika::memory::CudaMMVector<double> B;    // [chunk][n_desc] descriptors
      onika::memory::CudaMMVector<double> C;    // [chunk][n_desc] dE / dB
      onika::memory::CudaMMVector<double> F;    // [chunk][n_s] dE / dS
      onika::memory::CudaMMVector<double> W;    // descriptor gradients: [chunk][4*n_mono + n_desc] scratch
      onika::memory::CudaMMVector<int> nj;      // [chunk] neighbours within the cutoff
    };

    struct PodChunk
    {
      const int* order = nullptr;   // central atoms (flat indices), central_atoms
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
          for(int i=0;i<t.n_bessel;i++)
          {
            const double a = ( i + 1 ) * M_PI;
            const double b = norm / ( i + 1 );
            const double sn = sin( a * x );
            const int s = i + t.n_bessel * j;
            g[s] = b * fc * sn / rr;
            if( der ) dg[s] = b * ( dfc * sn / rr - fc * sn / ( rr * rr ) + fc * a * cos( a * x ) * dx / rr );
          }
        }
        const double xs = dist / t.scale_lj;
        double p = 1.0;
        for(int i=0;i<t.n_inverse;i++)
        {
          p *= xs;
          const int s = kPodNumBessel * t.n_bessel + i;
          g[s] = fc / p;
          if( der ) dg[s] = ( dfc - ( i + 1.0 ) * fc / dist ) / p;
        }
      }

      // radial basis R_m = sum_s g_s Phi[s][m], m < n_radial_max, and its derivative (der)
      template<bool der>
      ONIKA_HOST_DEVICE_FUNC inline void radial_basis( const PodView& t, double dist, double* R, double* dR )
      {
        double g[kPodMaxRaw], dg[kPodMaxRaw];
        raw_radial<der>( t, dist, g, dg );
        for(int m=0;m<t.n_radial_max;m++)
        {
          const double* ph = t.radial_eigvec + size_t(m) * t.n_raw;
          double v = 0.0, d = 0.0;
          for(int s=0;s<t.n_raw;s++) { v += g[s] * ph[s]; if( der ) d += dg[s] * ph[s]; }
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
        const double* S = A + t.n_desc_2b;
        for(int q=0;q<t.n_desc;q++) B[q] = 0.0;
        if( nj > 0 ) for(int q=0;q<t.n_desc_2b;q++) B[q] = A[q];
        double* d3 = B + t.n_desc_2b;
        double* d4 = d3 + t.n_desc_3b;
        if( t.n_desc_3b > 0 && nj > 1 )
        {
          int pr = 0;
          for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++, pr++)
            for(int m=0;m<t.n_radial_3b;m++) for(int p=0;p<t.n_degree_3b;p++)
            {
              double v = 0.0;
              for(int k=t.degree_mono_first[p];k<t.degree_mono_first[p+1];k++) v += t.mono_weight[k] * S[t.s_index(e1,k,m)] * S[t.s_index(e2,k,m)];
              d3[ p + t.n_degree_3b * ( m + t.n_radial_3b * pr ) ] = v;
            }
        }
        if( t.n_desc_4b > 0 && nj > 2 )
        {
          int tr = 0;
          for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++) for(int e3=e2;e3<ne;e3++, tr++)
            for(int m=0;m<t.n_radial_4b;m++) for(int p=0;p<t.n_angular_4b;p++)
            {
              double v = 0.0;
              for(int q=t.func4_term_first[p];q<t.func4_term_first[p+1];q++)
              {
                const int* j = t.term4_monos + 3*q;
                v += t.term4_weight[q] * S[t.s_index(e1,j[0],m)] * S[t.s_index(e2,j[1],m)] * S[t.s_index(e3,j[2],m)];
              }
              d4[ p + t.n_angular_4b * ( m + t.n_radial_4b * tr ) ] = v;
            }
        }
        double* d33 = d4 + t.n_desc_4b;
        double* d34 = d33 + t.n_desc_33;
        double* d44 = d34 + t.n_desc_34;
        if( nj > 3 ) for(int n=0;n<t.n_desc_33;n++) d33[n] = d3[ t.prod_33[2*n] ] * d3[ t.prod_33[2*n+1] ];
        if( nj > 4 ) for(int n=0;n<t.n_desc_34;n++) d34[n] = d3[ t.prod_34[2*n] ] * d4[ t.prod_34[2*n+1] ];
        if( nj > 5 ) for(int n=0;n<t.n_desc_44;n++) d44[n] = d4[ t.prod_44[2*n] ] * d4[ t.prod_44[2*n+1] ];
      }

      // environment clusters: principal components, inverse squared distances D_k to the centroids, weights P_k.
      // Returns sum_k D_k.
      ONIKA_HOST_DEVICE_FUNC inline double cluster_weights( const PodView& t, int ti, const double* B, double* pca, double* D, double* P )
      {
        const double* pca_proj = t.pca_proj + size_t(ti) * t.n_desc * t.n_components;
        const double* cluster_centroids = t.cluster_centroids + size_t(ti) * t.n_clusters * t.n_components;
        for(int n=0;n<t.n_components;n++)
        {
          double v = 0.0;
          for(int m=0;m<t.n_desc;m++) v += pca_proj[ n + t.n_components * m ] * B[m];
          pca[n] = v;
        }
        double sum = 0.0;
        for(int k=0;k<t.n_clusters;k++)
        {
          double d2 = 1e-20;
          for(int n=0;n<t.n_components;n++) { const double x = pca[n] - cluster_centroids[ n + t.n_components * k ]; d2 += x * x; }
          D[k] = 1.0 / d2;
          sum += D[k];
        }
        for(int k=0;k<t.n_clusters;k++) P[k] = D[k] / sum;
        return sum;
      }

      // dP_k from the derivative dB of the descriptors (cluster_weights' pca, D, sum)
      ONIKA_HOST_DEVICE_FUNC inline void cluster_weights_derivative( const PodView& t, int ti, const double* dB, const double* pca,
                                                                     const double* D, double sum, double* dP )
      {
        const double* pca_proj = t.pca_proj + size_t(ti) * t.n_desc * t.n_components;
        const double* cluster_centroids = t.cluster_centroids + size_t(ti) * t.n_clusters * t.n_components;
        double dpca[kPodMaxComponents];
        for(int n=0;n<t.n_components;n++)
        {
          double v = 0.0;
          for(int m=0;m<t.n_desc;m++) v += pca_proj[ n + t.n_components * m ] * dB[m];
          dpca[n] = v;
        }
        double dD[kPodMaxClusters], dsum = 0.0;
        for(int k=0;k<t.n_clusters;k++)
        {
          double v = 0.0;
          for(int n=0;n<t.n_components;n++) v += ( cluster_centroids[ n + t.n_components * k ] - pca[n] ) * dpca[n];
          dD[k] = 2.0 * D[k] * D[k] * v;
          dsum += dD[k];
        }
        for(int k=0;k<t.n_clusters;k++) dP[k] = dD[k] / sum - D[k] * dsum / ( sum * sum );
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
              for(int m=0;m<t.n_radial_2b;m++) A[ m + t.n_radial_2b * e ] += R[m];
              double* S = A + t.n_desc_2b;
              for(int k=0;k<t.n_mono;k++)
              {
                const double ak = monomial( t.mono + 3*k, u );
                for(int m=0;m<t.n_radial_3b;m++) S[ t.s_index(e,k,m) ] += R[m] * ak;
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
                  for(int m=0;m<t.n_radial_max;m++) sR[u*kPodMaxRadial+m] = R[m];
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
                if( q < t.n_desc_2b )
                {
                  const int m = q % t.n_radial_2b, e = q / t.n_radial_2b;
                  for(int u=0;u<nt;u++) if( sE[u] == e ) v += sR[u*kPodMaxRadial+m];
                }
                else
                {
                  const int s = q - t.n_desc_2b;
                  const int e = s % t.ne, k = ( s / t.ne ) % t.n_mono, m = s / ( t.ne * t.n_mono );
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
          double* B = ch.B + a * size_t(t.n_desc);
          double* C = ch.C + a * size_t(t.n_desc);
          double* F = ch.F + a * size_t(t.n_s());
          const double* c = t.coeff + size_t(ti) * t.n_coeff_elem;
          double e = t.n_desc_1b > 0 ? c[0] : 0.0;
          c += t.n_desc_1b;
          for(int q=0;q<t.n_s();q++) F[q] = 0.0;
          if( nj == 0 ) { out.energy_atom[i] += e; return; }
          descriptors( t, A, nj, B );
          if( t.n_clusters > 1 )
          {
            double pca[kPodMaxComponents], D[kPodMaxClusters], P[kPodMaxClusters], cp[kPodMaxClusters];
            const double sum = cluster_weights( t, ti, B, pca, D, P );
            for(int k=0;k<t.n_clusters;k++)
            {
              double v = 0.0;
              for(int m=0;m<t.n_desc;m++) v += c[ m + t.n_desc * k ] * B[m];
              cp[k] = v;
              e += P[k] * v;
            }
            // dE/dB = sum_k P_k c_k + sum_k cp_k dP_k/dB; dE/dD_k = cp_k / sum - (cp . D) / sum^2, then through the
            // squared distances (dD_k / dpca_n = 2 D_k^2 (cent_kn - pca_n)) and the projection
            double cpd = 0.0;
            for(int k=0;k<t.n_clusters;k++) cpd += cp[k] * D[k];
            double h[kPodMaxComponents];
            for(int n=0;n<t.n_components;n++) h[n] = 0.0;
            const double* cluster_centroids = t.cluster_centroids + size_t(ti) * t.n_clusters * t.n_components;
            for(int k=0;k<t.n_clusters;k++)
            {
              const double gk = ( cp[k] / sum - cpd / ( sum * sum ) ) * 2.0 * D[k] * D[k];
              for(int n=0;n<t.n_components;n++) h[n] += gk * ( cluster_centroids[ n + t.n_components * k ] - pca[n] );
            }
            const double* pca_proj = t.pca_proj + size_t(ti) * t.n_desc * t.n_components;
            for(int m=0;m<t.n_desc;m++)
            {
              double v = 0.0;
              for(int k=0;k<t.n_clusters;k++) v += c[ m + t.n_desc * k ] * P[k];
              for(int n=0;n<t.n_components;n++) v += h[n] * pca_proj[ n + t.n_components * m ];
              C[m] = v;
            }
          }
          else
          {
            for(int m=0;m<t.n_desc;m++) { e += c[m] * B[m]; C[m] = c[m]; }
          }
          out.energy_atom[i] += e;

          // products: dE/d(left) += c * right, dE/d(right) += c * left
          const double* d3 = B + t.n_desc_2b;
          const double* d4 = d3 + t.n_desc_3b;
          double* C3 = C + t.n_desc_2b;
          double* C4 = C3 + t.n_desc_3b;
          const double* C33 = C4 + t.n_desc_4b;
          const double* C34 = C33 + t.n_desc_33;
          const double* C44 = C34 + t.n_desc_34;
          if( nj > 3 ) for(int n=0;n<t.n_desc_33;n++) { const int l = t.prod_33[2*n], r = t.prod_33[2*n+1]; C3[l] += C33[n] * d3[r]; C3[r] += C33[n] * d3[l]; }
          if( nj > 4 ) for(int n=0;n<t.n_desc_34;n++) { const int l = t.prod_34[2*n], r = t.prod_34[2*n+1]; C3[l] += C34[n] * d4[r]; C4[r] += C34[n] * d3[l]; }
          if( nj > 5 ) for(int n=0;n<t.n_desc_44;n++) { const int l = t.prod_44[2*n], r = t.prod_44[2*n+1]; C4[l] += C44[n] * d4[r]; C4[r] += C44[n] * d4[l]; }

          // dE/dS
          const double* S = A + t.n_desc_2b;
          const int ne = t.ne;
          if( t.n_desc_3b > 0 && nj > 1 )
          {
            int pr = 0;
            for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++, pr++)
              for(int m=0;m<t.n_radial_3b;m++) for(int p=0;p<t.n_degree_3b;p++)
              {
                const double cb = C3[ p + t.n_degree_3b * ( m + t.n_radial_3b * pr ) ];
                for(int k=t.degree_mono_first[p];k<t.degree_mono_first[p+1];k++)
                {
                  const double w = t.mono_weight[k] * cb;
                  const int s1 = t.s_index(e1,k,m), s2 = t.s_index(e2,k,m);
                  F[s1] += w * S[s2];
                  F[s2] += w * S[s1];
                }
              }
          }
          if( t.n_desc_4b > 0 && nj > 2 )
          {
            int tr = 0;
            for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++) for(int e3=e2;e3<ne;e3++, tr++)
              for(int m=0;m<t.n_radial_4b;m++) for(int p=0;p<t.n_angular_4b;p++)
              {
                const double cb = C4[ p + t.n_angular_4b * ( m + t.n_radial_4b * tr ) ];
                for(int q=t.func4_term_first[p];q<t.func4_term_first[p+1];q++)
                {
                  const int* j = t.term4_monos + 3*q;
                  const double w = t.term4_weight[q] * cb;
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
        for(int m=0;m<t.n_radial_2b;m++) ru += C[ m + t.n_radial_2b * e ] * dR[m];
        double g[3] = { 0.0, 0.0, 0.0 };
        if( many )
        {
          for(int k=0;k<t.n_mono;k++)
          {
            double ga[3];
            const double ak = monomial_grad( t.mono + 3*k, u, inv_r, ga );
            double al = 0.0, be = 0.0;
            for(int m=0;m<t.n_radial_3b;m++) { const double f = F[ t.s_index(e,k,m) ]; al += f * dR[m]; be += f * R[m]; }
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
          const double* C = ch.C + a * size_t(t.n_desc);
          const double* F = ch.F + a * size_t(t.n_s());
          const bool many = t.n_desc_3b > 0 && nj > 1;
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
          if( out.virial_atom != nullptr ) for(int c=0;c<6;c++) ONIKA_CU_ATOMIC_ADD( out.virial_atom[ 6 * size_t(i) + c ] , vi[c] );
        }
      };

      // derivative dB of all descriptors along one component of the vector r_ij of one bond (neighbour element e):
      // dS[e][k][m] = dR_m u_c A_k + R_m dA_k/dr_c, nonzero for element e only; Ak / gA: monomials and their gradients
      ONIKA_HOST_DEVICE_FUNC inline void descriptors_derivative( const PodView& t, const double* A, int nj, const double* B, int e, int c,
                                                                 const double* R, const double* dR, const double* u,
                                                                 const double* Ak, const double* gA, double* dB )
      {
        const int ne = t.ne;
        const double* S = A + t.n_desc_2b;
        for(int q=0;q<t.n_desc;q++) dB[q] = 0.0;
        if( nj > 0 ) for(int m=0;m<t.n_radial_2b;m++) dB[ m + t.n_radial_2b * e ] = dR[m] * u[c];
        auto dS = [&]( int k, int m ) { return dR[m] * u[c] * Ak[k] + R[m] * gA[3*k+c]; };
        const double* d3 = B + t.n_desc_2b;
        const double* d4 = d3 + t.n_desc_3b;
        double* dd3 = dB + t.n_desc_2b;
        double* dd4 = dd3 + t.n_desc_3b;
        if( t.n_desc_3b > 0 && nj > 1 )
        {
          int pr = 0;
          for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++, pr++)
          {
            if( e1 != e && e2 != e ) continue;
            for(int m=0;m<t.n_radial_3b;m++) for(int p=0;p<t.n_degree_3b;p++)
            {
              double v = 0.0;
              for(int k=t.degree_mono_first[p];k<t.degree_mono_first[p+1];k++)
              {
                const double ds = dS(k,m);
                if( e1 == e ) v += t.mono_weight[k] * ds * S[t.s_index(e2,k,m)];
                if( e2 == e ) v += t.mono_weight[k] * S[t.s_index(e1,k,m)] * ds;
              }
              dd3[ p + t.n_degree_3b * ( m + t.n_radial_3b * pr ) ] = v;
            }
          }
        }
        if( t.n_desc_4b > 0 && nj > 2 )
        {
          int tr = 0;
          for(int e1=0;e1<ne;e1++) for(int e2=e1;e2<ne;e2++) for(int e3=e2;e3<ne;e3++, tr++)
          {
            if( e1 != e && e2 != e && e3 != e ) continue;
            for(int m=0;m<t.n_radial_4b;m++) for(int p=0;p<t.n_angular_4b;p++)
            {
              double v = 0.0;
              for(int q=t.func4_term_first[p];q<t.func4_term_first[p+1];q++)
              {
                const int* j = t.term4_monos + 3*q;
                const double v1 = S[t.s_index(e1,j[0],m)], v2 = S[t.s_index(e2,j[1],m)], v3 = S[t.s_index(e3,j[2],m)];
                double w = 0.0;
                if( e1 == e ) w += dS(j[0],m) * v2 * v3;
                if( e2 == e ) w += v1 * dS(j[1],m) * v3;
                if( e3 == e ) w += v1 * v2 * dS(j[2],m);
                v += t.term4_weight[q] * w;
              }
              dd4[ p + t.n_angular_4b * ( m + t.n_radial_4b * tr ) ] = v;
            }
          }
        }
        double* dd33 = dd4 + t.n_desc_4b;
        double* dd34 = dd33 + t.n_desc_33;
        double* dd44 = dd34 + t.n_desc_34;
        if( nj > 3 ) for(int n=0;n<t.n_desc_33;n++) { const int l = t.prod_33[2*n], r = t.prod_33[2*n+1]; dd33[n] = dd3[l] * d3[r] + d3[l] * dd3[r]; }
        if( nj > 4 ) for(int n=0;n<t.n_desc_34;n++) { const int l = t.prod_34[2*n], r = t.prod_34[2*n+1]; dd34[n] = dd3[l] * d4[r] + d3[l] * dd4[r]; }
        if( nj > 5 ) for(int n=0;n<t.n_desc_44;n++) { const int l = t.prod_44[2*n], r = t.prod_44[2*n+1]; dd44[n] = dd4[l] * d4[r] + d4[l] * dd4[r]; }
      }

      // per-atom descriptors (P_k B_m with clusters, at m + n_desc k) and, if agg != nullptr, the force-signed aggregate
      // of their gradients: for every bond, v = d desc / dr_ij is added to agg[3q+c][i] and subtracted from agg[3q+c][j],
      // q = m + n_desc (k + n_clusters ti) (one set of fields per central element). A thread per central atom.
      struct DescriptorFunctor
      {
        PodView t;
        BondsView bv;
        PodChunk ch;
        double* desc = nullptr;            // [n_nodes][n_desc*n_clusters]
        double* const* agg = nullptr;      // [3*n_desc*n_clusters*ne][n_nodes], or nullptr

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int i = ch.order[ch.c0+a], ti = bv.type[i], nj = ch.nj[a];
          const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
          const double rc2 = t.rcut * t.rcut;
          const double* A = ch.A + a * size_t(t.n_basis());
          double* B = ch.B + a * size_t(t.n_desc);
          double* dB = ch.C + a * size_t(t.n_desc);
          double* W = ch.W + a * size_t( 4 * t.n_mono );
          const int nd = t.n_desc * t.n_clusters;
          descriptors( t, A, nj, B );
          double pca[kPodMaxComponents], D[kPodMaxClusters], P[kPodMaxClusters], dP[kPodMaxClusters];
          double sum = 1.0;
          if( t.n_clusters > 1 ) sum = cluster_weights( t, ti, B, pca, D, P );
          else P[0] = 1.0;
          for(int k=0;k<t.n_clusters;k++) for(int m=0;m<t.n_desc;m++) desc[ size_t(i) * nd + m + t.n_desc * k ] = P[k] * B[m];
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
            double* gA = W + t.n_mono;
            for(int k=0;k<t.n_mono;k++) Ak[k] = monomial_grad( t.mono + 3*k, u, inv_r, gA + 3*k );
            for(int c=0;c<3;c++)
            {
              descriptors_derivative( t, A, nj, B, e, c, R, dR, u, Ak, gA, dB );
              if( t.n_clusters > 1 ) cluster_weights_derivative( t, ti, dB, pca, D, sum, dP );
              else dP[0] = 0.0;
              for(int k=0;k<t.n_clusters;k++) for(int m=0;m<t.n_desc;m++)
              {
                const double v = P[k] * dB[m] + B[m] * dP[k];
                double* const* g = agg + 3 * ( m + t.n_desc * ( k + t.n_clusters * ti ) );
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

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

// Moment tensor potential (MLIP-3 .mtp / .almtp, Chebyshev radial basis), staged onika kernels on the flat bonds of
// mlip-utils. Per chunk of central atoms:
//   basis   : basic moments M_k = sum_j R_mu(r_ij) x^p y^q z^s / r^(p+q+s), one block per atom: radial functions of
//             a tile of bonds in shared memory (a thread per bond), then a thread per moment
//   readout : contraction tape forward, E_i = c_t + sum lin_k M_map(k), tape backward -> G_k = dE_i / dM_k, a thread
//             per atom
//   forces  : dE_i / dr_ij = sum_k G_k dM_k / dr_ij, one block per atom, a thread per bond
// The host path runs the same functors one atom per OpenMP thread (block size 1); the sums keep the same order on
// host and device.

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
  namespace mlip_mtp
  {
    static constexpr int kMtpMaxRadialBasis = 32;   // radial_basis_size
    static constexpr int kMtpMaxRadialFuncs = 16;   // radial_funcs_count
    static constexpr int kMtpMaxRank = 16;          // p + q + s of the basic moments
    static constexpr int kMtpTile = 128;            // bonds per shared-memory tile of the device basis kernel

    // flat model tables (device addressable)
    struct MtpTables
    {
      int nsp = 0, nrb = 0, nrf = 0;
      double scaling = 1.0, rmin = 0.0, rmax = 0.0;
      int nbasic = 0, ntimes = 0, nmom = 0, nscal = 0, max_rank = 0;
      onika::memory::CudaMMVector<double> rcoef;     // [(ti*nsp+tj)*nrf*nrb + mu*nrb + n]
      onika::memory::CudaMMVector<int> basic;        // [nbasic][4] mu p q s
      onika::memory::CudaMMVector<int> times;        // [ntimes][4] a0 a1 mult a3
      onika::memory::CudaMMVector<int> mapping;      // [nscal]
      onika::memory::CudaMMVector<double> lin;       // [nscal]
      onika::memory::CudaMMVector<double> spc;       // [nsp]
    };

    struct MtpView
    {
      int nsp, nrb, nrf;
      double scaling, rmin, rmax;
      int nbasic, ntimes, nmom, nscal, max_rank;
      const double* rcoef;
      const int* basic;
      const int* times;
      const int* mapping;
      const double* lin;
      const double* spc;
    };

    inline MtpView make_view( const MtpTables& T )
    {
      return MtpView{ T.nsp, T.nrb, T.nrf, T.scaling, T.rmin, T.rmax, T.nbasic, T.ntimes, T.nmom, T.nscal, T.max_rank,
                      T.rcoef.data(), T.basic.data(), T.times.data(), T.mapping.data(), T.lin.data(), T.spc.data() };
    }

    // per-chunk buffers, kept from step to step
    struct MtpBuffers
    {
      onika::memory::CudaMMVector<double> M;   // [chunk][nmom] moments
      onika::memory::CudaMMVector<double> G;   // [chunk][nmom] dE_i / dM
    };

    struct MtpChunk
    {
      const int* order = nullptr;   // central atoms (flat indices), central_atoms
      double* M = nullptr;
      double* G = nullptr;
      int c0 = 0;
    };

    namespace mtp_onika
    {
      using mlip_utils::BondsView;
      using mlip_utils::OutputsView;

      // Chebyshev radial basis Q_n(r), Q'_n(r) and the radial functions R_mu = sum_n c Q_n of the pair (ti, tj).
      // der: also the derivatives.
      template<bool der>
      ONIKA_HOST_DEVICE_FUNC inline void radial_functions( const MtpView& t, int ti, int tj, double dist, double* R, double* dR )
      {
        double Q[kMtpMaxRadialBasis], Qd[kMtpMaxRadialBasis];
        const double inv_span = 2.0 / ( t.rmax - t.rmin );
        const double mid = t.rmin + t.rmax;
        const double ksi = ( 2.0 * dist - mid ) * ( 1.0 / ( t.rmax - t.rmin ) );
        const double dmc = dist - t.rmax;
        Q[0] = t.scaling * dmc * dmc;
        Qd[0] = t.scaling * 2.0 * dmc;
        if( t.nrb > 1 )
        {
          Q[1] = t.scaling * ksi * dmc * dmc;
          Qd[1] = t.scaling * ( inv_span * dmc * dmc + 2.0 * ksi * dmc );
        }
        for(int i=2;i<t.nrb;i++)
        {
          Q[i] = 2.0 * ksi * Q[i-1] - Q[i-2];
          Qd[i] = 2.0 * ( inv_span * Q[i-1] + ksi * Qd[i-1] ) - Qd[i-2];
        }
        const double* c = t.rcoef + size_t( ti * t.nsp + tj ) * t.nrf * t.nrb;
        for(int mu=0;mu<t.nrf;mu++)
        {
          double v = 0.0, d = 0.0;
          for(int n=0;n<t.nrb;n++) { v += c[mu*t.nrb+n] * Q[n]; if( der ) d += c[mu*t.nrb+n] * Qd[n]; }
          R[mu] = v;
          if( der ) dR[mu] = d;
        }
      }

      // x^n as the product of n factors (same rounding as a running power table)
      ONIKA_HOST_DEVICE_FUNC inline double ipow( double x, int n ) { double v = 1.0; for(int k=0;k<n;k++) v *= x; return v; }

      // value of the basic moment (mu, p, q, s) for one bond
      ONIKA_HOST_DEVICE_FUNC inline double basic_value( const int* b, const double* R, const double* d, double dist )
      {
        const int mu = b[0], p = b[1], q = b[2], s = b[3];
        const double val = R[mu] * ( 1.0 / ipow( dist, p + q + s ) );
        return val * ( ipow( d[0], p ) * ipow( d[1], q ) * ipow( d[2], s ) );
      }

      // running powers x^k, y^k, z^k, r^k, k = 0 .. max_rank (same rounding as ipow)
      struct BondPowers
      {
        double c[kMtpMaxRank+1][3];
        double r[kMtpMaxRank+1];
        ONIKA_HOST_DEVICE_FUNC inline void init( const double* d, double dist, int max_rank )
        {
          c[0][0] = c[0][1] = c[0][2] = 1.0; r[0] = 1.0;
          for(int k=1;k<=max_rank;k++) { for(int a=0;a<3;a++) c[k][a] = c[k-1][a] * d[a]; r[k] = r[k-1] * dist; }
        }
      };

      // gradient of the basic moment (mu, p, q, s) of one bond with respect to r_ij
      ONIKA_HOST_DEVICE_FUNC inline void basic_jacobian( const int* b, const double* R, const double* dR, const double* d, double dist,
                                                         const BondPowers& P, double* jac )
      {
        const int mu = b[0], p = b[1], q = b[2], s = b[3], rank = p + q + s;
        const double norm_fac = 1.0 / P.r[rank];
        const double val = R[mu] * norm_fac;
        const double der = dR[mu] * norm_fac - rank * val / dist;
        const double pow0 = P.c[p][0], pow1 = P.c[q][1], pow2 = P.c[s][2];
        double powv = pow0 * pow1 * pow2;
        powv *= der / dist;
        jac[0] = powv * d[0];
        jac[1] = powv * d[1];
        jac[2] = powv * d[2];
        if( p != 0 ) jac[0] += val * p * P.c[p-1][0] * pow1 * pow2;
        if( q != 0 ) jac[1] += val * q * pow0 * P.c[q-1][1] * pow2;
        if( s != 0 ) jac[2] += val * s * pow0 * pow1 * P.c[s-1][2];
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

      // basic moments of central atom a of the chunk. host: one thread loops over the bonds and accumulates every
      // moment; device: a thread per moment loops over the bonds (same summation order)
      template<bool host>
      struct BasisFunctor
      {
        MtpView t;
        BondsView bv;
        MtpChunk ch;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int i = ch.order[ch.c0+a], ti = bv.type[i];
          const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
          const double rc2 = t.rmax * t.rmax;
          double* M = ch.M + a * size_t(t.nmom);
          double R[kMtpMaxRadialFuncs];
          if constexpr ( host )
          {
            for(int k=0;k<t.nmom;k++) M[k] = 0.0;
            for(int64_t b=b0;b<b1;b++)
            {
              double dist;
              if( !bond_ok( bv, b, rc2, dist ) ) continue;
              radial_functions<false>( t, ti, bv.type[ bv.j[b] ], dist, R, nullptr );
              for(int k=0;k<t.nbasic;k++) M[k] += basic_value( t.basic + 4*k, R, bv.rij + 3*b, dist );
            }
          }
          else
          {
            // bonds by tiles: the radial functions of a tile are computed once (a thread per bond) into shared memory,
            // then a thread per moment adds the tile, bonds in order
            ONIKA_CU_BLOCK_SHARED double sR[kMtpTile*kMtpMaxRadialFuncs];
            ONIKA_CU_BLOCK_SHARED double sD[kMtpTile*4];
            const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
            for(int k=tid;k<t.nmom;k+=B) M[k] = 0.0;
            for(int64_t t0=b0;t0<b1;t0+=kMtpTile)
            {
              const int nt = int( ( b1 - t0 < kMtpTile ) ? b1 - t0 : kMtpTile );
              ONIKA_CU_BLOCK_SYNC();
              for(int u=tid;u<nt;u+=B)
              {
                const int64_t b = t0 + u;
                double dist;
                if( bond_ok( bv, b, rc2, dist ) )
                {
                  radial_functions<false>( t, ti, bv.type[ bv.j[b] ], dist, R, nullptr );
                  for(int mu=0;mu<t.nrf;mu++) sR[u*kMtpMaxRadialFuncs+mu] = R[mu];
                  for(int c=0;c<3;c++) sD[4*u+c] = bv.rij[3*b+c];
                  sD[4*u+3] = dist;
                }
                else sD[4*u+3] = -1.0;
              }
              ONIKA_CU_BLOCK_SYNC();
              for(int k=tid;k<t.nbasic;k+=B)
              {
                const int* bk = t.basic + 4*k;
                double m = M[k];
                for(int u=0;u<nt;u++)
                {
                  if( sD[4*u+3] < 0.0 ) continue;
                  m += basic_value( bk, sR + u*kMtpMaxRadialFuncs, sD + 4*u, sD[4*u+3] );
                }
                M[k] = m;
              }
            }
          }
        }
      };

      // contraction tape, energy and its gradient with respect to the moments, a thread per central atom
      struct ReadoutFunctor
      {
        MtpView t;
        BondsView bv;
        MtpChunk ch;
        OutputsView out;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int i = ch.order[ch.c0+a], ti = bv.type[i];
          double* M = ch.M + a * size_t(t.nmom);
          double* G = ch.G + a * size_t(t.nmom);
          for(int k=0;k<t.ntimes;k++)
          {
            const int* tk = t.times + 4*k;
            M[tk[3]] += tk[2] * M[tk[0]] * M[tk[1]];
          }
          double e = t.spc[ti];
          for(int k=0;k<t.nmom;k++) G[k] = 0.0;
          for(int k=0;k<t.nscal;k++)
          {
            const int m = t.mapping[k];
            e += t.lin[k] * M[m];
            G[m] = t.lin[k];
          }
          for(int k=t.ntimes-1;k>=0;k--)
          {
            const int* tk = t.times + 4*k;
            const double v0 = M[tk[0]], v1 = M[tk[1]], v3 = G[tk[3]];
            G[tk[1]] += v3 * tk[2] * v0;
            G[tk[0]] += v3 * tk[2] * v1;
          }
          if( out.energy_atom != nullptr ) out.energy_atom[i] += e;
        }
      };

      // forces: dE_i / dr_ij = sum_k G_k dM_k / dr_ij added to j (-) and i (+), per-atom virial on i. host: one
      // thread loops over the bonds; device: a thread per bond
      template<bool host>
      struct ForcesFunctor
      {
        MtpView t;
        BondsView bv;
        MtpChunk ch;
        OutputsView out;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int B = host ? 1 : ONIKA_CU_BLOCK_SIZE, tid = host ? 0 : ONIKA_CU_THREAD_IDX;
          const int i = ch.order[ch.c0+a], ti = bv.type[i];
          const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
          const double rc2 = t.rmax * t.rmax;
          const double* G = ch.G + a * size_t(t.nmom);
          double R[kMtpMaxRadialFuncs], dR[kMtpMaxRadialFuncs];
          double fi[3] = { 0.0, 0.0, 0.0 }, vi[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
          for(int64_t b=b0+tid;b<b1;b+=B)
          {
            double dist;
            if( !bond_ok( bv, b, rc2, dist ) ) continue;
            const int j = bv.j[b];
            const double* d = bv.rij + 3*b;
            radial_functions<true>( t, ti, bv.type[j], dist, R, dR );
            BondPowers P;
            P.init( d, dist, t.max_rank );
            double fv[3] = { 0.0, 0.0, 0.0 };
            for(int k=0;k<t.nbasic;k++)
            {
              double jac[3];
              basic_jacobian( t.basic + 4*k, R, dR, d, dist, P, jac );
              fv[0] += G[k] * jac[0];
              fv[1] += G[k] * jac[1];
              fv[2] += G[k] * jac[2];
            }
            for(int c=0;c<3;c++) ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + c ] , -fv[c] );
            for(int c=0;c<3;c++) fi[c] += fv[c];
            vi[0] -= d[0] * fv[0]; vi[1] -= d[1] * fv[1]; vi[2] -= d[2] * fv[2];
            vi[3] -= d[0] * fv[1]; vi[4] -= d[0] * fv[2]; vi[5] -= d[1] * fv[2];
          }
          for(int c=0;c<3;c++) ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(i) + c ] , fi[c] );
          if( out.virial_atom != nullptr ) for(int c=0;c<6;c++) ONIKA_CU_ATOMIC_ADD( out.virial_atom[ 6 * size_t(i) + c ] , vi[c] );
        }
      };

      // descriptors B_k = M_map(k) of a central atom and, if agg != nullptr, the force-signed aggregate of their
      // gradients: for every bond, v = dB_k / dr_ij is added to agg[3k+c][i] and subtracted from agg[3k+c][j]
      // (flat atom indices). A thread per central atom; dB_k / dM by the tape backward seeded at M_map(k).
      struct DescriptorFunctor
      {
        MtpView t;
        BondsView bv;
        MtpChunk ch;
        double* desc = nullptr;            // [n_nodes][nscal]
        double* const* agg = nullptr;      // [3*nscal][n_nodes], or nullptr

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int i = ch.order[ch.c0+a], ti = bv.type[i];
          const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
          const double rc2 = t.rmax * t.rmax;
          double* M = ch.M + a * size_t(t.nmom);
          double* G = ch.G + a * size_t(t.nmom);
          for(int k=0;k<t.ntimes;k++)
          {
            const int* tk = t.times + 4*k;
            M[tk[3]] += tk[2] * M[tk[0]] * M[tk[1]];
          }
          for(int k=0;k<t.nscal;k++) desc[ size_t(i) * t.nscal + k ] = M[ t.mapping[k] ];
          if( agg == nullptr ) return;
          double R[kMtpMaxRadialFuncs], dR[kMtpMaxRadialFuncs];
          for(int k=0;k<t.nscal;k++)
          {
            for(int q=0;q<t.nmom;q++) G[q] = 0.0;
            G[ t.mapping[k] ] = 1.0;
            for(int s=t.ntimes-1;s>=0;s--)
            {
              const int* tk = t.times + 4*s;
              const double v0 = M[tk[0]], v1 = M[tk[1]], v3 = G[tk[3]];
              G[tk[1]] += v3 * tk[2] * v0;
              G[tk[0]] += v3 * tk[2] * v1;
            }
            for(int64_t b=b0;b<b1;b++)
            {
              double dist;
              if( !bond_ok( bv, b, rc2, dist ) ) continue;
              const int j = bv.j[b];
              const double* d = bv.rij + 3*b;
              radial_functions<true>( t, ti, bv.type[j], dist, R, dR );
              BondPowers P;
              P.init( d, dist, t.max_rank );
              double v[3] = { 0.0, 0.0, 0.0 };
              for(int q=0;q<t.nbasic;q++)
              {
                if( G[q] == 0.0 ) continue;
                double jac[3];
                basic_jacobian( t.basic + 4*q, R, dR, d, dist, P, jac );
                for(int c=0;c<3;c++) v[c] += G[q] * jac[c];
              }
              for(int c=0;c<3;c++)
              {
                ONIKA_CU_ATOMIC_ADD( agg[3*k+c][i] , v[c] );
                ONIKA_CU_ATOMIC_ADD( agg[3*k+c][j] , -v[c] );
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
    template<> struct BlockParallelForFunctorTraits< exaStamp::mlip_mtp::mtp_onika::BasisFunctor<false> > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::mlip_mtp::mtp_onika::ForcesFunctor<false> > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::mlip_mtp::mtp_onika::ReadoutFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::mlip_mtp::mtp_onika::DescriptorFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

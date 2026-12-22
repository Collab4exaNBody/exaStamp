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

// GPU kernels of small MTP models with moments and radial functions in registers, a thread per central atom (blocks of 64).
// Compiled shapes: MTP_GPU_SHAPES, the highest rank p+q+s of the basic moments of each radial function mu; at most kNB radial
// basis functions. Same model as mtp_kernels.h, only the order of the operations differs (round-off):
//   radial  R_mu(r) = (r - rmax)^2 P_mu(ksi), P_mu the Chebyshev sum as a polynomial (Horner)
//   basis   M = sum_j R_mu u^(p,q,s), u = r_ij / r: one square root and one division per bond
//   forces  sum_k G_k dM_k / dr_ij = u ( sum_mu R'_mu S_mu - u.A ) + A, S_mu = sum_k G_k u^(p,q,s), A = sum_mu R_mu / r grad_u S_mu
// The contraction tape stays in the shared ReadoutFunctor.

#include <exaStamp/mlip_mtp/mtp_kernels.h>

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_error.h>
#include <onika/parallel/block_parallel_for.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#define MTP_GPU_SHAPES(X) X(2,0) X(3,2,2)
#define MTP_GPU_INLINE ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline))

namespace exaStamp
{
  namespace mlip_mtp
  {
    namespace mtp_gpu
    {
      using mlip_utils::BondsView;
      using mlip_utils::OutputsView;

      static constexpr int kWave = 64;   // threads per block
      static constexpr int kNB = 8;      // coefficients of P_mu

      // monomials x^p y^q z^s by increasing rank L: index cum(L) + t(t+1)/2 + s, t = q + s
      ONIKA_HOST_DEVICE_FUNC inline constexpr int cum(int L) { return L * ( L + 1 ) * ( L + 2 ) / 6; }
      ONIKA_HOST_DEVICE_FUNC inline constexpr int midx(int p, int q, int s) { return cum( p + q + s ) + ( q + s ) * ( q + s + 1 ) / 2 + s; }
      ONIKA_HOST_DEVICE_FUNC inline constexpr int mrank(int e) { int L = 0; while( cum( L + 1 ) <= e ) ++ L; return L; }
      ONIKA_HOST_DEVICE_FUNC inline constexpr int mtail(int e) { const int r = e - cum( mrank( e ) ); int t = 0; while( ( t + 1 ) * ( t + 2 ) / 2 <= r ) ++ t; return t; }
      template<int E> struct Mono
      {
        static constexpr int L = mrank( E ), T = mtail( E );
        static constexpr int s = E - cum( L ) - T * ( T + 1 ) / 2, q = T - s, p = L - T;
        static_assert( midx( p, q, s ) == E , "monomial order" );
      };

      template<int... RK> struct Shape
      {
        static constexpr int NF = sizeof...(RK);
        ONIKA_HOST_DEVICE_FUNC static constexpr int rank(int mu) { const int r[NF] = { RK... }; return r[mu]; }
        ONIKA_HOST_DEVICE_FUNC static constexpr int off(int mu) { int o = 0; for(int v=0;v<mu;v++) o += cum( rank( v ) + 1 ); return o; }
        ONIKA_HOST_DEVICE_FUNC static constexpr int rmax() { int m = 0; for(int v=0;v<NF;v++) m = rank( v ) > m ? rank( v ) : m; return m; }
        static constexpr int ND = off( NF );             // dense moments, slot off(mu) + midx(p,q,s)
        static constexpr int NM = cum( rmax() + 1 );     // monomials of a bond
      };

      // m[e] = u^(p,q,s)
      template<int NM, int E = 0>
      MTP_GPU_INLINE void monomials( double ux, double uy, double uz, double* m )
      {
        if constexpr ( E < NM )
        {
          using K = Mono<E>;
          if constexpr ( E == 0 ) m[0] = 1.0;
          else if constexpr ( K::p > 0 ) m[E] = m[ midx( K::p-1, K::q, K::s ) ] * ux;
          else if constexpr ( K::q > 0 ) m[E] = m[ midx( 0, K::q-1, K::s ) ] * uy;
          else m[E] = m[ midx( 0, 0, K::s-1 ) ] * uz;
          monomials<NM,E+1>( ux, uy, uz, m );
        }
      }

      template<class S, int MU, int E = 0>
      MTP_GPU_INLINE void add_moments( double R, const double* m, double* acc )
      {
        if constexpr ( E < cum( S::rank( MU ) + 1 ) )
        {
          acc[ S::off( MU ) + E ] += R * m[E];
          add_moments<S,MU,E+1>( R, m, acc );
        }
      }

      // s = S_mu, (gx, gy, gz) = grad_u S_mu
      template<class S, int MU, int E = 0>
      MTP_GPU_INLINE void contract( const double* g, const double* m, double& s, double& gx, double& gy, double& gz )
      {
        if constexpr ( E < cum( S::rank( MU ) + 1 ) )
        {
          using K = Mono<E>;
          const double w = g[ S::off( MU ) + E ];
          s += w * m[E];
          if constexpr ( K::p > 0 ) gx += ( K::p * w ) * m[ midx( K::p-1, K::q, K::s ) ];
          if constexpr ( K::q > 0 ) gy += ( K::q * w ) * m[ midx( K::p, K::q-1, K::s ) ];
          if constexpr ( K::s > 0 ) gz += ( K::s * w ) * m[ midx( K::p, K::q, K::s-1 ) ];
          contract<S,MU,E+1>( g, m, s, gx, gy, gz );
        }
      }

      // single species: coefficients in the functor (kernel arguments, scalar registers); else tab, by species pair
      template<class S> struct GpuView
      {
        double pc[S::NF*kNB];              // [mu][n], scaling included
        double rmax = 0.0, mid = 0.0, inv_span = 0.0;   // ksi = ( 2 r - mid ) inv_span
        const double* tab = nullptr;       // [ti*nsp+tj][mu][n]
        const int* map = nullptr;          // [ND] basic moment of a dense slot, -1: none
        int nsp = 1, nmom = 0, nbasic = 0;
      };

      // P(ksi) and, if der, P'(ksi)
      template<bool der>
      MTP_GPU_INLINE void poly( const double* c, double ksi, double& P, double& D )
      {
        P = c[kNB-1]; D = 0.0;
#       pragma unroll
        for(int n=kNB-2;n>=0;n--) { if constexpr ( der ) D = D * ksi + P; P = P * ksi + c[n]; }
      }

      template<class S, bool One>
      struct GpuBasisFunctor
      {
        GpuView<S> v;
        BondsView bv;
        MtpChunk ch;
        int nc = 0;

        template<int MU>
        MTP_GPU_INLINE void radial( const double* c, double ksi, double w, const double* m, double* acc ) const
        {
          if constexpr ( MU < S::NF )
          {
            double P, D;
            poly<false>( c + MU * kNB, ksi, P, D );
            add_moments<S,MU>( w * P, m, acc );
            radial<MU+1>( c, ksi, w, m, acc );
          }
        }

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t blk ) const
        {
          const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
          const double rc2 = v.rmax * v.rmax;
          const size_t a1 = ( blk + 1 ) * kWave < size_t(nc) ? ( blk + 1 ) * kWave : size_t(nc);
          for(size_t a=blk*kWave+tid;a<a1;a+=B)
          {
            const int i = ch.order[ch.c0+a];
            const int ti = One ? 0 : bv.type[i];
            const int64_t b1 = bv.offset[i+1];
            double acc[S::ND];
#           pragma unroll
            for(int e=0;e<S::ND;e++) acc[e] = 0.0;
            for(int64_t b=bv.offset[i];b<b1;b++)
            {
              const double dx = bv.rij[3*b], dy = bv.rij[3*b+1], dz = bv.rij[3*b+2];
              const double r2 = dx*dx + dy*dy + dz*dz;
              if( !( r2 < rc2 && r2 > 0.0 ) ) continue;
              const double* c = v.pc;
              if constexpr ( !One )
              {
                const int tj = bv.type[ bv.j[b] ];
                if( tj < 0 ) continue;
                c = v.tab + size_t( ti * v.nsp + tj ) * ( S::NF * kNB );
              }
              const double r = sqrt( r2 ), ri = 1.0 / r, dmc = r - v.rmax;
              double m[S::NM];
              monomials<S::NM>( dx * ri, dy * ri, dz * ri, m );
              radial<0>( c, ( 2.0 * r - v.mid ) * v.inv_span, dmc * dmc, m, acc );
            }
            double* M = ch.M + a * size_t(v.nmom);
#           pragma unroll
            for(int e=0;e<S::ND;e++) { const int k = v.map[e]; if( k >= 0 ) M[k] = acc[e]; }
            for(int k=v.nbasic;k<v.nmom;k++) M[k] = 0.0;
          }
        }
      };

      template<class S, bool One, bool Vir>
      struct GpuForcesFunctor
      {
        GpuView<S> v;
        BondsView bv;
        MtpChunk ch;
        OutputsView out;
        int nc = 0;

        // fr = sum_mu R'_mu S_mu, (ax, ay, az) = sum_mu R_mu grad_u S_mu
        template<int MU>
        MTP_GPU_INLINE void radial( const double* c, double ksi, double dmc, const double* g, const double* m,
                                    double& fr, double& ax, double& ay, double& az ) const
        {
          if constexpr ( MU < S::NF )
          {
            double P, D, s = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
            poly<true>( c + MU * kNB, ksi, P, D );
            contract<S,MU>( g, m, s, gx, gy, gz );
            fr += dmc * ( 2.0 * P + dmc * ( 2.0 * v.inv_span ) * D ) * s;
            const double R = dmc * dmc * P;
            if constexpr ( S::rank( MU ) > 0 ) { ax += R * gx; ay += R * gy; az += R * gz; }
            radial<MU+1>( c, ksi, dmc, g, m, fr, ax, ay, az );
          }
        }

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t blk ) const
        {
          const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
          const double rc2 = v.rmax * v.rmax;
          const size_t a1 = ( blk + 1 ) * kWave < size_t(nc) ? ( blk + 1 ) * kWave : size_t(nc);
          for(size_t a=blk*kWave+tid;a<a1;a+=B)
          {
            const int i = ch.order[ch.c0+a];
            const int ti = One ? 0 : bv.type[i];
            const int64_t b1 = bv.offset[i+1];
            const double* G = ch.G + a * size_t(v.nmom);
            double g[S::ND];
#           pragma unroll
            for(int e=0;e<S::ND;e++) { const int k = v.map[e]; g[e] = k >= 0 ? G[k] : 0.0; }
            double fx = 0.0, fy = 0.0, fz = 0.0, vxx = 0.0, vyy = 0.0, vzz = 0.0, vxy = 0.0, vxz = 0.0, vyz = 0.0;
            for(int64_t b=bv.offset[i];b<b1;b++)
            {
              const double dx = bv.rij[3*b], dy = bv.rij[3*b+1], dz = bv.rij[3*b+2];
              const double r2 = dx*dx + dy*dy + dz*dz;
              if( !( r2 < rc2 && r2 > 0.0 ) ) continue;
              const int j = bv.j[b];
              const double* c = v.pc;
              if constexpr ( !One )
              {
                const int tj = bv.type[j];
                if( tj < 0 ) continue;
                c = v.tab + size_t( ti * v.nsp + tj ) * ( S::NF * kNB );
              }
              const double r = sqrt( r2 ), ri = 1.0 / r;
              const double ux = dx * ri, uy = dy * ri, uz = dz * ri;
              double m[S::NM];
              monomials<S::NM>( ux, uy, uz, m );
              double fr = 0.0, ax = 0.0, ay = 0.0, az = 0.0;
              radial<0>( c, ( 2.0 * r - v.mid ) * v.inv_span, r - v.rmax, g, m, fr, ax, ay, az );
              ax *= ri; ay *= ri; az *= ri;
              fr -= ux * ax + uy * ay + uz * az;
              const double px = ux * fr + ax, py = uy * fr + ay, pz = uz * fr + az;
              ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j)     ] , -px );
              ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + 1 ] , -py );
              ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + 2 ] , -pz );
              fx += px; fy += py; fz += pz;
              if constexpr ( Vir ) { vxx -= dx * px; vyy -= dy * py; vzz -= dz * pz; vxy -= dx * py; vxz -= dx * pz; vyz -= dy * pz; }
            }
            ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(i)     ] , fx );
            ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(i) + 1 ] , fy );
            ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(i) + 2 ] , fz );
            if constexpr ( Vir )   // written by the central atom only
            {
              double* w = out.virial_atom + 6 * size_t(i);
              w[0] += vxx; w[1] += vyy; w[2] += vzz; w[3] += vxy; w[4] += vxz; w[5] += vyz;
            }
          }
        }
      };

      struct MtpGpuTables
      {
        bool built = false;       // build attempted
        int shape = -1;           // index in MTP_GPU_SHAPES, -1: none fits
        std::string why;          // reason when none fits
        onika::memory::CudaMMVector<double> poly;   // [nsp*nsp][NF][kNB]
        onika::memory::CudaMMVector<int> map;       // [ND]
      };

      template<class S>
      inline bool build_shape( const MtpTables& T, MtpGpuTables& F )
      {
        if( T.nrf > S::NF || T.nrb > kNB || T.nrb < 1 ) { F.why = "more radial functions than the compiled shapes"; return false; }
        F.map.assign( S::ND , -1 );
        for(int k=0;k<T.nbasic;k++)
        {
          const int mu = T.basic[4*k], p = T.basic[4*k+1], q = T.basic[4*k+2], s = T.basic[4*k+3];
          if( mu < 0 || mu >= S::NF || p + q + s > S::rank( mu ) ) { F.why = "moments of higher rank than the compiled shapes"; return false; }
          int& slot = F.map[ S::off( mu ) + midx( p, q, s ) ];
          if( slot >= 0 ) { F.why = "repeated basic moment"; return false; }
          slot = k;
        }
        // Chebyshev polynomials as monomials: T_n = 2 x T_{n-1} - T_{n-2}
        double tc[kNB][kNB] = {};
        tc[0][0] = 1.0; tc[1][1] = 1.0;
        for(int n=2;n<kNB;n++) for(int k=0;k<kNB;k++) tc[n][k] = ( k > 0 ? 2.0 * tc[n-1][k-1] : 0.0 ) - tc[n-2][k];
        const size_t np = size_t( T.nsp ) * T.nsp;
        F.poly.assign( np * S::NF * kNB , 0.0 );
        for(size_t pr=0;pr<np;pr++) for(int mu=0;mu<T.nrf;mu++) for(int n=0;n<T.nrb;n++) for(int k=0;k<=n;k++)
          F.poly[ ( pr * S::NF + mu ) * kNB + k ] += T.scaling * T.rcoef[ ( pr * T.nrf + mu ) * T.nrb + n ] * tc[n][k];
        return true;
      }

      inline bool mtp_gpu_prepare( const MtpTables& T, MtpGpuTables& F )
      {
        if( F.built ) return F.shape >= 0;
        F.built = true;
        int s = 0;
#       define MTP_GPU_TRY(...) if( F.shape < 0 && build_shape< Shape<__VA_ARGS__> >( T, F ) ) F.shape = s; ++ s;
        MTP_GPU_SHAPES(MTP_GPU_TRY)
#       undef MTP_GPU_TRY
        return F.shape >= 0;
      }

      template<class S, bool One, class LaunchT>
      inline void compute_shape( const MtpTables& T, MtpBuffers& buf, const MtpGpuTables& F, const BondsView& bv, OutputsView& out, double mem_gb, const LaunchT& pec )
      {
        const int n_central = bv.n_central;
        if( n_central <= 0 ) return;
        const MtpView tv = make_view( T );
        const size_t nmom = std::max( 1 , T.nmom );
        const double budget = ( mem_gb > 0 ? mem_gb : 1.0 ) * 1e9 / 8.0;
        const int chunk = std::max( 1 , std::min( n_central , int( std::min( budget / double( 2 * nmom ) , 2.0e9 ) ) ) );
        buf.M.resize( nmom * chunk );
        buf.G.resize( nmom * chunk );
        MtpChunk ch;
        ch.order = bv.central_atoms;
        ch.M = buf.M.data();
        ch.G = buf.G.data();
        GpuView<S> v;
        for(int k=0;k<S::NF*kNB;k++) v.pc[k] = F.poly[k];
        v.rmax = T.rmax; v.mid = T.rmin + T.rmax; v.inv_span = 1.0 / ( T.rmax - T.rmin );
        v.tab = F.poly.data(); v.map = F.map.data();
        v.nsp = T.nsp; v.nmom = T.nmom; v.nbasic = T.nbasic;
        onika::parallel::BlockParallelForOptions bo;
        bo.max_block_size = kWave;
        for(int c0=0;c0<n_central;c0+=chunk)
        {
          const int nc = std::min( chunk , n_central - c0 );
          const size_t nblk = ( size_t(nc) + kWave - 1 ) / kWave;
          ch.c0 = c0;
          onika::parallel::block_parallel_for( nblk , GpuBasisFunctor<S,One>{ v, bv, ch, nc } , pec.op->parallel_execution_context("mtp_basis") , bo );
          pec.flat( nc , mtp_onika::ReadoutFunctor{ tv, bv, ch, out } , "mtp_readout" );
          if( out.virial_atom != nullptr )
            onika::parallel::block_parallel_for( nblk , GpuForcesFunctor<S,One,true>{ v, bv, ch, out, nc } , pec.op->parallel_execution_context("mtp_forces") , bo );
          else
            onika::parallel::block_parallel_for( nblk , GpuForcesFunctor<S,One,false>{ v, bv, ch, out, nc } , pec.op->parallel_execution_context("mtp_forces") , bo );
        }
        ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() );
      }

      // forces, per-atom energies and virials added into out (energy_atom, virial_atom: skipped if null)
      template<class LaunchT>
      inline void mtp_gpu_compute( const MtpTables& T, MtpBuffers& buf, const MtpGpuTables& F, const BondsView& bv, OutputsView& out, double mem_gb, const LaunchT& pec )
      {
        int s = 0;
#       define MTP_GPU_RUN(...) if( F.shape == s ) { if( T.nsp == 1 ) compute_shape<Shape<__VA_ARGS__>,true>( T, buf, F, bv, out, mem_gb, pec ); \
                                                     else compute_shape<Shape<__VA_ARGS__>,false>( T, buf, F, bv, out, mem_gb, pec ); } ++ s;
        MTP_GPU_SHAPES(MTP_GPU_RUN)
#       undef MTP_GPU_RUN
      }
    }
  }
}

namespace onika
{
  namespace parallel
  {
    template<class S, bool One> struct BlockParallelForFunctorTraits< exaStamp::mlip_mtp::mtp_gpu::GpuBasisFunctor<S,One> > { static inline constexpr bool CudaCompatible = true; };
    template<class S, bool One, bool Vir> struct BlockParallelForFunctorTraits< exaStamp::mlip_mtp::mtp_gpu::GpuForcesFunctor<S,One,Vir> > { static inline constexpr bool CudaCompatible = true; };
  }
}

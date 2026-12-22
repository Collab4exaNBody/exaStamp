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

// GPU kernels of the polynomial MLP for models of a compiled shape (POLYMLP_GPU_SHAPES: lmax, gaussians, elements), at most two
// factors per feature term and three per polynomial term, equally spaced gaussians of one width. Same model as
// polymlp_kernels.h, only the order of the operations differs (round-off):
//   X [atom][nu][lm][n][re, im]   sums over the neighbours of type nu of f_n(r) Q_lm(uz) (ux + i uy)^m, Q_lm the monic associated
//           Legendre polynomials; the norms of Y_lm and the channel factors are in the coefficients of the feature terms
//   basis   blocks of 64 atoms x one (l, m), a thread per atom, sums in registers
//   readout a block of 64 threads per atom: X, dE/dX, features and dE/dfeature in shared memory, the threads sharing the terms
//           D_k = sum c X_p X_q and E = sum w D_a D_b D_c; dE/dX overwrites X
//   forces  a block of 64 threads per atom, a thread per neighbour, dE/dX of the atom in shared memory

#include <exaStamp/mlip_polymlp/polymlp_tables.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include <exaStamp/mlip_utils/mlip_ylm.h>

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_error.h>
#include <onika/parallel/block_parallel_for.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

#define POLYMLP_GPU_SHAPES(X) X(4,10,2)
#define POLYMLP_GPU_INLINE ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline))

namespace exaStamp
{
  namespace mlip_polymlp
  {
    namespace polymlp_gpu
    {
      using mlip_utils::BondsView;
      using mlip_utils::OutputsView;

      static constexpr int kWave = 64;     // threads per block
      static constexpr int kMaxF = 190;    // largest number of features; slot kMaxF holds the constant 1

      ONIKA_HOST_DEVICE_FUNC inline constexpr double cq(int l, int m) { return double( ( l - 1 ) * ( l - 1 ) - m * m ) / double( ( 2 * l - 3 ) * ( 2 * l - 1 ) ); }
      ONIKA_HOST_DEVICE_FUNC inline constexpr int l_of(int lm) { int l = 0; while( ( l + 1 ) * ( l + 2 ) / 2 <= lm ) ++ l; return l; }

      template<int LM_, int NG_, int NEL_> struct Shape
      {
        static constexpr int LM = LM_, NG = NG_, NEL = NEL_;
        static constexpr int NLH = ( LM + 1 ) * ( LM + 2 ) / 2;
        static constexpr int NX1 = 2 * NLH * NG;      // slots of a neighbour type: 2 ( lm NG + n ) + (0: re, 1: im)
        static constexpr int NX = NEL * NX1;          // slot NX holds the constant 1
      };

      struct FeatTerm { double c; uint16_t p, q, k, pad; };        // D_k += c X_p X_q
      struct PolyTerm { double w; uint16_t a, b, c, pad; };        // E += w D_a D_b D_c

      struct GpuView
      {
        double rc = 0.0, beta = 0.0, muc = 0.0, h2b = 0.0;         // muc: centre of gaussian NG/2, h2b = 2 beta spacing
        const double* gk = nullptr;                                // [NG] exp( -beta ( ( n - NG/2 ) spacing )^2 )
        const FeatTerm* ft = nullptr;
        const PolyTerm* pt = nullptr;
        const int* ft0 = nullptr;                                  // [nel+1]
        const int* pt0 = nullptr;
      };

      struct GpuChunk { const int* order = nullptr; double* X = nullptr; int c0 = 0; int nc = 0; };

      // f_n(r) = exp( -beta ( r - mu_n )^2 ) fc(r) and derivatives, from the central gaussian outwards
      template<class S, bool DER>
      POLYMLP_GPU_INLINE void gaussians( const GpuView& v, double r, double (&f)[S::NG], double (&df)[S::NG] )
      {
        static constexpr int C = S::NG / 2;
        const double th = ( M_PI / v.rc ) * r;
        const double fc = 0.5 * ( 1.0 + cos( th ) );
        const double dfc = DER ? ( -0.5 * M_PI / v.rc ) * sin( th ) : 0.0;
        const double x = r - v.muc;
        const double g0 = exp( -v.beta * x * x ), up = exp( v.h2b * x ), dn = exp( -v.h2b * x );
        double g = g0;
#       pragma unroll
        for(int n=C;n<S::NG;n++) { f[n] = g * v.gk[n]; g *= up; }
        g = g0 * dn;
#       pragma unroll
        for(int n=C-1;n>=0;n--) { f[n] = g * v.gk[n]; g *= dn; }
#       pragma unroll
        for(int n=0;n<S::NG;n++)
        {
          if constexpr ( DER ) df[n] = f[n] * ( dfc - fc * ( 2.0 * v.beta * x - v.h2b * ( n - C ) ) );
          f[n] *= fc;
        }
      }

      template<class S>
      struct GpuBasisFunctor
      {
        GpuView v;
        BondsView bv;
        GpuChunk ch;

        template<int LMI>
        POLYMLP_GPU_INLINE void run( size_t ab ) const
        {
          static constexpr int L = l_of( LMI ), MM = LMI - L * ( L + 1 ) / 2, NG = S::NG, NEL = S::NEL;
          const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
          const double rc2 = v.rc * v.rc;
          const size_t a1 = ( ab + 1 ) * kWave < size_t(ch.nc) ? ( ab + 1 ) * kWave : size_t(ch.nc);
          for(size_t a=ab*kWave+tid;a<a1;a+=B)
          {
            const int i = ch.order[ch.c0+a];
            const int64_t b1 = bv.end( i );
            double ar[NEL][NG], ai[NEL][NG];
#           pragma unroll
            for(int e=0;e<NEL;e++)
#             pragma unroll
              for(int n=0;n<NG;n++) { ar[e][n] = 0.0; ai[e][n] = 0.0; }
            for(int64_t b=bv.offset[i];b<b1;b++)
            {
              const double dx = bv.rij[3*b], dy = bv.rij[3*b+1], dz = bv.rij[3*b+2];
              const double r2 = dx*dx + dy*dy + dz*dz;
              if( !( r2 < rc2 && r2 > 0.0 ) ) continue;
              const int nu = bv.type[ bv.j[b] ];
              if( nu < 0 ) continue;
              const double r = sqrt( r2 ), ri = 1.0 / r, ux = dx * ri, uy = dy * ri, uz = dz * ri;
              double f[NG], df[NG];
              gaussians<S,false>( v, r, f, df );
              double pr = 1.0, pi = 0.0;
#             pragma unroll
              for(int m=0;m<MM;m++) { const double t = pr; pr = ux * t - uy * pi; pi = ux * pi + uy * t; }
              double q = 1.0, q1 = 0.0;
#             pragma unroll
              for(int l=MM+1;l<=L;l++) { const double t = ( l == MM + 1 ) ? uz : uz * q - cq( l, MM ) * q1; q1 = q; q = t; }
#             pragma unroll
              for(int e=0;e<NEL;e++)
              {
                const double yr = nu == e ? q * pr : 0.0, yi = nu == e ? q * pi : 0.0;
#               pragma unroll
                for(int n=0;n<NG;n++) { ar[e][n] += f[n] * yr; if constexpr ( MM > 0 ) ai[e][n] += f[n] * yi; }
              }
            }
            double* X = ch.X + a * S::NX;
#           pragma unroll
            for(int e=0;e<NEL;e++)
#             pragma unroll
              for(int n=0;n<NG;n++) { double* x = X + e * S::NX1 + 2 * ( LMI * NG + n ); x[0] = ar[e][n]; x[1] = ai[e][n]; }
          }
        }

        template<int LMI>
        POLYMLP_GPU_INLINE void dispatch( int g, size_t ab ) const
        {
          if( g == LMI ) run<LMI>( ab );
          else if constexpr ( LMI + 1 < S::NLH ) dispatch<LMI+1>( g, ab );
        }

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t blk ) const { dispatch<0>( int( blk % S::NLH ), blk / S::NLH ); }
      };

      template<class S>
      struct GpuReadoutFunctor
      {
        GpuView v;
        BondsView bv;
        GpuChunk ch;
        OutputsView out;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          static constexpr int NX = S::NX, W0 = NX + 1, D0 = W0 + NX + 1, G0 = D0 + kMaxF + 1, E0 = G0 + kMaxF + 1;
          ONIKA_CU_BLOCK_SHARED double sh[E0+1];
          const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
          const int i = ch.order[ch.c0+a], ti = bv.type[i];
          double* X = ch.X + a * NX;
          for(int p=tid;p<NX;p+=B) sh[p] = X[p];
          for(int p=W0+tid;p<=E0;p+=B) sh[p] = 0.0;
          if( tid == 0 ) sh[NX] = 1.0;
          ONIKA_CU_BLOCK_SYNC();
          if( tid == 0 ) sh[D0+kMaxF] = 1.0;
          const int f0 = v.ft0[ti], f1 = v.ft0[ti+1];
          for(int t=f0+tid;t<f1;t+=B)
          {
            const FeatTerm x = v.ft[t];
            ONIKA_CU_ATOMIC_ADD( sh[D0+x.k] , x.c * sh[x.p] * sh[x.q] );
          }
          ONIKA_CU_BLOCK_SYNC();
          double e = 0.0;
          const int p1 = v.pt0[ti+1];
          for(int t=v.pt0[ti]+tid;t<p1;t+=B)
          {
            const PolyTerm x = v.pt[t];
            const double da = sh[D0+x.a], db = sh[D0+x.b], dc = sh[D0+x.c];
            const double wa = x.w * da, bc = db * dc;
            e += wa * bc;
            ONIKA_CU_ATOMIC_ADD( sh[G0+x.a] , x.w * bc );
            if( x.b != kMaxF ) ONIKA_CU_ATOMIC_ADD( sh[G0+x.b] , wa * dc );
            if( x.c != kMaxF ) ONIKA_CU_ATOMIC_ADD( sh[G0+x.c] , wa * db );
          }
          ONIKA_CU_ATOMIC_ADD( sh[E0] , e );
          ONIKA_CU_BLOCK_SYNC();
          for(int t=f0+tid;t<f1;t+=B)
          {
            const FeatTerm x = v.ft[t];
            const double g = x.c * sh[G0+x.k];
            ONIKA_CU_ATOMIC_ADD( sh[W0+x.p] , g * sh[x.q] );
            if( x.q != NX ) ONIKA_CU_ATOMIC_ADD( sh[W0+x.q] , g * sh[x.p] );
          }
          ONIKA_CU_BLOCK_SYNC();
          for(int p=tid;p<NX;p+=B) X[p] = sh[W0+p];
          if( tid == 0 && out.energy_atom != nullptr ) out.energy_atom[i] += sh[E0];
        }
      };

      // dE_i / d r_ij. w: dE/dX of the neighbour type. l outer, m descending (Q_{l,m+1} gives dQ_lm / duz = (l - m) Q_{l,m+1}), Horner
      // in ux + i uy
      template<class S>
      POLYMLP_GPU_INLINE void bond_force( const double (&R)[S::NG], const double (&dR)[S::NG], const double* w,
                                          double ux, double uy, double uz, double inv_r, double& fx, double& fy, double& fz )
      {
        static constexpr int LM = S::LM, NG = S::NG;
        double rad = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
        double q1[LM+1], q2[LM+1];     // Q_{l-1,m}, Q_{l-2,m}
#       pragma unroll
        for(int m=0;m<=LM;m++) { q1[m] = 0.0; q2[m] = 0.0; }
#       pragma unroll
        for(int l=0;l<=LM;l++)
        {
          double qp = 0.0;             // Q_{l,m+1}
          double er = 0.0, ei = 0.0, pr = 0.0, pi = 0.0, zr = 0.0, zi = 0.0;
#         pragma unroll
          for(int mm=0;mm<=l;mm++)
          {
            const int m = l - mm;
            double q;
            if( l == m ) q = 1.0;
            else if( l == m + 1 ) q = uz;
            else q = uz * q1[m] - cq( l, m ) * q2[m];
            const double dq = ( l - m ) * qp;
            qp = q; q2[m] = q1[m]; q1[m] = q;
            const double* wl = w + 2 * ( ( l * ( l + 1 ) / 2 + m ) * NG );
            double sr = 0.0, dr = 0.0, si = 0.0, di = 0.0;
#           pragma unroll
            for(int n=0;n<NG;n++)
            {
              const double wr = wl[2*n];
              sr += R[n] * wr; dr += dR[n] * wr;
              if( m > 0 ) { const double wi = wl[2*n+1]; si += R[n] * wi; di += dR[n] * wi; }
            }
            // sum_m of ( .r + i .i ) u^m with the conjugate of the weights: only the real parts are used at the end
            const double e0 = er, z0 = zr, p0 = pr;
            er = q * dr + ( ux * e0 - uy * ei );
            zr = dq * sr + ( ux * z0 - uy * zi );
            if( m > 0 )
            {
              ei = ( ux * ei + uy * e0 ) - q * di;
              zi = ( ux * zi + uy * z0 ) - dq * si;
              const double mq = m * q;
              pr = mq * sr + ( ux * p0 - uy * pi );
              pi = ( ux * pi + uy * p0 ) - mq * si;
            }
          }
          rad += er; gx += pr; gy -= pi; gz += zr;
        }
        const double a = rad - ( ux * gx + uy * gy + uz * gz ) * inv_r;
        fx = a * ux + gx * inv_r;
        fy = a * uy + gy * inv_r;
        fz = a * uz + gz * inv_r;
      }

      template<class S, bool Vir>
      struct GpuForcesFunctor
      {
        GpuView v;
        BondsView bv;
        GpuChunk ch;
        OutputsView out;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          static constexpr int NSH = S::NX > 9 * kWave ? S::NX : 9 * kWave;
          ONIKA_CU_BLOCK_SHARED double sh[NSH];
          const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
          const int i = ch.order[ch.c0+a];
          const double* W = ch.X + a * S::NX;
          for(int p=tid;p<S::NX;p+=B) sh[p] = W[p];
          ONIKA_CU_BLOCK_SYNC();
          const double rc2 = v.rc * v.rc;
          const int64_t b1 = bv.end( i );
          double fi[3] = { 0.0, 0.0, 0.0 }, vi[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
          for(int64_t b=bv.offset[i]+tid;b<b1;b+=B)
          {
            const double dx = bv.rij[3*b], dy = bv.rij[3*b+1], dz = bv.rij[3*b+2];
            const double r2 = dx*dx + dy*dy + dz*dz;
            if( !( r2 < rc2 && r2 > 0.0 ) ) continue;
            const int j = bv.j[b], nu = bv.type[j];
            if( nu < 0 ) continue;
            const double r = sqrt( r2 ), ri = 1.0 / r;
            double f[S::NG], df[S::NG], fx, fy, fz;
            gaussians<S,true>( v, r, f, df );
            bond_force<S>( f, df, sh + nu * S::NX1, dx * ri, dy * ri, dz * ri, ri, fx, fy, fz );
            ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j)     ] , -fx );
            ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + 1 ] , -fy );
            ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + 2 ] , -fz );
            fi[0] += fx; fi[1] += fy; fi[2] += fz;
            if constexpr ( Vir )
            {
              vi[0] -= dx * fx; vi[1] -= dy * fy; vi[2] -= dz * fz;
              vi[3] -= dx * fy; vi[4] -= dx * fz; vi[5] -= dy * fz;
            }
          }
          // block reduction of the central atom's force and virial
          static constexpr int nk = Vir ? 9 : 3;
          ONIKA_CU_BLOCK_SYNC();
          for(int k=0;k<3;k++) sh[k*B+tid] = fi[k];
          if constexpr ( Vir ) for(int k=0;k<6;k++) sh[(3+k)*B+tid] = vi[k];
          ONIKA_CU_BLOCK_SYNC();
          for(int k=tid;k<nk;k+=B)
          {
            double s = 0.0;
            for(int x=0;x<B;x++) s += sh[k*B+x];
            if( k < 3 ) ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(i) + k ] , s );
            else if constexpr ( Vir ) out.virial_atom[ 6 * size_t(i) + k - 3 ] += s;
          }
        }
      };

      struct PolymlpGpuTables
      {
        bool built = false;       // build attempted
        int shape = -1;           // index in POLYMLP_GPU_SHAPES, -1: none fits
        std::string why;          // reason when none fits
        double beta = 0.0, muc = 0.0, h2b = 0.0;
        onika::memory::CudaMMVector<double> gk;
        onika::memory::CudaMMVector<FeatTerm> ft;
        onika::memory::CudaMMVector<PolyTerm> pt;
        onika::memory::CudaMMVector<int> ft0, pt0;
        onika::memory::CudaMMVector<double> X;    // [chunk][NX]
      };

      // sorted terms spread so that the threads of a row of kWave terms work on different features
      template<class V, class TermT>
      inline void spread( const std::vector<TermT>& in, V& out )
      {
        const size_t n = in.size(), rows = ( n + kWave - 1 ) / kWave, base = out.size();
        out.resize( base + n );
        size_t x = 0;
        for(size_t r=0;r<rows;r++) for(size_t k=r;k<n;k+=rows) out[ base + x ++ ] = in[k];
      }

      template<class S>
      inline bool build_shape( const PolymlpTables& T, PolymlpGpuTables& F )
      {
        using mlip_utils::lmh;
        if( T.lmax > S::LM || T.ng > S::NG || T.nel > S::NEL ) { F.why = "model larger than the compiled shapes"; return false; }
        if( T.nfeat_max > kMaxF ) { F.why = "too many features"; return false; }
        const double h = T.ng > 1 ? T.mu[1] - T.mu[0] : 0.0;
        for(int n=0;n<T.ng;n++) if( T.beta[n] != T.beta[0] || std::abs( T.mu[n] - ( T.mu[0] + n * h ) ) > 1e-14 * T.rc ) { F.why = "gaussians not equally spaced or of several widths"; return false; }
        static constexpr int C = S::NG / 2;
        F.beta = T.beta[0]; F.muc = T.mu[0] + C * h; F.h2b = 2.0 * F.beta * h;
        F.gk.resize( S::NG );
        for(int n=0;n<S::NG;n++) F.gk[n] = std::exp( -F.beta * ( n - C ) * h * ( n - C ) * h );
        // Y_lm = N_lm Q_lm (ux + i uy)^m
        std::vector<double> norm( T.nlh , 1.0 );
        for(int l=1;l<=T.lmax;l++) for(int m=0;m<=l;m++)
        {
          const double a = T.ylm_a[ lmh(l,m) ];
          norm[ lmh(l,m) ] = a * ( m == l ? norm[ lmh(l-1,l-1) ] : norm[ lmh(l-1,m) ] );
          if( l - m >= 2 && std::abs( T.ylm_b[ lmh(l,m) ] - a * T.ylm_a[ lmh(l-1,m) ] * cq(l,m) ) > 1e-12 ) { F.why = "unexpected Y_lm recurrence"; return false; }
        }
        F.ft.clear(); F.pt.clear(); F.ft0.assign( 1 , 0 ); F.pt0.assign( 1 , 0 );
        for(int t=0;t<T.nel;t++)
        {
          // channel c = s ( X_re + i sg X_im )
          struct Chan { int re = 0; double s = 0.0, sg = 0.0; };
          auto chan = [&]( int c )
          {
            const int h0 = T.ch0[t] + c, sq = T.src0[t] + T.ch_src[h0], lm = T.src_lm[sq];
            Chan x;
            x.re = T.src_nu[sq] * S::NX1 + 2 * ( lm * S::NG + T.src_n[sq] );
            x.s = T.ch_scale[h0] * norm[lm];
            x.sg = lm == lmh( l_of(lm) , 0 ) ? 0.0 : ( T.ch_conj[h0] ? -1.0 : 1.0 );
            return x;
          };
          std::map< std::array<int,3> , double > terms;     // (feature, p, q) -> coefficient
          auto add = [&]( int k, int p, int q, double c ) { terms[ { k , std::min(p,q) , std::max(p,q) } ] += c; };
          int c1 = 0;
          for(int n=T.no0[t];n<T.no0[t+1];n++)
          {
            const int d = T.node_depth[n];
            if( d > 2 ) { F.why = "feature terms of more than two factors"; return false; }
            const Chan y = chan( T.node_ch[n] );
            if( d == 1 ) c1 = T.node_ch[n];
            const Chan x = chan( c1 );
            for(int64_t s=T.nto[n];s<T.nto[n+1];s++)
            {
              const double c = T.nt_coef[s];
              const int k = T.nt_feat[s];
              if( d == 1 ) add( k , y.re , S::NX , c * y.s );
              else
              {
                add( k , x.re , y.re , c * x.s * y.s );
                if( x.sg * y.sg != 0.0 ) add( k , x.re + 1 , y.re + 1 , -c * x.s * y.s * x.sg * y.sg );
              }
            }
          }
          std::vector<FeatTerm> ft;
          for(const auto& x : terms) if( x.second != 0.0 ) ft.push_back( FeatTerm{ x.second , uint16_t(x.first[1]) , uint16_t(x.first[2]) , uint16_t(x.first[0]) , 0 } );
          spread( ft , F.ft );
          F.ft0.push_back( int( F.ft.size() ) );
          std::vector<PolyTerm> pt;
          double e0 = 0.0;
          for(int u=T.po0[t];u<T.po0[t+1];u++)
          {
            const int64_t f0 = T.pfo[u];
            const int np = int( T.pfo[u+1] - f0 );
            if( np > 3 ) { F.why = "polynomial terms of more than three factors"; return false; }
            if( np == 0 ) { e0 += T.pcoef[u]; continue; }
            auto fac = [&](int f) { return uint16_t( f < np ? T.pfac[f0+f] : kMaxF ); };
            pt.push_back( PolyTerm{ T.pcoef[u] , fac(0) , fac(1) , fac(2) , 0 } );
          }
          if( e0 != 0.0 ) { F.why = "constant polynomial term"; return false; }
          std::stable_sort( pt.begin() , pt.end() , [](const PolyTerm& x, const PolyTerm& y) { return x.a < y.a; } );
          spread( pt , F.pt );
          F.pt0.push_back( int( F.pt.size() ) );
        }
        return true;
      }

      inline bool polymlp_gpu_prepare( const PolymlpTables& T, PolymlpGpuTables& F )
      {
        if( F.built ) return F.shape >= 0;
        F.built = true;
        int s = 0;
#       define POLYMLP_GPU_TRY(...) if( F.shape < 0 && build_shape< Shape<__VA_ARGS__> >( T, F ) ) F.shape = s; ++ s;
        POLYMLP_GPU_SHAPES(POLYMLP_GPU_TRY)
#       undef POLYMLP_GPU_TRY
        return F.shape >= 0;
      }

      template<class S, class LaunchT>
      inline void compute_shape( const PolymlpTables& T, PolymlpGpuTables& F, const BondsView& bv, OutputsView& out, double mem_gb, const LaunchT& pec )
      {
        const int n_central = bv.n_central;
        if( n_central <= 0 ) return;
        const double budget = ( mem_gb > 0 ? mem_gb : 1.0 ) * 1e9 / 8.0;
        const int chunk = std::max( 1 , std::min( n_central , int( std::min( budget / double( S::NX ) , 2.0e9 ) ) ) );
        if( F.X.size() < size_t(chunk) * S::NX ) F.X.resize( size_t(chunk) * S::NX );
        GpuView v;
        v.rc = T.rc; v.beta = F.beta; v.muc = F.muc; v.h2b = F.h2b; v.gk = F.gk.data();
        v.ft = F.ft.data(); v.pt = F.pt.data(); v.ft0 = F.ft0.data(); v.pt0 = F.pt0.data();
        GpuChunk ch;
        ch.order = bv.central_atoms;
        ch.X = F.X.data();
        onika::parallel::BlockParallelForOptions bo;
        bo.max_block_size = kWave;
        for(int c0=0;c0<n_central;c0+=chunk)
        {
          ch.c0 = c0;
          ch.nc = std::min( chunk , n_central - c0 );
          const size_t nblk = ( size_t(ch.nc) + kWave - 1 ) / kWave * S::NLH;
          onika::parallel::block_parallel_for( nblk , GpuBasisFunctor<S>{ v, bv, ch } , pec.op->parallel_execution_context("polymlp_basis") , bo );
          onika::parallel::block_parallel_for( size_t(ch.nc) , GpuReadoutFunctor<S>{ v, bv, ch, out } , pec.op->parallel_execution_context("polymlp_readout") , bo );
          if( out.virial_atom != nullptr )
            onika::parallel::block_parallel_for( size_t(ch.nc) , GpuForcesFunctor<S,true>{ v, bv, ch, out } , pec.op->parallel_execution_context("polymlp_forces") , bo );
          else
            onika::parallel::block_parallel_for( size_t(ch.nc) , GpuForcesFunctor<S,false>{ v, bv, ch, out } , pec.op->parallel_execution_context("polymlp_forces") , bo );
        }
        ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() );
      }

      // forces, per-atom energies and virials added into out (energy_atom, virial_atom: skipped if null)
      template<class LaunchT>
      inline void polymlp_gpu_compute( const PolymlpTables& T, PolymlpGpuTables& F, const BondsView& bv, OutputsView& out, double mem_gb, const LaunchT& pec )
      {
        int s = 0;
#       define POLYMLP_GPU_RUN(...) if( F.shape == s ) compute_shape< Shape<__VA_ARGS__> >( T, F, bv, out, mem_gb, pec ); ++ s;
        POLYMLP_GPU_SHAPES(POLYMLP_GPU_RUN)
#       undef POLYMLP_GPU_RUN
      }
    }
  }
}

namespace onika
{
  namespace parallel
  {
    template<class S> struct BlockParallelForFunctorTraits< exaStamp::mlip_polymlp::polymlp_gpu::GpuBasisFunctor<S> > { static inline constexpr bool CudaCompatible = true; };
    template<class S> struct BlockParallelForFunctorTraits< exaStamp::mlip_polymlp::polymlp_gpu::GpuReadoutFunctor<S> > { static inline constexpr bool CudaCompatible = true; };
    template<class S, bool Vir> struct BlockParallelForFunctorTraits< exaStamp::mlip_polymlp::polymlp_gpu::GpuForcesFunctor<S,Vir> > { static inline constexpr bool CudaCompatible = true; };
  }
}

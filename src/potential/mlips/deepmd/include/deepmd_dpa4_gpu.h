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

// DPA4 (deepmd_dpa4.h) blocks on the GPU: dpa4_compute keeps the geometry, initial features, read-out, fitting, ghost exchanges
// and the geometric chain on the host, and hands the block phases to a DPA4Accel, implemented here with onika kernels:
//   node prep  : xp = pre_mix( norm(x) ), attention keys of every node (thread per node)
//   forward    : dpa4_block_forward, one block of threads per central atom, X[b] -> X[b+1]
//   reverse    : the block forward again, then dpa4_block_vjp: dE/dx node term (dX1), dE/dxp of the atom and its sources
//                (atomics), dE/dK of the sources (atomics), per edge gradients on D, radial features and envelope
//   fold       : dE/dK -> dE/dxp of every node (thread per node); ghosts folded by the driver
//   input      : dE/dxp through the pre mix and norm, plus dX1 -> G[b] (thread per central atom)
// Same formulas and loop orders as the host code; per-atom temporaries in chunk scratch arrays (dpa3_scratch_gb).

#include "deepmd_dpa4.h"
#include "deepmd_dpa3_gpu.h"

#include <exaStamp/mlip_utils/mlip_onika_launch.h>

#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/parallel_for.h>
#include <onika/parallel/block_parallel_for.h>

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace exaStamp
{
  namespace dpa4_gpu
  {
    using onika::memory::CudaMMVector;

    static constexpr int MAXL = 8;   // SO(2) layers per focus stream

    // ------------------------------------------------------------------ device view of the model (offsets in one weight array)

    struct NRms { size_t s = 0; double eps = 0.0; int on = 0; };
    struct NEq { size_t s = 0, b = 0, bw = 0; double eps = 0.0; int on = 0; };

    struct FocV
    {
      size_t lin0[MAXL] = {}, linm[MAXL] = {}, gate[MAXL] = {};
      NRms qk, gn, cn;
      size_t q = 0, k = 0, lw = 0, gw = 0, cw = 0, ggate = 0, gres = 0;
      double log_null = 0.0;
    };

    struct BlkV
    {
      size_t pre_mix = 0, post_mix = 0, rproj = 0, mixw = 0, mixb = 0, gexp = 0, gcon = 0, flin1 = 0, flin2 = 0, fl = 0, fr = 0, fo = 0, fgate = 0;
      NEq pre, post, ffn;
      int compete = 0, nl = 0;
    };

    struct D4View
    {
      const double* W = nullptr;
      const int* I = nullptr;
      const BlkV* blk = nullptr;
      const FocV* foc = nullptr;
      int C = 0, D = 0, Dm = 0, L = 0, K = 0, Ch = 0, Ce = 0, F = 1, Wd = 0, Ng = 0, nk = 0, lmax = 0, nrot = 0, nmix = 0, nDq = 0;
      double tau = 1.0, ls = 0.0;
      size_t T = 0, Fg = 0, rescale = 0, te = 0;                                  // in W
      int rot_r = 0, rot_d = 0, rot_o = 0, mix_r = 0, mix_s = 0, mix_c = 0, deg_m = 0, deg = 0, sign_g = 0;   // in I
      int rot_dp = 0, rot_dt = 0;                                                 // in I: rotation entries of each D column, [D + 1] offsets, entries in order
    };

    struct D4Model
    {
      CudaMMVector<double> W;
      CudaMMVector<int> I;
      CudaMMVector<BlkV> blk;
      CudaMMVector<FocV> foc;
      D4View v;
      bool ok = true;     // false: a shape the kernels do not take (more than MAXL SO(2) layers)

      void build( const DPA4Model& M )
      {
        std::vector<double> w;
        std::vector<int> ii;
        auto put = [&]( const std::vector<double>& a ) { const size_t o = w.size(); w.insert( w.end(), a.begin(), a.end() ); return o; };
        auto puti = [&]( const std::vector<int>& a ) { const int o = int( ii.size() ); ii.insert( ii.end(), a.begin(), a.end() ); return o; };
        auto rms = [&]( const DPA4Rms& N ) { NRms r; r.on = N.scale.empty() ? 0 : 1; r.s = put( N.scale ); r.eps = N.eps; return r; };
        auto eq = [&]( const DPA4EqRms& N ) { NEq r; r.on = N.scale.empty() ? 0 : 1; r.s = put( N.scale ); r.b = put( N.bias ); r.bw = put( N.bw ); r.eps = N.eps; return r; };
        v = D4View{};
        v.C = M.C; v.D = M.D; v.Dm = M.Dm; v.L = M.L; v.K = M.K; v.Ch = M.Ch; v.Ce = M.Ce; v.F = M.F_n; v.Wd = M.W; v.Ng = M.Ng; v.nk = M.nk;
        v.lmax = M.lmax; v.nrot = int( M.rot_r.size() ); v.nmix = int( M.mix_r.size() ); v.nDq = M.nDq; v.tau = M.focus_tau; v.ls = M.focus_ls;
        v.T = put( M.T ); v.Fg = put( M.F ); v.rescale = put( M.rescale ); v.te = put( M.te );
        v.rot_r = puti( M.rot_r ); v.rot_d = puti( M.rot_d ); v.rot_o = puti( M.rot_o );
        v.mix_r = puti( M.mix_r ); v.mix_s = puti( M.mix_s ); v.mix_c = puti( M.mix_c );
        v.deg_m = puti( M.deg_m ); v.deg = puti( M.deg ); v.sign_g = puti( M.sign_g );
        {
          std::vector<int> dp( M.D + 1, 0 ), dt;
          for(int d = 0; d < M.D; d++)
          {
            for(int t = 0; t < v.nrot; t++) if( M.rot_d[t] == d ) dt.push_back( t );
            dp[d+1] = int( dt.size() );
          }
          v.rot_dp = puti( dp ); v.rot_dt = puti( dt );
        }
        std::vector<BlkV> bl;
        std::vector<FocV> fo;
        ok = true;
        for(const auto& P : M.blocks)
        {
          BlkV b;
          b.pre_mix = put( P.pre_mix ); b.post_mix = put( P.post_mix ); b.rproj = put( P.rproj ); b.mixw = put( P.mixw ); b.mixb = put( P.mixb );
          b.gexp = put( P.gexp ); b.gcon = put( P.gcon ); b.flin1 = put( P.flin1 ); b.flin2 = put( P.flin2 );
          b.fl = put( P.fl ); b.fr = put( P.fr ); b.fo = put( P.fo ); b.fgate = put( P.fgate );
          b.pre = eq( P.pre_norm ); b.post = eq( P.post_norm ); b.ffn = eq( P.ffn_norm );
          b.compete = P.compete ? 1 : 0;
          b.nl = int( P.foc[0].lin0.size() );
          if( b.nl > MAXL ) ok = false;
          bl.push_back( b );
          for(const auto& Pf : P.foc)
          {
            FocV f;
            for(int k = 0; k < b.nl && k < MAXL; k++)
            {
              f.lin0[k] = put( Pf.lin0[k] );
              f.linm[k] = k < int( Pf.linm.size() ) ? put( Pf.linm[k] ) : w.size();
              f.gate[k] = k < int( Pf.gate.size() ) ? put( Pf.gate[k] ) : w.size();
            }
            f.qk = rms( Pf.qk_norm ); f.gn = rms( Pf.gate_norm ); f.cn = rms( Pf.comp_norm );
            f.q = put( Pf.q ); f.k = put( Pf.k ); f.lw = put( Pf.logit_w ); f.gw = put( Pf.gate_w ); f.cw = put( Pf.comp_w );
            f.ggate = put( Pf.ggate ); f.gres = put( Pf.gres ); f.log_null = Pf.log_null;
            fo.push_back( f );
          }
        }
        w.push_back( 0.0 ); ii.push_back( 0 );
        W.assign( w.begin(), w.end() ); I.assign( ii.begin(), ii.end() );
        blk.assign( bl.begin(), bl.end() ); foc.assign( fo.begin(), fo.end() );
        v.W = W.data(); v.I = I.data(); v.blk = blk.data(); v.foc = foc.data();
      }
    };

    // ------------------------------------------------------------------ per-atom scratch layout (doubles, n = most kept neighbors)

    struct Lay
    {
      // forward, edges
      size_t rad0 = 0, Rd = 0, X0 = 0, XW = 0, kern = 0, af = 0, alf = 0, XW0 = 0, XLa = 0, XLb = 0, Ylast = 0, ex = 0;
      // forward, per focus stream (base foc + f fst)
      size_t foc = 0, fst = 0, fY = 0, fGG = 0, fSd = 0, fXLf = 0, falpha = 0, fxp = 0, fq0 = 0, fsum = 0, fgl = 0, fgr = 0, fcin = 0, fzg = 0, fpair = 0, fg = 0;
      // forward, atom
      size_t out = 0, h = 0, vv = 0, res = 0, tmp2 = 0, outw = 0, mixed = 0, wn1 = 0, x1 = 0, wn2 = 0, y = 0, wedge = 0, tmp3 = 0, ffp = 0;
      size_t fc = 0, fco = 0, ffl = 0, ffr = 0, tmp4 = 0, fv = 0, ffz = 0, l0 = 0, x2 = 0, sc = 0;
      // reverse
      size_t dX = 0, dz = 0, dY = 0, dG = 0, dXW = 0, Grw = 0, dAf = 0, dX0 = 0, dalpha = 0;
      size_t dxp = 0, dc = 0, dco = 0, dR = 0, dp = 0, dGa = 0, dGb = 0, dA = 0, dB = 0, dleft = 0, dright = 0, dh = 0, dpv = 0, tv = 0;
      size_t dY1 = 0, dX2 = 0, dYp = 0, doutw = 0, dout = 0, dres = 0, dxf = 0, ddso = 0, tq = 0;
      size_t stride = 0;
    };

    inline Lay make_layout( const D4View& v, int nl_max, int n )
    {
      Lay y;
      size_t cur = 0;
      auto take = [&]( size_t& o, size_t sz ) { o = cur; cur += sz + 1; };
      const size_t C = v.C, D = v.D, Dm = v.Dm, L = v.L, K = v.K, Ch = v.Ch, Ce = v.Ce, F = v.F, Wd = v.Wd, Ng = v.Ng, nk = v.nk;
      const size_t DC = D * C, DmC = Dm * C, DW = D * Wd, DmW = Dm * Wd, nmm = size_t( v.lmax ) * C, DK = D * K, C3 = K * C, DC3 = D * C3, DCe = D * Ce;
      const size_t N = size_t( n ), nlm = size_t( std::max( nl_max - 1, 0 ) ), CC = std::max( C, Ch ), BIG = std::max( { DCe, DC3, DK * CC } );
      take( y.rad0, N * L * C ); take( y.Rd, F > 1 ? N * L * Wd : 0 ); take( y.X0, N * DmW ); take( y.XW, N * DmW ); take( y.kern, N * nk );
      take( y.af, N * F ); take( y.alf, N * F ); take( y.XW0, N * Wd ); take( y.XLa, N * DmC ); take( y.XLb, N * DmC ); take( y.Ylast, N * DmC );
      take( y.ex, N );
      // focus streams: offsets relative to the stream base
      {
        const size_t c0 = cur;
        cur = 0;
        take( y.fY, nlm * N * DmC ); take( y.fGG, nlm * N * nmm ); take( y.fSd, nlm * N * C ); take( y.fXLf, N * DmC ); take( y.falpha, N );
        take( y.fxp, DC ); take( y.fq0, C ); take( y.fsum, DC ); take( y.fgl, Ng * C ); take( y.fgr, Ng * C ); take( y.fcin, DC3 );
        take( y.fzg, C ); take( y.fpair, 2 * C ); take( y.fg, 1 );
        y.fst = cur;
        y.foc = c0;
        cur = c0 + F * y.fst;
      }
      take( y.out, DC ); take( y.h, 2 * DC3 ); take( y.vv, DC3 ); take( y.res, DC ); take( y.tmp2, Ng * CC ); take( y.outw, DW );
      take( y.mixed, DC ); take( y.wn1, C + 1 ); take( y.x1, DC ); take( y.wn2, C + 1 ); take( y.y, DC ); take( y.wedge, 2 * DCe );
      take( y.tmp3, 2 * DCe ); take( y.ffp, 2 * Ch ); take( y.fc, DCe ); take( y.fco, DCe ); take( y.ffl, Ng * Ch ); take( y.ffr, Ng * Ch );
      take( y.tmp4, Ng * Ch ); take( y.fv, DCe ); take( y.ffz, Ch ); take( y.l0, C ); take( y.x2, DC ); take( y.sc, 8 );
      take( y.dX, N * DmC ); take( y.dz, N * DmC ); take( y.dY, N * DmC ); take( y.dG, N * std::max( { nmm, nk, size_t(1) } ) );
      take( y.dXW, N * DmW ); take( y.Grw, N * L * Wd ); take( y.dAf, N * F ); take( y.dX0, N * DmW ); take( y.dalpha, N );
      take( y.dxp, DW ); take( y.dc, BIG ); take( y.dco, BIG ); take( y.dR, BIG ); take( y.dp, Ng * CC ); take( y.dGa, Ng * CC ); take( y.dGb, Ng * CC );
      take( y.dA, BIG ); take( y.dB, BIG ); take( y.dleft, DCe ); take( y.dright, DCe ); take( y.dh, 2 * DCe ); take( y.dpv, 2 * CC ); take( y.tv, CC );
      take( y.dY1, DC ); take( y.dX2, DC ); take( y.dYp, DC ); take( y.doutw, DW ); take( y.dout, DC ); take( y.dres, DC ); take( y.dxf, DC );
      take( y.ddso, C ); take( y.tq, C );
      y.stride = cur;
      return y;
    }

    // ------------------------------------------------------------------ device helpers
    // block forms: the threads of the block share the outputs (index from t0 by steps ts), no barrier inside

    ONIKA_HOST_DEVICE_FUNC inline double sig( double z ) { return 1.0 / ( 1.0 + exp( -z ) ); }

    // C[M][N] = beta C + alpha op(A) op(B), row major (dpa3_gemm)
    ONIKA_HOST_DEVICE_FUNC inline void bgemm( bool ta, bool tb, int M, int N, int K, double alpha, const double* A, int lda, const double* B, int ldb,
                                              double beta, double* Cm, int ldc )
    {
      const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
      for(int x = tid; x < M * N; x += Bs)
      {
        const int i = x / N, j = x % N;
        double s = 0.0;
        for(int k = 0; k < K; k++) s += ( ta ? A[ size_t(k) * lda + i ] : A[ size_t(i) * lda + k ] ) * ( tb ? B[ size_t(j) * ldb + k ] : B[ size_t(k) * ldb + j ] );
        double* c = Cm + size_t(i) * ldc + j;
        *c = ( beta == 0.0 ? 0.0 : beta * *c ) + alpha * s;
      }
    }

    // x[D][Cin] -> y[D][Cout], weights [L][Cin][Cout] (dpa4_so3)
    ONIKA_HOST_DEVICE_FUNC inline double so3_at( const D4View& v, const double* Wm, int Cin, int Cout, const double* x, int d, int o )
    {
      const double* w = Wm + size_t( v.I[ v.deg + d ] ) * Cin * Cout + o;
      const double* xd = x + size_t(d) * Cin;
      double s = 0.0;
      for(int c = 0; c < Cin; c++) s += xd[c] * w[ size_t(c) * Cout ];
      return s;
    }
    // dx[D][Cin] from dy[D][Cout] (dpa4_so3_t)
    ONIKA_HOST_DEVICE_FUNC inline double so3t_at( const D4View& v, const double* Wm, int Cin, int Cout, const double* dy, int d, int c )
    {
      const double* w = Wm + ( size_t( v.I[ v.deg + d ] ) * Cin + c ) * Cout;
      const double* dd = dy + size_t(d) * Cout;
      double s = 0.0;
      for(int o = 0; o < Cout; o++) s += dd[o] * w[o];
      return s;
    }
    ONIKA_HOST_DEVICE_FUNC inline void so3( const D4View& v, const double* Wm, int Cin, int Cout, const double* x, double* y, int t0, int ts )
    {
      for(int t = t0; t < v.D * Cout; t += ts) y[t] = so3_at( v, Wm, Cin, Cout, x, t / Cout, t % Cout );
    }
    ONIKA_HOST_DEVICE_FUNC inline void so3t( const D4View& v, const double* Wm, int Cin, int Cout, const double* dy, double* dx, int t0, int ts )
    {
      for(int t = t0; t < v.D * Cin; t += ts) dx[t] = so3t_at( v, Wm, Cin, Cout, dy, t / Cin, t % Cin );
    }

    // rms norm (dpa4_rms): 1 / sqrt( mean(x^2) + eps ), 0 when off (identity)
    ONIKA_HOST_DEVICE_FUNC inline double rms_inv( const NRms& N, int C, const double* x )
    {
      if( !N.on ) return 0.0;
      double s = 0.0;
      for(int c = 0; c < C; c++) s += x[c] * x[c];
      return 1.0 / sqrt( s / C + N.eps );
    }
    ONIKA_HOST_DEVICE_FUNC inline double rms_at( const double* W, const NRms& N, double inv, const double* x, int c ) { return N.on ? x[c] * inv * W[ N.s + c ] : x[c]; }
    // dx[c] += (rms^T dy)[c], dy[c] = a w[c] (w null: dy given)
    ONIKA_HOST_DEVICE_FUNC inline void rms_t( const double* W, const NRms& N, int C, const double* x, const double* dy, double a, const double* w, double* dx, int t0, int ts )
    {
      auto g = [&]( int c ) { return w != nullptr ? a * w[c] : dy[c]; };
      if( !N.on ) { for(int c = t0; c < C; c += ts) dx[c] += g(c); return; }
      const double* sc = W + N.s;
      double s = 0.0, t = 0.0;
      for(int c = 0; c < C; c++) { s += x[c] * x[c]; t += g(c) * x[c] * sc[c]; }
      const double inv = 1.0 / sqrt( s / C + N.eps );
      const double f = t * inv * inv * inv / C;
      for(int c = t0; c < C; c += ts) dx[c] += g(c) * inv * sc[c] - f * x[c];
    }

    // equivariant norm (dpa4_eqrms): y[D][C]; w[C] centered row 0, w[C] = inv
    ONIKA_HOST_DEVICE_FUNC inline void eqrms( const D4View& v, const NEq& N, const double* x, double* y, double* w, int t0, int ts )
    {
      const int C = v.C, D = v.D;
      if( !N.on ) { for(int t = t0; t < D * C; t += ts) y[t] = x[t]; return; }
      const double* W = v.W;
      double mu = 0.0;
      for(int c = 0; c < C; c++) mu += x[c];
      mu /= C;
      double mv = 0.0;
      for(int c = 0; c < C; c++) { const double a = x[c] - mu; mv += a * a * W[N.bw]; }
      for(int d = 1; d < D; d++)
      {
        const double* xd = x + size_t(d) * C;
        double s = 0.0;
        for(int c = 0; c < C; c++) s += xd[c] * xd[c];
        mv += s * W[ N.bw + d ];
      }
      const double inv = 1.0 / sqrt( mv + N.eps );
      for(int t = t0; t < D * C; t += ts)
      {
        const int d = t / C, c = t % C;
        if( d == 0 ) { const double a = x[c] - mu; w[c] = a; y[c] = a * inv * W[ N.s + c ] + W[ N.b + c ]; }
        else y[t] = x[t] * inv * W[ N.s + size_t( v.I[ v.deg + d ] ) * C + c ];
      }
      if( t0 == 0 ) w[C] = inv;
    }
    // dx += eqrms^T dy (dpa4_eqrms_t), w from eqrms
    ONIKA_HOST_DEVICE_FUNC inline void eqrms_t( const D4View& v, const NEq& N, const double* x, const double* w, const double* dy, double* dx, int t0, int ts )
    {
      const int C = v.C, D = v.D;
      if( !N.on ) { for(int t = t0; t < D * C; t += ts) dx[t] += dy[t]; return; }
      const double* W = v.W;
      const double inv = w[C];
      double S = 0.0;
      for(int c = 0; c < C; c++) S += dy[c] * W[ N.s + c ] * w[c];
      for(int d = 1; d < D; d++)
      {
        const double* xd = x + size_t(d) * C;
        const double* dd = dy + size_t(d) * C;
        const double* sc = W + N.s + size_t( v.I[ v.deg + d ] ) * C;
        double s = 0.0;
        for(int c = 0; c < C; c++) s += dd[c] * sc[c] * xd[c];
        S += s;
      }
      const double f = S * inv * inv * inv;
      double mean = 0.0;
      for(int c = 0; c < C; c++) mean += dy[c] * W[ N.s + c ] * inv - f * W[N.bw] * w[c];
      mean /= C;
      for(int t = t0; t < D * C; t += ts)
      {
        const int d = t / C, c = t % C;
        if( d == 0 ) dx[c] += dy[c] * W[ N.s + c ] * inv - f * W[N.bw] * w[c] - mean;
        else dx[t] += dy[t] * W[ N.s + size_t( v.I[ v.deg + d ] ) * C + c ] * inv - f * W[ N.bw + d ] * x[t];
      }
    }

    // scalar path of the grid nets (dpa4_scalar): v = c gate(pair), v[0] += SwiGLU(pair)
    ONIKA_HOST_DEVICE_FUNC inline void scalar_fwd( const double* Gw, int Cf, int rows, const double* c, const double* pair, double* vo, double* zg )
    {
      const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
      for(int k = tid; k < Cf; k += Bs)
      {
        double s = 0.0;
        for(int a = 0; a < 2 * Cf; a++) s += pair[a] * Gw[ size_t(a) * Cf + k ];
        zg[k] = sig( s );
      }
      ONIKA_CU_BLOCK_SYNC();
      for(int x = tid; x < rows * Cf; x += Bs)
      {
        const int k = x % Cf;
        double r = c[x] * zg[k];
        if( x < Cf ) r += pair[k] * sig( pair[k] ) * pair[Cf + k];
        vo[x] = r;
      }
      ONIKA_CU_BLOCK_SYNC();
    }
    // dpa4_scalar_t: dc[rows][Cf], dpair[2 Cf]
    ONIKA_HOST_DEVICE_FUNC inline void scalar_bwd( const double* Gw, int Cf, int rows, const double* c, const double* pair, const double* zg, const double* dv,
                                                   double* dc, double* dpair, double* tmp )
    {
      const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
      for(int x = tid; x < rows * Cf; x += Bs) dc[x] = dv[x] * zg[ x % Cf ];
      for(int k = tid; k < Cf; k += Bs)
      {
        double s = 0.0;
        for(int r = 0; r < rows; r++) s += dv[ size_t(r) * Cf + k ] * c[ size_t(r) * Cf + k ];
        tmp[k] = s * zg[k] * ( 1.0 - zg[k] );
      }
      ONIKA_CU_BLOCK_SYNC();
      for(int a = tid; a < 2 * Cf; a += Bs)
      {
        double s = 0.0;
        for(int k = 0; k < Cf; k++) s += tmp[k] * Gw[ size_t(a) * Cf + k ];
        if( a < Cf ) { const double sg = sig( pair[a] ); s += dv[a] * ( sg + pair[a] * sg * ( 1.0 - sg ) ) * pair[Cf + a]; }
        else { const int k = a - Cf; s += dv[k] * pair[k] * sig( pair[k] ); }
        dpair[a] = s;
      }
      ONIKA_CU_BLOCK_SYNC();
    }

    // ------------------------------------------------------------------ the arrays of one evaluation

    struct D4Ctx
    {
      D4View v;
      Lay y;
      double* arena = nullptr;
      const int* ilist = nullptr;
      const int* type = nullptr;
      const int64_t* offset = nullptr;
      const int* nbh = nullptr;
      const int* ecount = nullptr;
      const double* rf = nullptr;
      const double* Dq = nullptr;
      const double* envv = nullptr;
      const double* Xp = nullptr;
      const double* Kn = nullptr;
      double* GD = nullptr;
      double* Grf = nullptr;
      double* Genv = nullptr;
      double* GXp = nullptr;
      double* GKn = nullptr;
    };

    // ------------------------------------------------------------------ dpa4_block_forward, block of threads of atom i

    ONIKA_HOST_DEVICE_FUNC inline void block_forward( const D4Ctx& cx, int b, double* P, int i, const double* x, double* x2 )
    {
      const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
      const D4View& v = cx.v;
      const Lay& Y = cx.y;
      const BlkV& B = v.blk[b];
      const double* Wt = v.W;
      const int* I = v.I;
      const int C = v.C, D = v.D, Dm = v.Dm, L = v.L, K = v.K, Ch = v.Ch, Ce = v.Ce, F = v.F, Wd = v.Wd, Ng = v.Ng, nk = v.nk, nl = B.nl;
      const int nrot = v.nrot, nDq = v.nDq;
      const int DK = D * K, DC = D * C, DmC = Dm * C, DW = D * Wd, DmW = Dm * Wd, nm0 = L * C, nmm = v.lmax * C, C3 = K * C, DC3 = D * C3, DCe = D * Ce;
      const int64_t e0 = cx.offset[i];
      const int n = cx.ecount[i];
      const int* nb = cx.nbh + e0;
      const double* xp = cx.Xp + size_t(i) * DW;
      double* rad0 = P + Y.rad0;
      double* Rd = F > 1 ? P + Y.Rd : rad0;
      double* X0 = P + Y.X0;
      double* XW = P + Y.XW;
      double* sc = P + Y.sc;

      // radial features of the edges, types fused; projected on the hidden width when there are several focus streams
      {
        const double* tei = Wt + v.te + size_t( cx.type[i] ) * C;
        for(int x = tid; x < n * L * C; x += Bs)
        {
          const int e = x / ( L * C ), cc = x % C;
          rad0[x] = cx.rf[ size_t(e0) * L * C + x ] + tei[cc] + Wt[ v.te + size_t( cx.type[ nb[e] ] ) * C + cc ];
        }
      }
      ONIKA_CU_BLOCK_SYNC();
      if( F > 1 ) bgemm( false, false, n * L, Wd, C, 1.0, rad0, C, Wt + B.rproj, Wd, 0.0, Rd, Wd );
      // rotate the source features to the edge frame
      for(int x = tid; x < n * Wd; x += Bs)
      {
        const int e = x / Wd, cc = x % Wd;
        const double* xs = cx.Xp + size_t( nb[e] ) * DW;
        const double* Dq = cx.Dq + size_t( e0 + e ) * nDq;
        double* xl = X0 + size_t(e) * DmW;
        for(int r = 0; r < Dm; r++) xl[ size_t(r) * Wd + cc ] = 0.0;
        for(int t = 0; t < nrot; t++) xl[ size_t( I[ v.rot_r + t ] ) * Wd + cc ] += Dq[ I[ v.rot_o + t ] ] * xs[ size_t( I[ v.rot_d + t ] ) * Wd + cc ];
      }
      ONIKA_CU_BLOCK_SYNC();
      // radial mixer
      if( nk > 0 )
      {
        double* kern = P + Y.kern;
        bgemm( false, false, n, nk, L * Wd, 1.0, Rd, L * Wd, Wt + B.mixw, nk, 0.0, kern, nk );
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < n * Wd; x += Bs)
        {
          const int e = x / Wd, cc = x % Wd;
          const double* k = kern + size_t(e) * nk;
          const double* x0 = X0 + size_t(e) * DmW;
          double* xo = XW + size_t(e) * DmW;
          const double mb = Wt[ B.mixb + cc ];
          for(int r = 0; r < Dm; r++) xo[ size_t(r) * Wd + cc ] = 0.0;
          for(int t = 0; t < v.nmix; t++)
            xo[ size_t( I[ v.mix_r + t ] ) * Wd + cc ] += k[ I[ v.mix_c + t ] ] * x0[ size_t( I[ v.mix_s + t ] ) * Wd + cc ] * mb;
        }
      }
      else
      {
        for(int x = tid; x < n * DmW; x += Bs)
        {
          const int e = x / DmW, r = ( x % DmW ) / Wd, cc = x % Wd;
          XW[x] = X0[x] * Rd[ size_t(e) * L * Wd + size_t( I[ v.deg_m + r ] ) * Wd + cc ];
        }
      }
      ONIKA_CU_BLOCK_SYNC();
      // cross-focus competition on the scalar row after the mixer
      double* af = P + Y.af;
      double* alf = P + Y.alf;
      if( F > 1 && B.compete )
      {
        double* XW0 = P + Y.XW0;
        for(int e = tid; e < n; e += Bs)
        {
          const double* x0 = XW + size_t(e) * DmW;
          for(int c = 0; c < Wd; c++) XW0[ size_t(e) * Wd + c ] = x0[c];
          double* a = af + size_t(e) * F;
          double* al = alf + size_t(e) * F;
          double mx = 0.0;
          for(int f = 0; f < F; f++)
          {
            const FocV& Pf = v.foc[ size_t(b) * F + f ];
            const double* xf = x0 + size_t(f) * C;
            const double inv = rms_inv( Pf.cn, C, xf );
            double t = 0.0;
            for(int c = 0; c < C; c++) t += rms_at( Wt, Pf.cn, inv, xf, c ) * Wt[ Pf.cw + c ];
            a[f] = t / v.tau;
            mx = f == 0 ? a[f] : ( a[f] > mx ? a[f] : mx );
          }
          double den = 0.0;
          for(int f = 0; f < F; f++) { a[f] = exp( a[f] - mx ); den += a[f]; }
          for(int f = 0; f < F; f++) { a[f] /= den; al[f] = a[f] * ( 1.0 - v.ls ) + v.ls / F; }
        }
      }
      else for(int x = tid; x < n * F; x += Bs) alf[x] = 1.0;

      double* XLa = P + Y.XLa;
      double* XLb = P + Y.XLb;
      double* out = P + Y.out;
      double* outw = P + Y.outw;
      double* ex = P + Y.ex;
      for(int f = 0; f < F; f++)
      {
        const FocV& Pf = v.foc[ size_t(b) * F + f ];
        double* T = P + Y.foc + size_t(f) * Y.fst;
        double* fxp = T + Y.fxp;
        double* XLf = T + Y.fXLf;
        double* alpha = T + Y.falpha;
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < DC; x += Bs) fxp[x] = xp[ size_t( x / C ) * Wd + size_t(f) * C + x % C ];
        for(int x = tid; x < n * DmC; x += Bs)
        {
          const int e = x / DmC, r = ( x % DmC ) / C, cc = x % C;
          XLa[x] = XW[ size_t(e) * DmW + size_t(r) * Wd + size_t(f) * C + cc ];
        }
        ONIKA_CU_BLOCK_SYNC();
        // SO(2) layers
        double* xk = XLa;
        for(int k = 0; k < nl; k++)
        {
          double* y = k < nl - 1 ? T + Y.fY + size_t(k) * n * DmC : P + Y.Ylast;
          double* xo = k == nl - 1 ? XLf : ( xk == XLa ? XLb : XLa );
          const double* w0 = Wt + Pf.lin0[k];
          const double* wm = Wt + Pf.linm[k];
          for(int x = tid; x < n * DmC; x += Bs)
          {
            const int e = x / DmC, col = x % DmC;
            const double* xe = xk + size_t(e) * DmC;
            double s = 0.0;
            if( col < nm0 ) { for(int a = 0; a < nm0; a++) s += xe[a] * w0[ size_t(a) * nm0 + col ]; }
            else if( col < nm0 + nmm )
            {
              const int o = col - nm0;
              double s2 = 0.0;
              for(int a = 0; a < nmm; a++) s += xe[nm0 + a] * wm[ size_t(a) * 2 * nmm + o ];
              for(int a = 0; a < nmm; a++) s2 += xe[nm0 + nmm + a] * wm[ size_t(a) * 2 * nmm + nmm + o ];
              s -= s2;
            }
            else
            {
              const int o = col - nm0 - nmm;
              double s2 = 0.0;
              for(int a = 0; a < nmm; a++) s += xe[nm0 + a] * wm[ size_t(a) * 2 * nmm + nmm + o ];
              for(int a = 0; a < nmm; a++) s2 += xe[nm0 + nmm + a] * wm[ size_t(a) * 2 * nmm + o ];
              s += s2;
            }
            y[x] = s;
          }
          ONIKA_CU_BLOCK_SYNC();
          if( k < nl - 1 )
          {
            double* GG = T + Y.fGG + size_t(k) * n * nmm;
            double* Sd = T + Y.fSd + size_t(k) * n * C;
            const double* gw = Wt + Pf.gate[k];
            for(int x = tid; x < n * nmm; x += Bs)
            {
              const int e = x / nmm, o = x % nmm;
              const double* ye = y + size_t(e) * DmC;
              double s = 0.0;
              for(int c = 0; c < C; c++) s += ye[c] * gw[ size_t(c) * nmm + o ];
              GG[x] = sig( s );
            }
            ONIKA_CU_BLOCK_SYNC();
            for(int x = tid; x < n * DmC; x += Bs)
            {
              const int e = x / DmC, r = ( x % DmC ) / C, cc = x % C;
              if( r == 0 )
              {
                const double s = sig( y[x] );
                xo[x] = xk[x] + y[x] * s;
                Sd[ size_t(e) * C + cc ] = s + y[x] * s * ( 1.0 - s );
              }
              else xo[x] = xk[x] + y[x] * GG[ size_t(e) * nmm + size_t( I[ v.sign_g + r ] ) * C + cc ];
            }
          }
          else for(int x = tid; x < n * DmC; x += Bs) xo[x] = xk[x] + y[x];
          ONIKA_CU_BLOCK_SYNC();
          xk = xo;
        }
        // attention
        double* q0 = T + Y.fq0;
        double* l0 = P + Y.l0;
        {
          const double inv = rms_inv( Pf.qk, C, fxp );
          for(int c = tid; c < C; c += Bs) l0[c] = rms_at( Wt, Pf.qk, inv, fxp, c );
        }
        ONIKA_CU_BLOCK_SYNC();
        for(int c = tid; c < C; c += Bs)
        {
          double s = 0.0;
          for(int a = 0; a < C; a++) s += l0[a] * Wt[ Pf.q + size_t(a) * C + c ];
          q0[c] = s;
        }
        ONIKA_CU_BLOCK_SYNC();
        const double ish = 1.0 / sqrt( double(C) );
        for(int e = tid; e < n; e += Bs)
        {
          const double* kj = cx.Kn + size_t( nb[e] ) * Wd + size_t(f) * C;
          const double* r0 = Rd + size_t(e) * L * Wd + size_t(f) * C;
          double s = 0.0, bb = 0.0;
          for(int c = 0; c < C; c++) { s += q0[c] * kj[c]; bb += r0[c] * Wt[ Pf.lw + c ]; }
          ex[e] = s * ish + bb + 2.0 * log( cx.envv[e0 + e] );
        }
        ONIKA_CU_BLOCK_SYNC();
        if( tid == 0 )
        {
          double mx = Pf.log_null;
          for(int e = 0; e < n; e++) mx = ex[e] > mx ? ex[e] : mx;
          double den = exp( Pf.log_null - mx );
          for(int e = 0; e < n; e++) { ex[e] = exp( ex[e] - mx ); den += ex[e]; }
          sc[0] = den;
          // output gate
          const double inv = rms_inv( Pf.gn, C, fxp );
          double z = 0.0;
          for(int c = 0; c < C; c++) z += rms_at( Wt, Pf.gn, inv, fxp, c ) * Wt[ Pf.gw + c ];
          T[Y.fg] = sig( z );
        }
        ONIKA_CU_BLOCK_SYNC();
        for(int e = tid; e < n; e += Bs) alpha[e] = ex[e] / sc[0];
        ONIKA_CU_BLOCK_SYNC();
        // rotate back with the competition and attention weights: sum_e alpha_e msg_e
        double* sum = T + Y.fsum;
        const double g = T[Y.fg];
        for(int x = tid; x < DC; x += Bs)
        {
          const int d = x / C, cc = x % C;
          const double rs = Wt[ v.rescale + d ];
          double s = 0.0;
          for(int e = 0; e < n; e++)
          {
            const double* Dq = cx.Dq + size_t( e0 + e ) * nDq;
            const double* xl = XLf + size_t(e) * DmC;
            const double al = alf[ size_t(e) * F + f ] * alpha[e];
            for(int u = I[ v.rot_dp + d ]; u < I[ v.rot_dp + d + 1 ]; u++)
            {
              const int t = I[ v.rot_dt + u ];
              s += Dq[ I[ v.rot_o + t ] ] * rs * al * xl[ size_t( I[ v.rot_r + t ] ) * C + cc ];
            }
          }
          sum[x] = s;
          out[x] = s * g;
        }
        ONIKA_CU_BLOCK_SYNC();
        // message-node grid product
        double* h = P + Y.h;
        double* gl = T + Y.fgl;
        double* gr = T + Y.fgr;
        double* cin = T + Y.fcin;
        double* pair = T + Y.fpair;
        double* tmp2 = P + Y.tmp2;
        so3( v, Wt + B.gexp, C, C3, out, h, tid, Bs );
        so3( v, Wt + B.gexp, C, C3, fxp, h + DC3, tid, Bs );
        for(int c = tid; c < C; c += Bs) { pair[c] = out[c]; pair[C + c] = fxp[c]; }
        ONIKA_CU_BLOCK_SYNC();
        bgemm( false, false, Ng, C, DK, 1.0, Wt + v.T, DK, h, C, 0.0, gl, C );
        bgemm( false, false, Ng, C, DK, 1.0, Wt + v.T, DK, h + DC3, C, 0.0, gr, C );
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < Ng * C; x += Bs) tmp2[x] = gl[x] * gr[x];
        ONIKA_CU_BLOCK_SYNC();
        bgemm( false, false, DK, C, Ng, 1.0, Wt + v.Fg, Ng, tmp2, C, 0.0, cin, C );
        ONIKA_CU_BLOCK_SYNC();
        double* vv = P + Y.vv;
        double* res = P + Y.res;
        scalar_fwd( Wt + Pf.ggate, C, DK, cin, pair, vv, T + Y.fzg );
        so3( v, Wt + B.gcon, C3, C, vv, res, tid, Bs );
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < DC; x += Bs) outw[ size_t( x / C ) * Wd + size_t(f) * C + x % C ] = out[x] + res[x] * Wt[ Pf.gres + x % C ];
      }
      ONIKA_CU_BLOCK_SYNC();
      // final mix, norm, residual
      double* mixed = P + Y.mixed;
      double* yv = P + Y.y;
      double* x1 = P + Y.x1;
      so3( v, Wt + B.post_mix, Wd, C, outw, mixed, tid, Bs );
      ONIKA_CU_BLOCK_SYNC();
      eqrms( v, B.post, mixed, yv, P + Y.wn1, tid, Bs );
      ONIKA_CU_BLOCK_SYNC();
      for(int t = tid; t < DC; t += Bs) x1[t] = x[t] + yv[t];
      ONIKA_CU_BLOCK_SYNC();
      // FFN
      eqrms( v, B.ffn, x1, yv, P + Y.wn2, tid, Bs );
      ONIKA_CU_BLOCK_SYNC();
      double* wedge = P + Y.wedge;
      double* tmp3 = P + Y.tmp3;
      double* fpair = P + Y.ffp;
      double* fc = P + Y.fc;
      double* fco = P + Y.fco;
      double* fgl = P + Y.ffl;
      double* fgr = P + Y.ffr;
      double* tmp4 = P + Y.tmp4;
      so3( v, Wt + B.flin1, C, 2 * Ce, yv, wedge, tid, Bs );
      ONIKA_CU_BLOCK_SYNC();
      for(int x = tid; x < DCe; x += Bs)
      {
        const int d = x / Ce, t = x % Ce;
        tmp3[x] = wedge[ size_t(d) * 2 * Ce + t ];
        tmp3[DCe + x] = wedge[ size_t(d) * 2 * Ce + Ce + t ];
      }
      for(int c = tid; c < Ch; c += Bs) { fpair[c] = wedge[c]; fpair[Ch + c] = wedge[Ce + c]; }
      ONIKA_CU_BLOCK_SYNC();
      bgemm( false, false, DK, Ch, Ch, 1.0, tmp3, Ch, Wt + B.fl, Ch, 0.0, fc, Ch );
      bgemm( false, false, DK, Ch, Ch, 1.0, tmp3 + DCe, Ch, Wt + B.fr, Ch, 0.0, fco, Ch );
      ONIKA_CU_BLOCK_SYNC();
      bgemm( false, false, Ng, Ch, DK, 1.0, Wt + v.T, DK, fc, Ch, 0.0, fgl, Ch );
      bgemm( false, false, Ng, Ch, DK, 1.0, Wt + v.T, DK, fco, Ch, 0.0, fgr, Ch );
      ONIKA_CU_BLOCK_SYNC();
      for(int x = tid; x < Ng * Ch; x += Bs) tmp4[x] = fgl[x] * fgr[x];
      ONIKA_CU_BLOCK_SYNC();
      bgemm( false, false, DK, Ch, Ng, 1.0, Wt + v.Fg, Ng, tmp4, Ch, 0.0, fc, Ch );
      ONIKA_CU_BLOCK_SYNC();
      bgemm( false, false, DK, Ch, Ch, 1.0, fc, Ch, Wt + B.fo, Ch, 0.0, fco, Ch );
      ONIKA_CU_BLOCK_SYNC();
      double* fv = P + Y.fv;
      scalar_fwd( Wt + B.fgate, Ch, DK, fco, fpair, fv, P + Y.ffz );
      for(int t = tid; t < DC; t += Bs) x2[t] = so3_at( v, Wt + B.flin2, Ce, C, fv, t / C, t % C ) + x1[t];
      ONIKA_CU_BLOCK_SYNC();
    }

    // ------------------------------------------------------------------ dpa4_block_vjp, after block_forward in the same scratch

    ONIKA_HOST_DEVICE_FUNC inline void block_vjp( const D4Ctx& cx, int b, double* P, int i, const double* Gout, double* dxnode )
    {
      const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
      const D4View& v = cx.v;
      const Lay& Y = cx.y;
      const BlkV& B = v.blk[b];
      const double* Wt = v.W;
      const int* I = v.I;
      const int C = v.C, D = v.D, Dm = v.Dm, L = v.L, K = v.K, Ch = v.Ch, Ce = v.Ce, F = v.F, Wd = v.Wd, Ng = v.Ng, nk = v.nk, nl = B.nl;
      const int nrot = v.nrot, nDq = v.nDq;
      const int DK = D * K, DC = D * C, DmC = Dm * C, DW = D * Wd, DmW = Dm * Wd, nm0 = L * C, nmm = v.lmax * C, C3 = K * C, DCe = D * Ce;
      const int64_t e0 = cx.offset[i];
      const int n = cx.ecount[i];
      const int* nb = cx.nbh + e0;
      double* sc = P + Y.sc;
      double* Rd = F > 1 ? P + Y.Rd : P + Y.rad0;
      double* X0 = P + Y.X0;
      double* dxp = P + Y.dxp;
      for(int x = tid; x < DW; x += Bs) dxp[x] = 0.0;

      // FFN: x2 = x1 + lin2( scalar( o grid( l, r ) ) )
      {
        double* dc = P + Y.dc;
        double* dco = P + Y.dco;
        double* dR = P + Y.dR;
        double* dp = P + Y.dp;
        double* dGa = P + Y.dGa;
        double* dGb = P + Y.dGb;
        double* dA = P + Y.dA;
        double* dB = P + Y.dB;
        double* dleft = P + Y.dleft;
        double* dright = P + Y.dright;
        double* dh = P + Y.dh;
        double* dpv = P + Y.dpv;
        so3t( v, Wt + B.flin2, Ce, C, Gout, dc, tid, Bs );
        ONIKA_CU_BLOCK_SYNC();
        scalar_bwd( Wt + B.fgate, Ch, DK, P + Y.fco, P + Y.ffp, P + Y.ffz, dc, dco, dpv, P + Y.tv );
        bgemm( false, true, DK, Ch, Ch, 1.0, dco, Ch, Wt + B.fo, Ch, 0.0, dR, Ch );
        ONIKA_CU_BLOCK_SYNC();
        bgemm( true, false, Ng, Ch, DK, 1.0, Wt + v.Fg, Ng, dR, Ch, 0.0, dp, Ch );
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < Ng * Ch; x += Bs) { dGa[x] = dp[x] * P[ Y.ffr + x ]; dGb[x] = dp[x] * P[ Y.ffl + x ]; }
        ONIKA_CU_BLOCK_SYNC();
        bgemm( true, false, DK, Ch, Ng, 1.0, Wt + v.T, DK, dGa, Ch, 0.0, dA, Ch );
        bgemm( true, false, DK, Ch, Ng, 1.0, Wt + v.T, DK, dGb, Ch, 0.0, dB, Ch );
        ONIKA_CU_BLOCK_SYNC();
        bgemm( false, true, DK, Ch, Ch, 1.0, dA, Ch, Wt + B.fl, Ch, 0.0, dleft, Ch );
        bgemm( false, true, DK, Ch, Ch, 1.0, dB, Ch, Wt + B.fr, Ch, 0.0, dright, Ch );
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < DCe; x += Bs)
        {
          const int d = x / Ce, t = x % Ce;
          dh[ size_t(d) * 2 * Ce + t ] = dleft[x] + ( x < Ch ? dpv[x] : 0.0 );
          dh[ size_t(d) * 2 * Ce + Ce + t ] = dright[x] + ( x < Ch ? dpv[Ch + x] : 0.0 );
        }
        ONIKA_CU_BLOCK_SYNC();
        double* dY1 = P + Y.dY1;
        so3t( v, Wt + B.flin1, C, 2 * Ce, dh, dY1, tid, Bs );
        ONIKA_CU_BLOCK_SYNC();
        double* dX2 = P + Y.dX2;
        for(int t = tid; t < DC; t += Bs) dX2[t] = Gout[t];
        eqrms_t( v, B.ffn, P + Y.x1, P + Y.wn2, dY1, dX2, tid, Bs );
        ONIKA_CU_BLOCK_SYNC();
        // dE/dx1: node term of dE/dx; through the norm and the final mix to dE/dout2
        double* dYp = P + Y.dYp;
        for(int t = tid; t < DC; t += Bs) { dxnode[t] = dX2[t]; dYp[t] = 0.0; }
        eqrms_t( v, B.post, P + Y.mixed, P + Y.wn1, dX2, dYp, tid, Bs );
        ONIKA_CU_BLOCK_SYNC();
        so3t( v, Wt + B.post_mix, Wd, C, dYp, P + Y.doutw, tid, Bs );
      }
      double* Grw = P + Y.Grw;
      double* dAf = P + Y.dAf;
      double* dXW = P + Y.dXW;
      double* dG = P + Y.dG;
      for(int x = tid; x < n * L * Wd; x += Bs) Grw[x] = 0.0;
      for(int x = tid; x < n * F; x += Bs) dAf[x] = 0.0;
      const double* alf = P + Y.alf;
      const double* doutw = P + Y.doutw;
      double* dout = P + Y.dout;
      double* dres = P + Y.dres;
      double* dxf = P + Y.dxf;
      double* tq = P + Y.tq;
      double* dalpha = P + Y.dalpha;
      const double ish = 1.0 / sqrt( double(C) );
      for(int f = 0; f < F; f++)
      {
        const FocV& Pf = v.foc[ size_t(b) * F + f ];
        double* T = P + Y.foc + size_t(f) * Y.fst;
        const double* fxp = T + Y.fxp;
        const double* alpha = T + Y.falpha;
        const double* q0 = T + Y.fq0;
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < DC; x += Bs)
        {
          const double d0 = doutw[ size_t( x / C ) * Wd + size_t(f) * C + x % C ];
          dout[x] = d0;
          dres[x] = d0 * Wt[ Pf.gres + x % C ];
        }
        ONIKA_CU_BLOCK_SYNC();
        // grid product: res = contract( scalar( F( T L * T R ) ) )
        {
          double* dc = P + Y.dc;
          double* dz = P + Y.dco;
          double* drad = P + Y.dp;
          double* dGa = P + Y.dGa;
          double* dGb = P + Y.dGb;
          double* dA = P + Y.dA;
          double* dB = P + Y.dB;
          double* dpv = P + Y.dpv;
          so3t( v, Wt + B.gcon, C3, C, dres, dc, tid, Bs );
          ONIKA_CU_BLOCK_SYNC();
          scalar_bwd( Wt + Pf.ggate, C, DK, T + Y.fcin, T + Y.fpair, T + Y.fzg, dc, dz, dpv, P + Y.tv );
          bgemm( true, false, Ng, C, DK, 1.0, Wt + v.Fg, Ng, dz, C, 0.0, drad, C );
          ONIKA_CU_BLOCK_SYNC();
          for(int x = tid; x < Ng * C; x += Bs) { dGa[x] = drad[x] * T[ Y.fgr + x ]; dGb[x] = drad[x] * T[ Y.fgl + x ]; }
          ONIKA_CU_BLOCK_SYNC();
          bgemm( true, false, DK, C, Ng, 1.0, Wt + v.T, DK, dGa, C, 0.0, dA, C );
          bgemm( true, false, DK, C, Ng, 1.0, Wt + v.T, DK, dGb, C, 0.0, dB, C );
          ONIKA_CU_BLOCK_SYNC();
          for(int x = tid; x < DC; x += Bs)
          {
            const int d = x / C, c = x % C;
            dout[x] += so3t_at( v, Wt + B.gexp, C, C3, dA, d, c ) + ( x < C ? dpv[x] : 0.0 );
            dxf[x] = so3t_at( v, Wt + B.gexp, C, C3, dB, d, c ) + ( x < C ? dpv[C + x] : 0.0 );
          }
          ONIKA_CU_BLOCK_SYNC();
        }
        // out = gate sum_e alpha_e msg_e
        const double g = T[Y.fg];
        const double* sum = T + Y.fsum;
        if( tid == 0 )
        {
          double dg = 0.0;
          for(int t = 0; t < DC; t++) dg += dout[t] * sum[t];
          sc[1] = dg;
        }
        ONIKA_CU_BLOCK_SYNC();
        rms_t( Wt, Pf.gn, C, fxp, nullptr, sc[1] * g * ( 1.0 - g ), Wt + Pf.gw, dxf, tid, Bs );
        // messages -> local frame, packed D gradients, gradient on the competition weight
        double* dX = P + Y.dX;
        const double* XLf = T + Y.fXLf;
        for(int x = tid; x < n * C; x += Bs)
        {
          const int e = x / C, cc = x % C;
          const double* Dq = cx.Dq + size_t( e0 + e ) * nDq;
          double* dl = dX + size_t(e) * DmC;
          const double s0 = alpha[e] * g;
          const double al = alf[ size_t(e) * F + f ];
          for(int r = 0; r < Dm; r++) dl[ size_t(r) * C + cc ] = 0.0;
          for(int t = 0; t < nrot; t++)
          {
            const int d = I[ v.rot_d + t ];
            const double fa = Dq[ I[ v.rot_o + t ] ] * Wt[ v.rescale + d ] * al * s0;
            dl[ size_t( I[ v.rot_r + t ] ) * C + cc ] += fa * dout[ size_t(d) * C + cc ];
          }
        }
        for(int e = tid; e < n; e += Bs)
        {
          const double* Dq = cx.Dq + size_t( e0 + e ) * nDq;
          const double* xl = XLf + size_t(e) * DmC;
          double* gd = cx.GD + size_t( e0 + e ) * nDq;
          const double s0 = alpha[e] * g;
          const double al = alf[ size_t(e) * F + f ];
          double da = 0.0, dae = 0.0;
          for(int t = 0; t < nrot; t++)
          {
            const int d = I[ v.rot_d + t ];
            const double rs = Wt[ v.rescale + d ];
            const double f0 = Dq[ I[ v.rot_o + t ] ] * rs;
            const double* dmc = dout + size_t(d) * C;
            const double* xr = xl + size_t( I[ v.rot_r + t ] ) * C;
            double ss = 0.0;
            for(int c = 0; c < C; c++) ss += dmc[c] * xr[c];
            gd[ I[ v.rot_o + t ] ] += ss * rs * al * s0;
            da += ss * f0 * s0;
            dae += ss * f0 * al;
          }
          dAf[ size_t(e) * F + f ] = da;
          dalpha[e] = dae * g;
        }
        ONIKA_CU_BLOCK_SYNC();
        // alpha: dE/dlogit_e = alpha_e ( A_e - sum alpha A )
        if( tid == 0 )
        {
          double mean = 0.0;
          for(int e = 0; e < n; e++) mean += dalpha[e] * alpha[e];
          sc[2] = mean;
        }
        ONIKA_CU_BLOCK_SYNC();
        const double mean = sc[2];
        for(int c = tid; c < C; c += Bs)
        {
          double s = 0.0;
          for(int e = 0; e < n; e++) s += alpha[e] * ( dalpha[e] - mean ) * ish * cx.Kn[ size_t( nb[e] ) * Wd + size_t(f) * C + c ];
          tq[c] = s;
        }
        for(int x = tid; x < n * C; x += Bs)
        {
          const int e = x / C, cc = x % C;
          const double dl = alpha[e] * ( dalpha[e] - mean );
          ONIKA_CU_ATOMIC_ADD( cx.GKn[ size_t( nb[e] ) * Wd + size_t(f) * C + cc ], dl * ish * q0[cc] );
          Grw[ size_t(e) * L * Wd + size_t(f) * C + cc ] += dl * Wt[ Pf.lw + cc ];
        }
        for(int e = tid; e < n; e += Bs) cx.Genv[e0 + e] += alpha[e] * ( dalpha[e] - mean ) * 2.0 / cx.envv[e0 + e];
        ONIKA_CU_BLOCK_SYNC();
        // dE/dq_i -> dE/dxp_i[0]
        double* ddso = P + Y.ddso;
        for(int c = tid; c < C; c += Bs)
        {
          double s = 0.0;
          for(int a = 0; a < C; a++) s += tq[a] * Wt[ Pf.q + size_t(c) * C + a ];
          ddso[c] = s;
        }
        ONIKA_CU_BLOCK_SYNC();
        rms_t( Wt, Pf.qk, C, fxp, ddso, 0.0, nullptr, dxf, tid, Bs );
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < DC; x += Bs) dxp[ size_t( x / C ) * Wd + size_t(f) * C + x % C ] += dxf[x];
        // SO(2) layers backward
        double* dXc = dX;
        double* dZ = P + Y.dz;
        double* dYb = P + Y.dY;
        for(int k = nl - 1; k >= 0; k--)
        {
          const double* dy = dXc;
          if( k < nl - 1 )
          {
            const double* y = T + Y.fY + size_t(k) * n * DmC;
            const double* GG = T + Y.fGG + size_t(k) * n * nmm;
            const double* Sd = T + Y.fSd + size_t(k) * n * C;
            const double* gw = Wt + Pf.gate[k];
            for(int x = tid; x < n * nmm; x += Bs)
            {
              const int e = x / nmm, gi = ( x % nmm ) / C, cc = x % C;
              double s = 0.0;
              for(int r = 1; r < Dm; r++) if( I[ v.sign_g + r ] == gi ) s += dXc[ size_t(e) * DmC + size_t(r) * C + cc ] * y[ size_t(e) * DmC + size_t(r) * C + cc ];
              dG[x] = s * GG[x] * ( 1.0 - GG[x] );
            }
            for(int x = tid; x < n * DmC; x += Bs)
            {
              const int e = x / DmC, r = ( x % DmC ) / C, cc = x % C;
              if( r == 0 ) dYb[x] = dXc[x] * Sd[ size_t(e) * C + cc ];
              else dYb[x] = dXc[x] * GG[ size_t(e) * nmm + size_t( I[ v.sign_g + r ] ) * C + cc ];
            }
            ONIKA_CU_BLOCK_SYNC();
            for(int x = tid; x < n * C; x += Bs)
            {
              const int e = x / C, cc = x % C;
              double s = 0.0;
              for(int o = 0; o < nmm; o++) s += dG[ size_t(e) * nmm + o ] * gw[ size_t(cc) * nmm + o ];
              dYb[ size_t(e) * DmC + cc ] += s;
            }
            ONIKA_CU_BLOCK_SYNC();
            dy = dYb;
          }
          // dx_k = dx_{k+1} + dy W^T
          const double* w0 = Wt + Pf.lin0[k];
          const double* wm = Wt + Pf.linm[k];
          for(int x = tid; x < n * DmC; x += Bs)
          {
            const int e = x / DmC, col = x % DmC;
            const double* de = dy + size_t(e) * DmC;
            double s = 0.0;
            if( col < nm0 ) { for(int o = 0; o < nm0; o++) s += de[o] * w0[ size_t(col) * nm0 + o ]; }
            else if( col < nm0 + nmm )
            {
              const int a = col - nm0;
              double s2 = 0.0;
              for(int o = 0; o < nmm; o++) s += de[nm0 + o] * wm[ size_t(a) * 2 * nmm + o ];
              for(int o = 0; o < nmm; o++) s2 += de[nm0 + nmm + o] * wm[ size_t(a) * 2 * nmm + nmm + o ];
              s += s2;
            }
            else
            {
              const int a = col - nm0 - nmm;
              double s2 = 0.0;
              for(int o = 0; o < nmm; o++) s -= de[nm0 + o] * wm[ size_t(a) * 2 * nmm + nmm + o ];
              for(int o = 0; o < nmm; o++) s2 += de[nm0 + nmm + o] * wm[ size_t(a) * 2 * nmm + o ];
              s += s2;
            }
            dZ[x] = dXc[x] + s;
          }
          ONIKA_CU_BLOCK_SYNC();
          double* t = dXc; dXc = dZ; dZ = t;
        }
        // dE/dXW, slice of this focus
        for(int x = tid; x < n * DmC; x += Bs)
        {
          const int e = x / DmC, r = ( x % DmC ) / C, cc = x % C;
          dXW[ size_t(e) * DmW + size_t(r) * Wd + size_t(f) * C + cc ] = dXc[x];
        }
      }
      ONIKA_CU_BLOCK_SYNC();
      // cross-focus competition backward, to the scalar row of XW
      if( F > 1 && B.compete )
      {
        const double* af = P + Y.af;
        const double* XW0 = P + Y.XW0;
        for(int x = tid; x < n * F; x += Bs)
        {
          const int e = x / F, f = x % F;
          const double* a = af + size_t(e) * F;
          const double* dA = dAf + size_t(e) * F;
          double mean = 0.0;
          for(int ff = 0; ff < F; ff++) mean += a[ff] * dA[ff];
          const double dl = ( 1.0 - v.ls ) * a[f] * ( dA[f] - mean ) / v.tau;
          const FocV& Pf = v.foc[ size_t(b) * F + f ];
          rms_t( Wt, Pf.cn, C, XW0 + size_t(e) * Wd + size_t(f) * C, nullptr, dl, Wt + Pf.cw, dXW + size_t(e) * DmW + size_t(f) * C, 0, 1 );
        }
        ONIKA_CU_BLOCK_SYNC();
      }
      // radial mixer backward
      double* dX0 = P + Y.dX0;
      if( nk > 0 )
      {
        const double* kern = P + Y.kern;
        for(int x = tid; x < n * Wd; x += Bs)
        {
          const int e = x / Wd, cc = x % Wd;
          const double* k = kern + size_t(e) * nk;
          const double* dxo = dXW + size_t(e) * DmW;
          double* dxi = dX0 + size_t(e) * DmW;
          const double mb = Wt[ B.mixb + cc ];
          for(int r = 0; r < Dm; r++) dxi[ size_t(r) * Wd + cc ] = 0.0;
          for(int t = 0; t < v.nmix; t++) dxi[ size_t( I[ v.mix_s + t ] ) * Wd + cc ] += k[ I[ v.mix_c + t ] ] * ( dxo[ size_t( I[ v.mix_r + t ] ) * Wd + cc ] * mb );
        }
        for(int x = tid; x < n * nk; x += Bs)
        {
          const int e = x / nk, kc = x % nk;
          const double* dxo = dXW + size_t(e) * DmW;
          const double* x0 = X0 + size_t(e) * DmW;
          double s = 0.0;
          for(int t = 0; t < v.nmix; t++)
          {
            if( I[ v.mix_c + t ] != kc ) continue;
            const double* dr = dxo + size_t( I[ v.mix_r + t ] ) * Wd;
            const double* xs = x0 + size_t( I[ v.mix_s + t ] ) * Wd;
            double ss = 0.0;
            for(int c = 0; c < Wd; c++) ss += dr[c] * Wt[ B.mixb + c ] * xs[c];
            s += ss;
          }
          dG[x] = s;
        }
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < n * L * Wd; x += Bs)
        {
          const int e = x / ( L * Wd ), col = x % ( L * Wd );
          double s = 0.0;
          for(int kc = 0; kc < nk; kc++) s += dG[ size_t(e) * nk + kc ] * Wt[ B.mixw + size_t(col) * nk + kc ];
          Grw[x] += s;
        }
      }
      else
      {
        for(int x = tid; x < n * DmW; x += Bs)
        {
          const int e = x / DmW, r = ( x % DmW ) / Wd, cc = x % Wd;
          dX0[x] = dXW[x] * Rd[ size_t(e) * L * Wd + size_t( I[ v.deg_m + r ] ) * Wd + cc ];
        }
        for(int x = tid; x < n * L * Wd; x += Bs)
        {
          const int e = x / ( L * Wd ), l = ( x % ( L * Wd ) ) / Wd, cc = x % Wd;
          double s = 0.0;
          for(int r = 0; r < Dm; r++) if( I[ v.deg_m + r ] == l ) s += dXW[ size_t(e) * DmW + size_t(r) * Wd + cc ] * X0[ size_t(e) * DmW + size_t(r) * Wd + cc ];
          Grw[x] += s;
        }
      }
      ONIKA_CU_BLOCK_SYNC();
      // hidden radial projection backward, to the radial features of the edges
      for(int x = tid; x < n * L * C; x += Bs)
      {
        double s;
        if( F > 1 )
        {
          const int row = x / C, cc = x % C;
          s = 0.0;
          for(int w = 0; w < Wd; w++) s += Grw[ size_t(row) * Wd + w ] * Wt[ B.rproj + size_t(cc) * Wd + w ];
        }
        else s = Grw[x];
        cx.Grf[ size_t(e0) * L * C + x ] += s;
      }
      // rotation to the edge frame: dE/dxp of the source atoms, packed D gradients
      for(int x = tid; x < n * DW; x += Bs)
      {
        const int e = x / DW, d = ( x % DW ) / Wd, cc = x % Wd;
        const double* Dq = cx.Dq + size_t( e0 + e ) * nDq;
        const double* dl = dX0 + size_t(e) * DmW;
        double s = 0.0;
        for(int u = I[ v.rot_dp + d ]; u < I[ v.rot_dp + d + 1 ]; u++)
        {
          const int t = I[ v.rot_dt + u ];
          s += Dq[ I[ v.rot_o + t ] ] * dl[ size_t( I[ v.rot_r + t ] ) * Wd + cc ];
        }
        if( s != 0.0 ) ONIKA_CU_ATOMIC_ADD( cx.GXp[ size_t( nb[e] ) * DW + size_t(d) * Wd + cc ], s );
      }
      for(int x = tid; x < n * nrot; x += Bs)
      {
        const int e = x / nrot, t = x % nrot;
        const double* dr = dX0 + size_t(e) * DmW + size_t( I[ v.rot_r + t ] ) * Wd;
        const double* xc = cx.Xp + size_t( nb[e] ) * DW + size_t( I[ v.rot_d + t ] ) * Wd;
        double ss = 0.0;
        for(int c = 0; c < Wd; c++) ss += dr[c] * xc[c];
        cx.GD[ size_t( e0 + e ) * nDq + I[ v.rot_o + t ] ] += ss;
      }
      for(int x = tid; x < DW; x += Bs) ONIKA_CU_ATOMIC_ADD( cx.GXp[ size_t(i) * DW + x ], dxp[x] );
    }

    // ------------------------------------------------------------------ kernels

    // the context is in managed memory: functor arguments are limited in size
    struct ForwardFunctor
    {
      const D4Ctx* cp;
      int b, q0;
      const double* X;
      double* X2;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const D4Ctx& cx = *cp;
        const int i = cx.ilist[ q0 + int(qq) ];
        const size_t DC = size_t( cx.v.D ) * cx.v.C;
        block_forward( cx, b, cx.arena + qq * cx.y.stride, i, X + size_t(i) * DC, X2 + size_t(i) * DC );
      }
    };

    struct ReverseFunctor
    {
      const D4Ctx* cp;
      int b, q0;
      const double* X;
      const double* G;
      double* dX1;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const D4Ctx& cx = *cp;
        const int i = cx.ilist[ q0 + int(qq) ];
        const size_t DC = size_t( cx.v.D ) * cx.v.C;
        double* P = cx.arena + qq * cx.y.stride;
        block_forward( cx, b, P, i, X + size_t(i) * DC, P + cx.y.x2 );
        block_vjp( cx, b, P, i, G + size_t(i) * DC, dX1 + size_t(i) * DC );
      }
    };

    // xp = pre_mix( norm(x) ), K = k( norm(xp[0]) ) of every node; yn, wn: rows of scratch
    struct NodePrepFunctor
    {
      D4View v;
      int b;
      const double* X;
      double* Xp;
      double* Kn;
      double* yn;
      double* wn;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t nn ) const
      {
        const BlkV& B = v.blk[b];
        const int C = v.C, D = v.D, Wd = v.Wd, F = v.F;
        const size_t DC = size_t(D) * C, DW = size_t(D) * Wd;
        double* y = yn + nn * DC;
        eqrms( v, B.pre, X + nn * DC, y, wn + nn * ( C + 1 ), 0, 1 );
        double* xp = Xp + nn * DW;
        so3( v, v.W + B.pre_mix, C, Wd, y, xp, 0, 1 );
        for(int f = 0; f < F; f++)
        {
          const FocV& Pf = v.foc[ size_t(b) * F + f ];
          const double* xf = xp + size_t(f) * C;
          const double inv = rms_inv( Pf.qk, C, xf );
          for(int c = 0; c < C; c++)
          {
            double s = 0.0;
            for(int a = 0; a < C; a++) s += rms_at( v.W, Pf.qk, inv, xf, a ) * v.W[ Pf.k + size_t(a) * C + c ];
            Kn[ nn * Wd + size_t(f) * C + c ] = s;
          }
        }
      }
    };

    // dE/dK of every node -> dE/dxp[0]; dn: rows of scratch
    struct FoldFunctor
    {
      D4View v;
      int b;
      const double* Xp;
      const double* GKn;
      double* GXp;
      double* dn;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t nn ) const
      {
        const int C = v.C, Wd = v.Wd, F = v.F;
        const size_t DW = size_t( v.D ) * Wd;
        double* d = dn + nn * Wd;
        for(int f = 0; f < F; f++)
        {
          const FocV& Pf = v.foc[ size_t(b) * F + f ];
          const double* gk = GKn + nn * Wd + size_t(f) * C;
          for(int c = 0; c < C; c++)
          {
            double s = 0.0;
            for(int a = 0; a < C; a++) s += gk[a] * v.W[ Pf.k + size_t(c) * C + a ];
            d[c] = s;
          }
          rms_t( v.W, Pf.qk, C, Xp + nn * DW + size_t(f) * C, d, 0.0, nullptr, GXp + nn * DW + size_t(f) * C, 0, 1 );
        }
      }
    };

    // G[b] = pre_norm^T pre_mix^T dE/dxp + dX1, central atoms
    struct InputFunctor
    {
      D4View v;
      int b;
      const int* ilist;
      const double* X;
      const double* GXp;
      const double* dX1;
      double* G;
      double* yn;
      double* wn;
      double* dn;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const BlkV& B = v.blk[b];
        const int C = v.C, D = v.D, Wd = v.Wd;
        const size_t DC = size_t(D) * C, DW = size_t(D) * Wd;
        const size_t i = size_t( ilist[q] );
        double* g = G + i * DC;
        double* d = dn + i * DC;
        double* y = yn + i * DC;
        double* w = wn + i * ( C + 1 );
        so3t( v, v.W + B.pre_mix, C, Wd, GXp + i * DW, d, 0, 1 );
        const double* xi = X + i * DC;
        eqrms( v, B.pre, xi, y, w, 0, 1 );
        for(size_t t = 0; t < DC; t++) g[t] = 0.0;
        eqrms_t( v, B.pre, xi, w, d, g, 0, 1 );
        for(size_t t = 0; t < DC; t++) g[t] += dX1[ i * DC + t ];
      }
    };

    // ------------------------------------------------------------------ the accelerator of dpa4_compute

    struct D4Buffers
    {
      D4Model model;
      const DPA4Model* built_for = nullptr;
      CudaMMVector<double> arena, yn, wn, dn;
      CudaMMVector<D4Ctx> ctx;
    };

    template<class LaunchT>
    struct D4Accel : public DPA4Accel
    {
      D4Buffers& S;
      const LaunchT& pec;
      const DPA4Model& M;
      double scratch_gb = 1.0;
      Lay lay;
      std::vector<int> cuts;

      D4Accel( D4Buffers& s, const LaunchT& p, const DPA4Model& m, double gb ) : S( s ), pec( p ), M( m ), scratch_gb( gb )
      {
        if( S.built_for != &M ) { S.model.build( M ); S.built_for = &M; }
      }
      bool ok() const { return S.model.ok; }

      const D4Ctx* ctx( DPA4Buffers& BB ) const
      {
        if( S.ctx.empty() ) S.ctx.resize( 1 );
        D4Ctx& c = S.ctx[0];
        c.v = S.model.v; c.y = lay; c.arena = S.arena.data();
        c.ilist = BB.c.flat.ilist.data(); c.type = BB.c.flat.type.data(); c.offset = BB.c.flat.offset.data(); c.nbh = BB.c.flat.nbh.data();
        c.ecount = BB.ecount.data(); c.rf = BB.rf.data(); c.Dq = BB.Dq.data(); c.envv = BB.envv.data();
        c.Xp = BB.Xp.data(); c.Kn = BB.Kn.data(); c.GD = BB.GD.data(); c.Grf = BB.Grf.data(); c.Genv = BB.Genv.data();
        c.GXp = BB.GXp.data(); c.GKn = BB.GKn.data();
        return S.ctx.data();
      }

      void node_prep( int b, DPA4Buffers& BB, size_t n_nodes )
      {
        const D4View& v = S.model.v;
        const size_t DC = size_t( v.D ) * v.C, DW = size_t( v.D ) * v.Wd;
        dpa3_gpu::grow( BB.Xp, n_nodes * DW ); dpa3_gpu::grow( BB.Kn, n_nodes * v.Wd );
        dpa3_gpu::grow( S.yn, n_nodes * DC ); dpa3_gpu::grow( S.wn, n_nodes * ( v.C + 1 ) ); dpa3_gpu::grow( S.dn, n_nodes * std::max( DC, size_t( v.Wd ) ) );
        pec.flat( n_nodes, NodePrepFunctor{ v, b, BB.X[b].data(), BB.Xp.data(), BB.Kn.data(), S.yn.data(), S.wn.data() }, "dpa4_node_prep" );
      }

      void forward_block( int b, DPA4Buffers& BB, int inum, size_t n_nodes ) override final
      {
        if( b == 0 )
        {
          // scratch layout for the most kept neighbors, chunks of atoms within dpa3_scratch_gb
          int nmax = 0, nlm = 0;
          for(int q = 0; q < inum; q++) nmax = std::max( nmax, BB.ecount[ BB.c.flat.ilist[q] ] );
          for(const auto& P : M.blocks) nlm = std::max( nlm, int( P.foc[0].lin0.size() ) );
          lay = make_layout( S.model.v, nlm, nmax );
          const size_t per = std::max( size_t(1), size_t( scratch_gb * 1e9 / 8.0 ) / lay.stride );
          cuts.clear();
          for(size_t q = 0; q < size_t(inum); q += per) cuts.push_back( int(q) );
          cuts.push_back( inum );
          dpa3_gpu::grow( S.arena, std::min( per, size_t( std::max( inum, 1 ) ) ) * lay.stride );
        }
        node_prep( b, BB, n_nodes );
        const D4Ctx* c = ctx( BB );
        for(size_t k = 0; k + 1 < cuts.size(); k++)
        {
          pec.block( size_t( cuts[k+1] - cuts[k] ), ForwardFunctor{ c, b, cuts[k], BB.X[b].data(), BB.X[b+1].data() }, "dpa4_forward" );
        }
      }

      void reverse_block( int b, DPA4Buffers& BB, int, size_t n_nodes ) override final
      {
        const D4View& v = S.model.v;
        const size_t DC = size_t( v.D ) * v.C, DW = size_t( v.D ) * v.Wd;
        node_prep( b, BB, n_nodes );
        dpa3_gpu::grow( BB.GXp, n_nodes * DW ); dpa3_gpu::grow( BB.GKn, n_nodes * v.Wd ); dpa3_gpu::grow( BB.dX1, n_nodes * DC );
        pec.flat( n_nodes * DW, dpa3_gpu::ZeroFunctor{ BB.GXp.data() }, "dpa4_zero" );
        pec.flat( n_nodes * v.Wd, dpa3_gpu::ZeroFunctor{ BB.GKn.data() }, "dpa4_zero" );
        const D4Ctx* c = ctx( BB );
        for(size_t k = 0; k + 1 < cuts.size(); k++)
        {
          pec.block( size_t( cuts[k+1] - cuts[k] ), ReverseFunctor{ c, b, cuts[k], BB.X[b].data(), BB.G[b+1].data(), BB.dX1.data() }, "dpa4_reverse" );
        }
        pec.flat( n_nodes, FoldFunctor{ v, b, BB.Xp.data(), BB.GKn.data(), BB.GXp.data(), S.dn.data() }, "dpa4_fold" );
      }

      void reverse_input( int b, DPA4Buffers& BB, int inum, size_t n_nodes ) override final
      {
        const D4View& v = S.model.v;
        const size_t DC = size_t( v.D ) * v.C;
        dpa3_gpu::grow( BB.G[b], n_nodes * DC );
        pec.flat( n_nodes * DC, dpa3_gpu::ZeroFunctor{ BB.G[b].data() }, "dpa4_zero" );
        pec.flat( size_t(inum), InputFunctor{ v, b, BB.c.flat.ilist.data(), BB.X[b].data(), BB.GXp.data(), BB.dX1.data(), BB.G[b].data(),
                                              S.yn.data(), S.wn.data(), S.dn.data() }, "dpa4_input" );
      }
    };
  }
}

namespace onika
{
  namespace parallel
  {
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa4_gpu::ForwardFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa4_gpu::ReverseFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa4_gpu::NodePrepFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa4_gpu::FoldFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa4_gpu::InputFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

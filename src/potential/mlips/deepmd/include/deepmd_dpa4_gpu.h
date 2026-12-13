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

    struct RmsNormParams { size_t s = 0; double eps = 0.0; int on = 0; };
    struct EquivariantRmsNormParams { size_t s = 0, b = 0, bw = 0; double eps = 0.0; int on = 0; };

    struct FocusStreamView
    {
      size_t lin0[MAXL] = {}, linm[MAXL] = {}, gate[MAXL] = {};
      RmsNormParams qk, gn, cn;
      size_t q = 0, k = 0, lw = 0, gw = 0, cw = 0, ggate = 0, gres = 0;
      double log_null = 0.0;
    };

    struct BlockView
    {
      size_t pre_mix = 0, post_mix = 0, rproj = 0, mixw = 0, mixb = 0, gexp = 0, gcon = 0, flin1 = 0, flin2 = 0, fl = 0, fr = 0, fo = 0, fgate = 0;
      EquivariantRmsNormParams pre, post, ffn;
      int compete = 0, nl = 0;
    };

    struct Dpa4View
    {
      const double* W = nullptr;
      const int* I = nullptr;
      const BlockView* blk = nullptr;
      const FocusStreamView* foc = nullptr;
      int C = 0, D = 0, Dm = 0, L = 0, K = 0, Ch = 0, Ce = 0, F = 1, Wd = 0, Ng = 0, nk = 0, lmax = 0, nrot = 0, nmix = 0, nDq = 0;
      double tau = 1.0, ls = 0.0;
      size_t T = 0, Fg = 0, rescale = 0, te = 0;                                  // in W
      int rot_r = 0, rot_d = 0, rot_o = 0, mix_r = 0, mix_s = 0, mix_c = 0, deg_m = 0, deg = 0, sign_g = 0;   // in I
      int rot_dp = 0, rot_dt = 0;                                                 // in I: rotation entries of each D column, [D + 1] offsets, entries in order
    };

    // model values of the geometry, initial embedding, read-out and fitting (offsets in Dpa4View W / I)
    struct Dpa4GeometryWeights
    {
      size_t env_c = 0, rbf_c = 0, freq = 0, rf1 = 0, rf2 = 0, s_r1 = 0, s_r2 = 0, s_g1 = 0, s_g2 = 0, s_out = 0, tt = 0, C_l2 = 0, C_l3 = 0;
      size_t rlin1 = 0, rl = 0, rrw = 0, ro = 0, rgate = 0, rlin2 = 0, fw = 0, fb = 0, fout = 0, ebias = 0, sweight = 0;
      RmsNormParams rf_norm, film_s, film_f;
      int mono = 0, exp_l3 = 0, z_col = 0, z_slot = 0;
      int nenv = 0, nrbf = 0, nrad = 0, hr = 0, s_r = 0, s_gh = 0, Em = 0, Ax = 0, tdim = 0, rhid = 0, H = 0;
      int sa[5] = { 0, 0, 0, 0, 0 };
      double gauss = 0, rc = 0, eps = 0, weps = 0, deg_floor = 0, film_scale = 0, film_shift = 0, seed_eps = 0, fout_b = 0;
    };

    struct Dpa4DeviceModel
    {
      CudaMMVector<double> W;
      CudaMMVector<int> I;
      CudaMMVector<BlockView> blk;
      CudaMMVector<FocusStreamView> foc;
      Dpa4View v;
      Dpa4GeometryWeights g;
      bool ok = true;     // false: a shape the kernels do not take (more than MAXL SO(2) layers)

      void build( const DPA4Model& M )
      {
        std::vector<double> w;
        std::vector<int> ii;
        auto put = [&]( const std::vector<double>& a ) { const size_t o = w.size(); w.insert( w.end(), a.begin(), a.end() ); return o; };
        auto puti = [&]( const std::vector<int>& a ) { const int o = int( ii.size() ); ii.insert( ii.end(), a.begin(), a.end() ); return o; };
        auto rms = [&]( const DPA4Rms& N ) { RmsNormParams r; r.on = N.scale.empty() ? 0 : 1; r.s = put( N.scale ); r.eps = N.eps; return r; };
        auto eq = [&]( const DPA4EqRms& N ) { EquivariantRmsNormParams r; r.on = N.scale.empty() ? 0 : 1; r.s = put( N.scale ); r.b = put( N.bias ); r.bw = put( N.bw ); r.eps = N.eps; return r; };
        v = Dpa4View{};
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
        std::vector<BlockView> bl;
        std::vector<FocusStreamView> fo;
        ok = true;
        for(const auto& P : M.blocks)
        {
          BlockView b;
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
            FocusStreamView f;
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
        // geometry, initial embedding, read-out, fitting
        g = Dpa4GeometryWeights{};
        g.env_c = put( M.env_c ); g.rbf_c = put( M.rbf_c ); g.freq = put( M.freq ); g.rf1 = put( M.rf1 ); g.rf2 = put( M.rf2 );
        g.s_r1 = put( M.s_r1 ); g.s_r2 = put( M.s_r2 ); g.s_g1 = put( M.s_g1 ); g.s_g2 = put( M.s_g2 ); g.s_out = put( M.s_out ); g.tt = put( M.tt );
        g.C_l2 = put( M.C_l2 ); g.C_l3 = put( M.C_l3 );
        g.rlin1 = put( M.rlin1 ); g.rl = put( M.rl ); g.rrw = put( M.rr ); g.ro = put( M.ro ); g.rgate = put( M.rgate ); g.rlin2 = put( M.rlin2 );
        g.fw = put( M.fw ); g.fb = put( M.fb ); g.fout = put( M.fout ); g.ebias = put( M.ebias ); g.sweight = put( M.sweight );
        g.rf_norm = rms( M.rf_norm ); g.film_s = rms( M.film_s ); g.film_f = rms( M.film_f );
        g.mono = puti( M.mono ); g.exp_l3 = puti( M.exp_l3 ); g.z_col = puti( M.z_col ); g.z_slot = puti( M.z_slot );
        g.nenv = int( M.env_c.size() ); g.nrbf = int( M.rbf_c.size() ); g.nrad = M.nrad; g.hr = M.hrf; g.s_r = M.s_r; g.s_gh = M.s_gh;
        g.Em = M.emb; g.Ax = M.axis; g.tdim = M.tdim; g.rhid = M.rhid; g.H = M.fit_h;
        for(int k = 0; k < 5; k++) g.sa[k] = M.s_a[k] ? 1 : 0;
        g.gauss = M.gauss; g.rc = M.rc; g.eps = M.eps; g.weps = M.weps; g.deg_floor = M.deg_floor; g.film_scale = M.film_scale;
        g.film_shift = M.film_shift; g.seed_eps = M.seed_eps; g.fout_b = M.fout_b;
        w.push_back( 0.0 ); ii.push_back( 0 );
        W.assign( w.begin(), w.end() ); I.assign( ii.begin(), ii.end() );
        blk.assign( bl.begin(), bl.end() ); foc.assign( fo.begin(), fo.end() );
        v.W = W.data(); v.I = I.data(); v.blk = blk.data(); v.foc = foc.data();
      }
    };

    // ------------------------------------------------------------------ per-atom scratch layout (doubles, n = most kept neighbors)

    struct Dpa4ScratchLayout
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

    inline Dpa4ScratchLayout make_layout( const Dpa4View& v, int nl_max, int n )
    {
      Dpa4ScratchLayout y;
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
    ONIKA_HOST_DEVICE_FUNC inline double so3_at( const Dpa4View& v, const double* Wm, int Cin, int Cout, const double* x, int d, int o )
    {
      const double* w = Wm + size_t( v.I[ v.deg + d ] ) * Cin * Cout + o;
      const double* xd = x + size_t(d) * Cin;
      double s = 0.0;
      for(int c = 0; c < Cin; c++) s += xd[c] * w[ size_t(c) * Cout ];
      return s;
    }
    // dx[D][Cin] from dy[D][Cout] (dpa4_so3_t)
    ONIKA_HOST_DEVICE_FUNC inline double so3t_at( const Dpa4View& v, const double* Wm, int Cin, int Cout, const double* dy, int d, int c )
    {
      const double* w = Wm + ( size_t( v.I[ v.deg + d ] ) * Cin + c ) * Cout;
      const double* dd = dy + size_t(d) * Cout;
      double s = 0.0;
      for(int o = 0; o < Cout; o++) s += dd[o] * w[o];
      return s;
    }
    ONIKA_HOST_DEVICE_FUNC inline void so3( const Dpa4View& v, const double* Wm, int Cin, int Cout, const double* x, double* y, int t0, int ts )
    {
      for(int t = t0; t < v.D * Cout; t += ts) y[t] = so3_at( v, Wm, Cin, Cout, x, t / Cout, t % Cout );
    }
    ONIKA_HOST_DEVICE_FUNC inline void so3t( const Dpa4View& v, const double* Wm, int Cin, int Cout, const double* dy, double* dx, int t0, int ts )
    {
      for(int t = t0; t < v.D * Cin; t += ts) dx[t] = so3t_at( v, Wm, Cin, Cout, dy, t / Cin, t % Cin );
    }

    // rms norm (dpa4_rms): 1 / sqrt( mean(x^2) + eps ), 0 when off (identity)
    ONIKA_HOST_DEVICE_FUNC inline double rms_inv( const RmsNormParams& N, int C, const double* x )
    {
      if( !N.on ) return 0.0;
      double s = 0.0;
      for(int c = 0; c < C; c++) s += x[c] * x[c];
      return 1.0 / sqrt( s / C + N.eps );
    }
    ONIKA_HOST_DEVICE_FUNC inline double rms_at( const double* W, const RmsNormParams& N, double inv, const double* x, int c ) { return N.on ? x[c] * inv * W[ N.s + c ] : x[c]; }
    // dx[c] += (rms^T dy)[c], dy[c] = a w[c] (w null: dy given)
    ONIKA_HOST_DEVICE_FUNC inline void rms_t( const double* W, const RmsNormParams& N, int C, const double* x, const double* dy, double a, const double* w, double* dx, int t0, int ts )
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
    ONIKA_HOST_DEVICE_FUNC inline void eqrms( const Dpa4View& v, const EquivariantRmsNormParams& N, const double* x, double* y, double* w, int t0, int ts )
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
    ONIKA_HOST_DEVICE_FUNC inline void eqrms_t( const Dpa4View& v, const EquivariantRmsNormParams& N, const double* x, const double* w, const double* dy, double* dx, int t0, int ts )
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

    struct Dpa4BlockContext
    {
      Dpa4View v;
      Dpa4ScratchLayout y;
      double* arena = nullptr;
      const int* central_atoms = nullptr;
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

    ONIKA_HOST_DEVICE_FUNC inline void block_forward( const Dpa4BlockContext& cx, int b, double* P, int i, const double* x, double* x2 )
    {
      const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
      const Dpa4View& v = cx.v;
      const Dpa4ScratchLayout& Y = cx.y;
      const BlockView& B = v.blk[b];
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
            const FocusStreamView& Pf = v.foc[ size_t(b) * F + f ];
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
        const FocusStreamView& Pf = v.foc[ size_t(b) * F + f ];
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

    ONIKA_HOST_DEVICE_FUNC inline void block_vjp( const Dpa4BlockContext& cx, int b, double* P, int i, const double* Gout, double* dxnode )
    {
      const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
      const Dpa4View& v = cx.v;
      const Dpa4ScratchLayout& Y = cx.y;
      const BlockView& B = v.blk[b];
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
        const FocusStreamView& Pf = v.foc[ size_t(b) * F + f ];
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
          const FocusStreamView& Pf = v.foc[ size_t(b) * F + f ];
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
      const Dpa4BlockContext* cp;
      int b, q0;
      const double* X;
      double* X2;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const Dpa4BlockContext& cx = *cp;
        const int i = cx.central_atoms[ q0 + int(qq) ];
        const size_t DC = size_t( cx.v.D ) * cx.v.C;
        block_forward( cx, b, cx.arena + qq * cx.y.stride, i, X + size_t(i) * DC, X2 + size_t(i) * DC );
      }
    };

    struct ReverseFunctor
    {
      const Dpa4BlockContext* cp;
      int b, q0;
      const double* X;
      const double* G;
      double* dX1;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const Dpa4BlockContext& cx = *cp;
        const int i = cx.central_atoms[ q0 + int(qq) ];
        const size_t DC = size_t( cx.v.D ) * cx.v.C;
        double* P = cx.arena + qq * cx.y.stride;
        block_forward( cx, b, P, i, X + size_t(i) * DC, P + cx.y.x2 );
        block_vjp( cx, b, P, i, G + size_t(i) * DC, dX1 + size_t(i) * DC );
      }
    };

    // xp = pre_mix( norm(x) ), K = k( norm(xp[0]) ) of every node; yn, wn: rows of scratch
    struct NodePrepFunctor
    {
      Dpa4View v;
      int b;
      const double* X;
      double* Xp;
      double* Kn;
      double* yn;
      double* wn;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t nn ) const
      {
        const BlockView& B = v.blk[b];
        const int C = v.C, D = v.D, Wd = v.Wd, F = v.F;
        const size_t DC = size_t(D) * C, DW = size_t(D) * Wd;
        double* y = yn + nn * DC;
        eqrms( v, B.pre, X + nn * DC, y, wn + nn * ( C + 1 ), 0, 1 );
        double* xp = Xp + nn * DW;
        so3( v, v.W + B.pre_mix, C, Wd, y, xp, 0, 1 );
        for(int f = 0; f < F; f++)
        {
          const FocusStreamView& Pf = v.foc[ size_t(b) * F + f ];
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
      Dpa4View v;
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
          const FocusStreamView& Pf = v.foc[ size_t(b) * F + f ];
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
      Dpa4View v;
      int b;
      const int* central_atoms;
      const double* X;
      const double* GXp;
      const double* dX1;
      double* G;
      double* yn;
      double* wn;
      double* dn;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const BlockView& B = v.blk[b];
        const int C = v.C, D = v.D, Wd = v.Wd;
        const size_t DC = size_t(D) * C, DW = size_t(D) * Wd;
        const size_t i = size_t( central_atoms[q] );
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

    // ================================================================== stage 2: edge geometry, initial features, read-out, chain

    ONIKA_HOST_DEVICE_FUNC inline double silu( double z ) { return z / ( 1.0 + exp( -z ) ); }
    ONIKA_HOST_DEVICE_FUNC inline double dsilu( double z ) { const double s = sig( z ); return s + z * s * ( 1.0 - s ); }

    // dpa4_envelope
    ONIKA_HOST_DEVICE_FUNC inline void envelope( const double* c, int nc, double r, double rc, double& v, double& dv )
    {
      if( nc == 0 ) { v = 1.0; dv = 0.0; return; }
      const double u0 = ( rc - r ) / rc, u = u0 < 0.0 ? 0.0 : ( u0 > 1.0 ? 1.0 : u0 ), x = 1.0 - u;
      double s = c[nc - 1], ds = 0.0;
      for(int k = nc - 2; k >= 0; k--) { ds = s + x * ds; s = c[k] + x * s; }
      const double u3 = u * u * u;
      v = u3 * u * s;
      dv = ( u0 < 0.0 || u0 > 1.0 ) ? 0.0 : ( -4.0 * u3 * s + u3 * u * ds ) / rc;
    }

    // dpa4_quaternion: q, J[4][3] = dq / dv
    ONIKA_HOST_DEVICE_FUNC inline void quat_chart( const double* P, const int (*A)[3], const double (*du)[3], double eps, double* out, double (*dout)[3] )
    {
      const double s = P[0]*P[0] + P[1]*P[1] + P[2]*P[2] + P[3]*P[3] + eps*eps;
      const double nn = sqrt( s );
      for(int a = 0; a < 4; a++) out[a] = P[a] / nn;
      double dP[4][3];
      for(int a = 0; a < 4; a++) for(int b = 0; b < 3; b++)
      {
        double t = 0.0;
        for(int k = 0; k < 3; k++) t += A[a][k] * du[k][b];
        dP[a][b] = t;
      }
      for(int b = 0; b < 3; b++)
      {
        const double pd = P[0]*dP[0][b] + P[1]*dP[1][b] + P[2]*dP[2][b] + P[3]*dP[3][b];
        for(int a = 0; a < 4; a++) dout[a][b] = dP[a][b] / nn - P[a] * pd / ( nn * s );
      }
    }
    ONIKA_HOST_DEVICE_FUNC inline void quat_normalize( const double* P, const double (*dP)[3], double e, double* out, double (*dout)[3] )
    {
      const double s = P[0]*P[0] + P[1]*P[1] + P[2]*P[2] + P[3]*P[3] + e*e;
      const double nn = sqrt( s );
      for(int a = 0; a < 4; a++) out[a] = P[a] / nn;
      for(int b = 0; b < 3; b++)
      {
        const double pd = P[0]*dP[0][b] + P[1]*dP[1][b] + P[2]*dP[2][b] + P[3]*dP[3][b];
        for(int a = 0; a < 4; a++) dout[a][b] = dP[a][b] / nn - P[a] * pd / ( nn * s );
      }
    }
    ONIKA_HOST_DEVICE_FUNC inline void quaternion( const double* v, double r, double eps, double weps, double* q, double* J )
    {
      const double rr = sqrt( r * r + eps * eps );
      const double u[3] = { v[0] / rr, v[1] / rr, v[2] / rr };
      double du[3][3];
      for(int a = 0; a < 3; a++) for(int b = 0; b < 3; b++) du[a][b] = ( a == b ? 1.0 / rr : 0.0 ) - v[a] * v[b] / ( rr * rr * rr );
      const int Ap[4][3] = { {0,0,1}, {0,1,0}, {-1,0,0}, {0,0,0} };
      const int An[4][3] = { {-1,0,0}, {0,0,0}, {0,0,-1}, {0,1,0} };
      const double Pp[4] = { 1.0 + u[2], u[1], -u[0], 0.0 };
      const double Pn[4] = { -u[0], 0.0, 1.0 - u[2], u[1] };
      double qp[4], qn[4], dqp[4][3], dqn[4][3];
      quat_chart( Pp, Ap, du, eps, qp, dqp );
      quat_chart( Pn, An, du, eps, qn, dqn );
      const double t = 0.5 * ( u[2] + 1.0 );
      double w = 0.0, dw = 0.0;
      if( t >= 1.0 ) w = 1.0;
      else if( t > 0.0 )
      {
        const double fe = 2.220446049250313e-16;
        const double a = t > fe ? t : fe, bb = ( 1.0 - t ) > fe ? ( 1.0 - t ) : fe;
        const double l = exp( -1.0 / a ), rg = exp( -1.0 / bb );
        w = l / ( l + rg );
        dw = l * rg * ( 1.0 / ( a * a ) + 1.0 / ( bb * bb ) ) / ( ( l + rg ) * ( l + rg ) );
      }
      const double sg = ( qn[0]*qp[0] + qn[1]*qp[1] + qn[2]*qp[2] + qn[3]*qp[3] ) < 0.0 ? -1.0 : 1.0;
      double B[4], dB[4][3];
      for(int a = 0; a < 4; a++)
      {
        B[a] = ( 1.0 - w ) * qn[a] + w * sg * qp[a];
        for(int b = 0; b < 3; b++) dB[a][b] = ( 1.0 - w ) * dqn[a][b] + w * sg * dqp[a][b] + dw * 0.5 * du[2][b] * ( sg * qp[a] - qn[a] );
      }
      double q1[4], dq1[4][3], dq2[4][3];
      quat_normalize( B, dB, eps, q1, dq1 );
      quat_normalize( q1, dq1, weps, q, dq2 );
      for(int a = 0; a < 4; a++) for(int b = 0; b < 3; b++) J[a*3 + b] = dq2[a][b];
    }

    // dpa4_wigner: packed blocks D[0] = 1, l = 1 (9), l = 2 (25), l = 3 (49)
    ONIKA_HOST_DEVICE_FUNC inline void wigner( const Dpa4View& v, const Dpa4GeometryWeights& g, const double* q, double* Dq )
    {
      const double* W = v.W;
      const int* I = v.I;
      const double w = q[0], x = q[1], y = q[2], z = q[3];
      Dq[0] = 1.0;
      if( v.lmax < 1 ) return;
      const double R[3][3] = { { 1 - 2*(y*y + z*z), 2*(x*y - w*z), 2*(x*z + w*y) },
                               { 2*(x*y + w*z), 1 - 2*(x*x + z*z), 2*(y*z - w*x) },
                               { 2*(x*z - w*y), 2*(y*z + w*x), 1 - 2*(x*x + y*y) } };
      const int p[3] = { 1, 2, 0 };
      const double s[3] = { -1.0, -1.0, 1.0 };
      for(int a = 0; a < 3; a++) for(int b = 0; b < 3; b++) Dq[1 + a*3 + b] = R[p[a]][p[b]] * s[a] * s[b];
      if( v.lmax < 2 ) return;
      double mono[35];
      for(int m = 0; m < 35; m++) { const int* i = I + g.mono + m * 4; mono[m] = q[i[0]] * q[i[1]] * q[i[2]] * q[i[3]]; }
      for(int a = 0; a < 25; a++)
      {
        const double* c = W + g.C_l2 + a * 35;
        double t = 0.0;
        for(int m = 0; m < 35; m++) t += c[m] * mono[m];
        Dq[10 + a] = t;
      }
      if( v.lmax < 3 ) return;
      double pw[4][7];
      for(int a = 0; a < 4; a++) { pw[a][0] = 1.0; for(int k = 1; k < 7; k++) pw[a][k] = pw[a][k-1] * q[a]; }
      for(int a = 0; a < 49; a++) Dq[35 + a] = 0.0;
      for(int m = 0; m < 84; m++)
      {
        const int* i = I + g.exp_l3 + m * 4;
        const double mm = pw[0][i[0]] * pw[1][i[1]] * pw[2][i[2]] * pw[3][i[3]];
        for(int a = 0; a < 49; a++) Dq[35 + a] += W[ g.C_l3 + a * 84 + m ] * mm;
      }
    }
    // dpa4_wigner_t: dE/dq from dE/dD
    ONIKA_HOST_DEVICE_FUNC inline void wigner_t( const Dpa4View& v, const Dpa4GeometryWeights& g, const double* q, const double* G, double* gq )
    {
      const double* W = v.W;
      const int* I = v.I;
      gq[0] = gq[1] = gq[2] = gq[3] = 0.0;
      if( v.lmax < 1 ) return;
      const double w = q[0], x = q[1], y = q[2], z = q[3];
      const int p[3] = { 1, 2, 0 };
      const double s[3] = { -1.0, -1.0, 1.0 };
      double gg[3][3];
      for(int a = 0; a < 3; a++) for(int b = 0; b < 3; b++) gg[p[a]][p[b]] = G[1 + a*3 + b] * s[a] * s[b];
      gq[0] += 2.0 * ( - z * gg[0][1] + y * gg[0][2] + z * gg[1][0] - x * gg[1][2] - y * gg[2][0] + x * gg[2][1] );
      gq[1] += -4.0 * x * ( gg[1][1] + gg[2][2] ) + 2.0 * ( y * gg[0][1] + z * gg[0][2] + y * gg[1][0] - w * gg[1][2] + z * gg[2][0] + w * gg[2][1] );
      gq[2] += -4.0 * y * ( gg[0][0] + gg[2][2] ) + 2.0 * ( x * gg[0][1] + w * gg[0][2] + x * gg[1][0] + z * gg[1][2] - w * gg[2][0] + z * gg[2][1] );
      gq[3] += -4.0 * z * ( gg[0][0] + gg[1][1] ) + 2.0 * ( - w * gg[0][1] + x * gg[0][2] + w * gg[1][0] + y * gg[1][2] + x * gg[2][0] + y * gg[2][1] );
      if( v.lmax < 2 ) return;
      for(int m = 0; m < 35; m++)
      {
        double cm = 0.0;
        for(int a = 0; a < 25; a++) cm += G[10 + a] * W[ g.C_l2 + a * 35 + m ];
        const int* i = I + g.mono + m * 4;
        const double a = q[i[0]], b = q[i[1]], c = q[i[2]], d = q[i[3]];
        gq[i[0]] += cm * b * c * d;
        gq[i[1]] += cm * a * c * d;
        gq[i[2]] += cm * a * b * d;
        gq[i[3]] += cm * a * b * c;
      }
      if( v.lmax < 3 ) return;
      double pw[4][7];
      for(int a = 0; a < 4; a++) { pw[a][0] = 1.0; for(int k = 1; k < 7; k++) pw[a][k] = pw[a][k-1] * q[a]; }
      for(int m = 0; m < 84; m++)
      {
        double cm = 0.0;
        for(int a = 0; a < 49; a++) cm += G[35 + a] * W[ g.C_l3 + a * 84 + m ];
        const int* i = I + g.exp_l3 + m * 4;
        for(int a = 0; a < 4; a++)
        {
          if( i[a] == 0 ) continue;
          double t = cm * i[a] * pw[a][ i[a] - 1 ];
          for(int b = 0; b < 4; b++) if( b != a ) t *= pw[b][ i[b] ];
          gq[a] += t;
        }
      }
    }

    // per-atom scratch of the stage 2 kernels
    struct Dpa4Stage2ScratchLayout
    {
      size_t hb = 0, sh = 0, f1z = 0, f1b = 0, f2z = 0, f2b = 0, gin = 0, ghz = 0, ghb = 0, giz = 0, gib = 0;
      size_t dgg = 0, dgh = 0, dgi = 0, dg2 = 0, dr1 = 0, dh = 0, dhh = 0;
      size_t Dd = 0, film = 0, filmz = 0, filmn = 0, ft = 0, dfl = 0, Dg = 0, Ag = 0, sc = 0;
      size_t rh = 0, fus = 0, ll = 0, rr = 0, s = 0, co = 0, pair = 0, zg = 0, z = 0, y = 0, desc = 0, yh = 0, dy = 0, dd = 0, dz = 0, dco = 0;
      size_t ds = 0, dgt = 0, dp = 0, dl = 0, dr = 0, dfus = 0, dh2 = 0;
      size_t stride = 0;
    };

    inline Dpa4Stage2ScratchLayout make_layout2( const Dpa4View& v, const Dpa4GeometryWeights& g, int n )
    {
      Dpa4Stage2ScratchLayout y;
      size_t cur = 0;
      auto take = [&]( size_t& o, size_t sz ) { o = cur; cur += sz + 1; };
      const size_t N = size_t(n), C = v.C, D = v.D, K = v.K, Ch = v.Ch, Ce = v.Ce, DK = D * K, DCe = D * Ce;
      const size_t Sc = size_t( g.s_r ) + 2 * size_t( g.tdim ), Em = g.Em, Ax = g.Ax, hr = g.hr, sr = g.s_r, sgh = g.s_gh, rh = g.rhid, H = g.H;
      take( y.hb, N * hr ); take( y.sh, N * hr ); take( y.f1z, N * sr ); take( y.f1b, N * sr ); take( y.f2z, N * sr ); take( y.f2b, N * sr );
      take( y.gin, N * Sc ); take( y.ghz, N * sgh ); take( y.ghb, N * sgh ); take( y.giz, N * Em ); take( y.gib, N * Em );
      take( y.dgg, N * Em ); take( y.dgh, N * sgh ); take( y.dgi, N * Sc ); take( y.dg2, N * sr ); take( y.dr1, N * sr ); take( y.dh, N * hr ); take( y.dhh, N * hr );
      take( y.Dd, Em * Ax ); take( y.film, 2 * C ); take( y.filmz, 2 * C ); take( y.filmn, 2 * C ); take( y.ft, 2 * C ); take( y.dfl, 2 * C ); take( y.Dg, Em * Ax ); take( y.Ag, 4 * Em );
      take( y.sc, 8 );
      take( y.rh, 2 * DCe ); take( y.fus, DK * 2 * Ch ); take( y.ll, DK * rh ); take( y.rr, DK * rh ); take( y.s, rh ); take( y.co, Ch ); take( y.pair, 2 * Ch );
      take( y.zg, Ch ); take( y.z, Ch ); take( y.y, C ); take( y.desc, C ); take( y.yh, 2 * H ); take( y.dy, 2 * H ); take( y.dd, C ); take( y.dz, Ch );
      take( y.dco, Ch ); take( y.ds, rh ); take( y.dgt, Ch ); take( y.dp, 2 * Ch ); take( y.dl, DK * rh ); take( y.dr, DK * rh ); take( y.dfus, DK * 2 * Ch );
      take( y.dh2, 2 * DCe );
      y.stride = cur;
      return y;
    }

    struct Dpa4Stage2Context
    {
      Dpa4View v;
      Dpa4GeometryWeights g;
      Dpa4Stage2ScratchLayout y;
      double* arena = nullptr;
      const int* central_atoms = nullptr;
      const int* type = nullptr;
      const int* nbh = nullptr;
      const int* ecount = nullptr;
      const int64_t* offset = nullptr;
      const double* rij = nullptr;
      double *rr = nullptr, *envv = nullptr, *rbf = nullptr, *Dq = nullptr, *rf = nullptr, *gie = nullptr, *seed = nullptr, *isd = nullptr, *deg = nullptr;
      double *X0 = nullptr, *XN = nullptr, *GN = nullptr, *G0 = nullptr, *energy_atom = nullptr;
      double *GD = nullptr, *Grf = nullptr, *Genv = nullptr, *Grbf = nullptr, *Gv = nullptr, *f = nullptr, *virial_atom = nullptr;
    };

    // rt of an edge: env / |v|, env v / |v|^2 (seed_eps smoothed)
    ONIKA_HOST_DEVICE_FUNC inline void seed_rt( const Dpa4Stage2Context& cx, int64_t e, double* rt, double& inv )
    {
      const double* v = cx.rij + 3 * e;
      const double r2 = v[0]*v[0] + v[1]*v[1] + v[2]*v[2];
      inv = 1.0 / sqrt( r2 + cx.g.seed_eps * cx.g.seed_eps );
      const double s = cx.envv[e] * inv;
      rt[0] = s; rt[1] = s * v[0] * inv; rt[2] = s * v[1] * inv; rt[3] = s * v[2] * inv;
    }

    // env seed nets of the edges of atom i: f1, f2, gin, gh, gi (z values kept when zk)
    ONIKA_HOST_DEVICE_FUNC inline void seed_nets( const Dpa4Stage2Context& cx, double* P, int i, int64_t e0, int n )
    {
      const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
      const Dpa4GeometryWeights& g = cx.g;
      const double* W = cx.v.W;
      const Dpa4Stage2ScratchLayout& Y = cx.y;
      const int Sc = g.s_r + 2 * g.tdim, Em = g.Em, sr = g.s_r, sgh = g.s_gh;
      const double* Rb = cx.rbf + size_t(e0) * g.nrad;
      bgemm( false, false, n, sr, g.nrad, 1.0, Rb, g.nrad, W + g.s_r1, sr, 0.0, P + Y.f1z, sr );
      ONIKA_CU_BLOCK_SYNC();
      for(int x = tid; x < n * sr; x += Bs) P[Y.f1b + x] = g.sa[0] ? silu( P[Y.f1z + x] ) : P[Y.f1z + x];
      ONIKA_CU_BLOCK_SYNC();
      bgemm( false, false, n, sr, sr, 1.0, P + Y.f1b, sr, W + g.s_r2, sr, 0.0, P + Y.f2z, sr );
      ONIKA_CU_BLOCK_SYNC();
      for(int x = tid; x < n * sr; x += Bs) P[Y.f2b + x] = g.sa[1] ? silu( P[Y.f2z + x] ) : P[Y.f2z + x];
      ONIKA_CU_BLOCK_SYNC();
      {
        const double* td = W + g.tt + size_t( cx.type[i] ) * g.tdim;
        for(int x = tid; x < n * Sc; x += Bs)
        {
          const int k = x / Sc, a = x % Sc;
          double val;
          if( a < sr ) val = P[ Y.f2b + size_t(k) * sr + a ];
          else if( a < sr + g.tdim ) val = W[ g.tt + size_t( cx.type[ cx.nbh[e0 + k] ] ) * g.tdim + ( a - sr ) ];
          else val = td[ a - sr - g.tdim ];
          P[Y.gin + x] = val;
        }
      }
      ONIKA_CU_BLOCK_SYNC();
      bgemm( false, false, n, sgh, Sc, 1.0, P + Y.gin, Sc, W + g.s_g1, sgh, 0.0, P + Y.ghz, sgh );
      ONIKA_CU_BLOCK_SYNC();
      for(int x = tid; x < n * sgh; x += Bs) P[Y.ghb + x] = g.sa[2] ? silu( P[Y.ghz + x] ) : P[Y.ghz + x];
      ONIKA_CU_BLOCK_SYNC();
      bgemm( false, false, n, Em, sgh, 1.0, P + Y.ghb, sgh, W + g.s_g2, Em, 0.0, P + Y.giz, Em );
      ONIKA_CU_BLOCK_SYNC();
      for(int x = tid; x < n * Em; x += Bs) P[Y.gib + x] = g.sa[3] ? silu( P[Y.giz + x] ) : P[Y.giz + x];
      ONIKA_CU_BLOCK_SYNC();
    }

    // film = act( (ga^T ga[:, :Ax]) s_out ), filmn = rms halves
    ONIKA_HOST_DEVICE_FUNC inline void film_forward( const Dpa4Stage2Context& cx, double* P, const double* ga )
    {
      const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
      const Dpa4GeometryWeights& g = cx.g;
      const double* W = cx.v.W;
      const Dpa4Stage2ScratchLayout& Y = cx.y;
      const int C = cx.v.C, Em = g.Em, Ax = g.Ax;
      bgemm( true, false, Em, Ax, 4, 1.0, ga, Em, ga, Em, 0.0, P + Y.Dd, Ax );
      ONIKA_CU_BLOCK_SYNC();
      bgemm( false, false, 1, 2 * C, Em * Ax, 1.0, P + Y.Dd, Em * Ax, W + g.s_out, 2 * C, 0.0, P + Y.film, 2 * C );
      ONIKA_CU_BLOCK_SYNC();
      for(int c = tid; c < 2 * C; c += Bs) { P[Y.filmz + c] = P[Y.film + c]; if( g.sa[4] ) P[Y.film + c] = silu( P[Y.film + c] ); }
      ONIKA_CU_BLOCK_SYNC();
      const double* fl = P + Y.film;
      const double i0 = rms_inv( g.film_s, C, fl ), i1 = rms_inv( g.film_f, C, fl + C );
      for(int c = tid; c < C; c += Bs) { P[Y.filmn + c] = rms_at( W, g.film_s, i0, fl, c ); P[Y.filmn + C + c] = rms_at( W, g.film_f, i1, fl + C, c ); }
      ONIKA_CU_BLOCK_SYNC();
    }

    // edge geometry, radial features, initial node features of the central atoms
    struct InitFunctor
    {
      const Dpa4Stage2Context* cp;
      int q0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const Dpa4Stage2Context& cx = *cp;
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const Dpa4View& v = cx.v;
        const Dpa4GeometryWeights& g = cx.g;
        const Dpa4Stage2ScratchLayout& Y = cx.y;
        const double* W = v.W;
        const int* I = v.I;
        const int C = v.C, D = v.D, L = v.L, Em = g.Em, hr = g.hr;
        const size_t DC = size_t(D) * C;
        const int i = cx.central_atoms[ q0 + int(qq) ];
        const int64_t e0 = cx.offset[i];
        const int n = cx.ecount[i];
        double* P = cx.arena + qq * Y.stride;
        double* sc = P + Y.sc;
        for(int k = tid; k < n; k += Bs)
        {
          const int64_t e = e0 + k;
          const double* rv = cx.rij + 3 * e;
          const double r = sqrt( rv[0]*rv[0] + rv[1]*rv[1] + rv[2]*rv[2] + g.eps * g.eps );
          cx.rr[e] = r;
          double en, de, e7, d7;
          envelope( W + g.env_c, g.nenv, r, g.rc, en, de );
          cx.envv[e] = en;
          envelope( W + g.rbf_c, g.nrbf, r, g.rc, e7, d7 );
          double* rb = cx.rbf + size_t(e) * g.nrad;
          if( g.gauss != 0.0 ) for(int a = 0; a < g.nrad; a++) { const double dr = r - W[g.freq + a]; rb[a] = exp( g.gauss * dr * dr ) * e7; }
          else for(int a = 0; a < g.nrad; a++) { const double fr = W[g.freq + a], x = r * fr; rb[a] = fr * sin(x) / x * e7; }
          double qv[4], J[12];
          quaternion( rv, r, g.eps, g.weps, qv, J );
          wigner( v, g, qv, cx.Dq + size_t(e) * v.nDq );
        }
        ONIKA_CU_BLOCK_SYNC();
        if( tid == 0 )
        {
          double deg = 0.0;
          for(int k = 0; k < n; k++) deg += cx.envv[e0 + k] * cx.envv[e0 + k];
          cx.deg[i] = deg;
          sc[0] = 1.0 / sqrt( deg + g.deg_floor );
          cx.isd[i] = sc[0];
        }
        // radial features * envelope
        const double* Rb = cx.rbf + size_t(e0) * g.nrad;
        bgemm( false, false, n, hr, g.nrad, 1.0, Rb, g.nrad, W + g.rf1, hr, 0.0, P + Y.hb, hr );
        ONIKA_CU_BLOCK_SYNC();
        const double isd = sc[0];
        for(int x = tid; x < n * hr; x += Bs)
        {
          const int k = x / hr, a = x % hr;
          const double* hk = P + Y.hb + size_t(k) * hr;
          P[Y.sh + x] = silu( rms_at( W, g.rf_norm, rms_inv( g.rf_norm, hr, hk ), hk, a ) ) * cx.envv[e0 + k];
        }
        ONIKA_CU_BLOCK_SYNC();
        bgemm( false, false, n, L * C, hr, 1.0, P + Y.sh, hr, W + g.rf2, L * C, 0.0, cx.rf + size_t(e0) * L * C, L * C );
        ONIKA_CU_BLOCK_SYNC();
        // geometric initial embedding, l > 0
        double* gie = cx.gie + size_t(i) * DC;
        double* x0 = cx.X0 + size_t(i) * DC;
        for(int x = tid; x < int(DC); x += Bs)
        {
          if( x < C ) { gie[x] = 0.0; continue; }
          const int t = x / C - 1, c = x % C;
          const int zc = I[ g.z_col + t ], zs = I[ g.z_slot + t ];
          double s = 0.0;
          for(int k = 0; k < n; k++) s += cx.Dq[ size_t( e0 + k ) * v.nDq + zc ] * cx.rf[ size_t( e0 + k ) * L * C + size_t(zs) * C + c ];
          gie[x] = s;
          x0[x] = s * isd;
        }
        // env seed
        seed_nets( cx, P, i, e0, n );
        double* ga = cx.seed + size_t(i) * Em * 4;
        for(int x = tid; x < 4 * Em; x += Bs)
        {
          const int xx = x / Em, a = x % Em;
          double s = 0.0;
          for(int k = 0; k < n; k++)
          {
            double rt[4], inv;
            seed_rt( cx, e0 + k, rt, inv );
            s += rt[xx] * P[ Y.gib + size_t(k) * Em + a ] * isd;
          }
          ga[x] = s;
        }
        ONIKA_CU_BLOCK_SYNC();
        film_forward( cx, P, ga );
        const double* te = W + v.te + size_t( cx.type[i] ) * C;
        for(int c = tid; c < C; c += Bs) x0[c] = te[c] * ( 1.0 + g.film_scale * tanh( P[Y.filmn + c] ) ) + g.film_shift * tanh( P[Y.filmn + C + c] );
      }
    };

    // read-out and GLU fitting: energies, dE/dx of the last block
    struct ReadoutFunctor
    {
      const Dpa4Stage2Context* cp;
      int q0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const Dpa4Stage2Context& cx = *cp;
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const Dpa4View& v = cx.v;
        const Dpa4GeometryWeights& g = cx.g;
        const Dpa4Stage2ScratchLayout& Y = cx.y;
        const double* W = v.W;
        const int C = v.C, D = v.D, K = v.K, Ch = v.Ch, Ce = v.Ce, DK = D * K, rh = g.rhid, H = g.H;
        const size_t DC = size_t(D) * C;
        const int i = cx.central_atoms[ q0 + int(qq) ], ti = cx.type[i];
        double* P = cx.arena + qq * Y.stride;
        const double* x = cx.XN + size_t(i) * DC;
        double* h = P + Y.rh;
        so3( v, W + g.rlin1, C, 2 * Ce, x, h, tid, Bs );
        ONIKA_CU_BLOCK_SYNC();
        double* fus = P + Y.fus;
        double* pair = P + Y.pair;
        for(int t = tid; t < DK * Ch; t += Bs)
        {
          const int r = t / Ch, c = t % Ch, d = r / K, kk = r % K;
          fus[ size_t(r) * 2 * Ch + c ] = h[ size_t(d) * 2 * Ce + size_t(kk) * Ch + c ];
          fus[ size_t(r) * 2 * Ch + Ch + c ] = h[ size_t(d) * 2 * Ce + Ce + size_t(kk) * Ch + c ];
        }
        for(int c = tid; c < Ch; c += Bs) { pair[c] = h[c]; pair[Ch + c] = h[Ce + c]; }
        ONIKA_CU_BLOCK_SYNC();
        double* ll = P + Y.ll;
        double* rr = P + Y.rr;
        bgemm( false, false, DK, rh, 2 * Ch, 1.0, fus, 2 * Ch, W + g.rl, rh, 0.0, ll, rh );
        bgemm( false, false, DK, rh, 2 * Ch, 1.0, fus, 2 * Ch, W + g.rrw, rh, 0.0, rr, rh );
        ONIKA_CU_BLOCK_SYNC();
        double* s = P + Y.s;
        for(int c = tid; c < rh; c += Bs)
        {
          double t = 0.0;
          for(int r = 0; r < DK; r++) t += W[ g.sweight + r ] * ll[ size_t(r) * rh + c ] * rr[ size_t(r) * rh + c ];
          s[c] = t;
        }
        ONIKA_CU_BLOCK_SYNC();
        double* co = P + Y.co;
        bgemm( false, false, 1, Ch, rh, 1.0, s, rh, W + g.ro, Ch, 0.0, co, Ch );
        ONIKA_CU_BLOCK_SYNC();
        double* z = P + Y.z;
        double* zg = P + Y.zg;
        scalar_fwd( W + g.rgate, Ch, 1, co, pair, z, zg );
        double* desc = P + Y.desc;
        for(int c = tid; c < C; c += Bs)
        {
          double t = 0.0;
          for(int k = 0; k < Ch; k++) t += z[k] * W[ g.rlin2 + size_t(k) * C + c ];
          desc[c] = x[c] + t;
        }
        ONIKA_CU_BLOCK_SYNC();
        // GLU network
        double* yh = P + Y.yh;
        for(int a = tid; a < 2 * H; a += Bs)
        {
          double t = W[ g.fb + a ];
          for(int c = 0; c < C; c++) t += desc[c] * W[ g.fw + size_t(c) * 2 * H + a ];
          yh[a] = t;
        }
        ONIKA_CU_BLOCK_SYNC();
        double* dy = P + Y.dy;
        if( tid == 0 )
        {
          double e = g.fout_b;
          for(int a = 0; a < H; a++) e += yh[a] * yh[H + a] * sig( yh[H + a] ) * W[ g.fout + a ];
          cx.energy_atom[i] = e + W[ g.ebias + ti ];
        }
        for(int a = tid; a < H; a += Bs)
        {
          const double sg = sig( yh[H + a] ), fo = W[ g.fout + a ];
          dy[a] = fo * yh[H + a] * sg;
          dy[H + a] = fo * yh[a] * ( sg + yh[H + a] * sg * ( 1.0 - sg ) );
        }
        ONIKA_CU_BLOCK_SYNC();
        double* dd = P + Y.dd;
        for(int c = tid; c < C; c += Bs)
        {
          double t = 0.0;
          for(int k = 0; k < 2 * H; k++) t += dy[k] * W[ g.fw + size_t(c) * 2 * H + k ];
          dd[c] = t;
        }
        ONIKA_CU_BLOCK_SYNC();
        // read-out backward
        double* dz = P + Y.dz;
        for(int k = tid; k < Ch; k += Bs)
        {
          double t = 0.0;
          for(int c = 0; c < C; c++) t += dd[c] * W[ g.rlin2 + size_t(k) * C + c ];
          dz[k] = t;
        }
        ONIKA_CU_BLOCK_SYNC();
        double* dco = P + Y.dco;
        double* dp = P + Y.dp;
        scalar_bwd( W + g.rgate, Ch, 1, co, pair, zg, dz, dco, dp, P + Y.dgt );
        double* ds = P + Y.ds;
        for(int c = tid; c < rh; c += Bs)
        {
          double t = 0.0;
          for(int k = 0; k < Ch; k++) t += dco[k] * W[ g.ro + size_t(c) * Ch + k ];
          ds[c] = t;
        }
        ONIKA_CU_BLOCK_SYNC();
        double* dl = P + Y.dl;
        double* dr = P + Y.dr;
        for(int t = tid; t < DK * rh; t += Bs)
        {
          const double w = W[ g.sweight + t / rh ] * ds[ t % rh ];
          dl[t] = w * rr[t];
          dr[t] = w * ll[t];
        }
        ONIKA_CU_BLOCK_SYNC();
        double* dfus = P + Y.dfus;
        bgemm( false, true, DK, 2 * Ch, rh, 1.0, dl, rh, W + g.rl, rh, 0.0, dfus, 2 * Ch );
        ONIKA_CU_BLOCK_SYNC();
        bgemm( false, true, DK, 2 * Ch, rh, 1.0, dr, rh, W + g.rrw, rh, 1.0, dfus, 2 * Ch );
        ONIKA_CU_BLOCK_SYNC();
        double* dh = P + Y.dh2;
        for(int t = tid; t < DK * Ch; t += Bs)
        {
          const int r = t / Ch, c = t % Ch, d = r / K, kk = r % K;
          double a = dfus[ size_t(r) * 2 * Ch + c ], b = dfus[ size_t(r) * 2 * Ch + Ch + c ];
          if( r == 0 ) { a += dp[c]; b += dp[Ch + c]; }
          dh[ size_t(d) * 2 * Ce + size_t(kk) * Ch + c ] = a;
          dh[ size_t(d) * 2 * Ce + Ce + size_t(kk) * Ch + c ] = b;
        }
        ONIKA_CU_BLOCK_SYNC();
        double* gi = cx.GN + size_t(i) * DC;
        for(int t = tid; t < int(DC); t += Bs) gi[t] = ( t < C ? dd[t] : 0.0 ) + so3t_at( v, W + g.rlin1, C, 2 * Ce, dh, t / C, t % C );
      }
    };

    // initial features backward, geometric chain: dE/dd per edge in Gv
    struct ChainFunctor
    {
      const Dpa4Stage2Context* cp;
      int q0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const Dpa4Stage2Context& cx = *cp;
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const Dpa4View& v = cx.v;
        const Dpa4GeometryWeights& g = cx.g;
        const Dpa4Stage2ScratchLayout& Y = cx.y;
        const double* W = v.W;
        const int* I = v.I;
        const int C = v.C, D = v.D, L = v.L, Em = g.Em, Ax = g.Ax, hr = g.hr, sr = g.s_r, sgh = g.s_gh, Sc = g.s_r + 2 * g.tdim;
        const size_t DC = size_t(D) * C;
        const int i = cx.central_atoms[ q0 + int(qq) ];
        const int64_t e0 = cx.offset[i];
        const int n = cx.ecount[i];
        double* P = cx.arena + qq * Y.stride;
        double* sc = P + Y.sc;
        const double isd = cx.isd[i];
        const double* G0 = cx.G0 + size_t(i) * DC;
        const double* te = W + v.te + size_t( cx.type[i] ) * C;
        const double* ga = cx.seed + size_t(i) * Em * 4;
        // film chain
        film_forward( cx, P, ga );
        double* ft = P + Y.ft;
        double* dfl = P + Y.dfl;
        for(int c = tid; c < C; c += Bs)
        {
          const double ts = tanh( P[Y.filmn + c] ), tf = tanh( P[Y.filmn + C + c] );
          ft[c] = G0[c] * te[c] * g.film_scale * ( 1.0 - ts * ts );
          ft[C + c] = G0[c] * g.film_shift * ( 1.0 - tf * tf );
        }
        ONIKA_CU_BLOCK_SYNC();
        for(int c = tid; c < 2 * C; c += Bs) dfl[c] = 0.0;
        rms_t( W, g.film_s, C, P + Y.film, ft, 0.0, nullptr, dfl, tid, Bs );
        rms_t( W, g.film_f, C, P + Y.film + C, ft + C, 0.0, nullptr, dfl + C, tid, Bs );
        ONIKA_CU_BLOCK_SYNC();
        if( g.sa[4] ) { for(int c = tid; c < 2 * C; c += Bs) dfl[c] *= dsilu( P[Y.filmz + c] ); ONIKA_CU_BLOCK_SYNC(); }
        double* Dg = P + Y.Dg;
        bgemm( false, true, 1, Em * Ax, 2 * C, 1.0, dfl, 2 * C, W + g.s_out, 2 * C, 0.0, Dg, Em * Ax );
        ONIKA_CU_BLOCK_SYNC();
        double* Ag = P + Y.Ag;
        for(int x = tid; x < 4 * Em; x += Bs)
        {
          const int xx = x / Em, a = x % Em;
          const double* gx = ga + size_t(xx) * Em;
          double t = 0.0;
          for(int b = 0; b < Ax; b++) t += Dg[ size_t(a) * Ax + b ] * gx[b];
          if( a < Ax )
          {
            double t2 = 0.0;
            for(int e = 0; e < Em; e++) t2 += Dg[ size_t(e) * Ax + a ] * gx[e];
            t += t2;
          }
          Ag[x] = t;
        }
        ONIKA_CU_BLOCK_SYNC();
        if( tid == 0 )
        {
          double gsd = 0.0;
          for(int t = 0; t < 4 * Em; t++) gsd += Ag[t] * ga[t];
          gsd /= isd;
          const double* gs = cx.gie + size_t(i) * DC;
          for(size_t t = C; t < DC; t++) gsd += G0[t] * gs[t];
          sc[0] = gsd * ( -0.5 ) * isd * isd * isd;
        }
        seed_nets( cx, P, i, e0, n );
        const double ddeg = sc[0];
        // per edge: seed, geometric initial embedding, envelope terms
        for(int k = tid; k < n; k += Bs)
        {
          const int64_t e = e0 + k;
          const double* rv = cx.rij + 3 * e;
          const double en = cx.envv[e];
          cx.Genv[e] += ddeg * 2.0 * en;
          double rt[4], inv;
          seed_rt( cx, e, rt, inv );
          const double* gi = P + Y.gib + size_t(k) * Em;
          double rtg[4] = { 0.0, 0.0, 0.0, 0.0 };
          double* dg = P + Y.dgg + size_t(k) * Em;
          for(int a = 0; a < Em; a++) dg[a] = 0.0;
          for(int x = 0; x < 4; x++)
          {
            const double* ax = Ag + size_t(x) * Em;
            for(int a = 0; a < Em; a++) { rtg[x] += ax[a] * gi[a] * isd; dg[a] += ax[a] * rt[x] * isd; }
          }
          cx.Genv[e] += rtg[0] * inv + inv * inv * ( rtg[1]*rv[0] + rtg[2]*rv[1] + rtg[3]*rv[2] );
          const double i3 = en * inv * inv * inv, i4 = en * inv * inv;
          double* gv = cx.Gv + 3 * e;
          const double rvd = rtg[1]*rv[0] + rtg[2]*rv[1] + rtg[3]*rv[2];
          for(int x = 0; x < 3; x++) gv[x] += -rtg[0] * i3 * rv[x] + rtg[1 + x] * i4 - 2.0 * rvd * rv[x] * i4 * inv * inv;
          double* gd = cx.GD + size_t(e) * v.nDq;
          double* gr = cx.Grf + size_t(e) * L * C;
          const double* rfe = cx.rf + size_t(e) * L * C;
          const double* Dqe = cx.Dq + size_t(e) * v.nDq;
          for(int t = 0; t < D - 1; t++)
          {
            const int zc = I[ g.z_col + t ], zs = I[ g.z_slot + t ];
            const double zz = Dqe[zc];
            const double* gg = G0 + size_t( t + 1 ) * C;
            const double* rv2 = rfe + size_t(zs) * C;
            double* gs2 = gr + size_t(zs) * C;
            double sum = 0.0;
            for(int c = 0; c < C; c++) { gs2[c] += gg[c] * zz * isd; sum += gg[c] * rv2[c]; }
            gd[zc] += sum * isd;
          }
          double gen = 0.0;
          for(int t = 0; t < L * C; t++) gen += gr[t] * ( en != 0.0 ? rfe[t] / en : 0.0 );
          cx.Genv[e] += gen;
        }
        ONIKA_CU_BLOCK_SYNC();
        // seed nets backward
        double* Grb = cx.Grbf + size_t(e0) * g.nrad;
        if( g.sa[3] ) { for(int x = tid; x < n * Em; x += Bs) P[Y.dgg + x] *= dsilu( P[Y.giz + x] ); ONIKA_CU_BLOCK_SYNC(); }
        bgemm( false, true, n, sgh, Em, 1.0, P + Y.dgg, Em, W + g.s_g2, Em, 0.0, P + Y.dgh, sgh );
        ONIKA_CU_BLOCK_SYNC();
        if( g.sa[2] ) { for(int x = tid; x < n * sgh; x += Bs) P[Y.dgh + x] *= dsilu( P[Y.ghz + x] ); ONIKA_CU_BLOCK_SYNC(); }
        bgemm( false, true, n, Sc, sgh, 1.0, P + Y.dgh, sgh, W + g.s_g1, sgh, 0.0, P + Y.dgi, Sc );
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < n * sr; x += Bs)
        {
          const double d0 = P[ Y.dgi + size_t( x / sr ) * Sc + x % sr ];
          P[Y.dg2 + x] = g.sa[1] ? d0 * dsilu( P[Y.f2z + x] ) : d0;
        }
        ONIKA_CU_BLOCK_SYNC();
        bgemm( false, true, n, sr, sr, 1.0, P + Y.dg2, sr, W + g.s_r2, sr, 0.0, P + Y.dr1, sr );
        ONIKA_CU_BLOCK_SYNC();
        if( g.sa[0] ) { for(int x = tid; x < n * sr; x += Bs) P[Y.dr1 + x] *= dsilu( P[Y.f1z + x] ); ONIKA_CU_BLOCK_SYNC(); }
        bgemm( false, true, n, g.nrad, sr, 1.0, P + Y.dr1, sr, W + g.s_r1, sr, 1.0, Grb, g.nrad );
        ONIKA_CU_BLOCK_SYNC();
        // radial features = env act( rms( rbf W1 ) ) W2
        const double* Rb = cx.rbf + size_t(e0) * g.nrad;
        bgemm( false, false, n, hr, g.nrad, 1.0, Rb, g.nrad, W + g.rf1, hr, 0.0, P + Y.hb, hr );
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < n * hr; x += Bs)
        {
          const double* hk = P + Y.hb + size_t( x / hr ) * hr;
          P[Y.sh + x] = rms_at( W, g.rf_norm, rms_inv( g.rf_norm, hr, hk ), hk, x % hr );
        }
        bgemm( false, true, n, hr, L * C, 1.0, cx.Grf + size_t(e0) * L * C, L * C, W + g.rf2, L * C, 0.0, P + Y.dh, hr );
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < n * hr; x += Bs) { P[Y.dh + x] *= cx.envv[ e0 + x / hr ] * dsilu( P[Y.sh + x] ); P[Y.dhh + x] = 0.0; }
        ONIKA_CU_BLOCK_SYNC();
        for(int x = tid; x < n * hr; x += Bs)
        {
          const int k = x / hr, a = x % hr;
          rms_t( W, g.rf_norm, hr, P + Y.hb + size_t(k) * hr, P + Y.dh + size_t(k) * hr, 0.0, nullptr, P + Y.dhh + size_t(k) * hr, a, hr );
        }
        ONIKA_CU_BLOCK_SYNC();
        bgemm( false, true, n, g.nrad, hr, 1.0, P + Y.dhh, hr, W + g.rf1, hr, 1.0, Grb, g.nrad );
        ONIKA_CU_BLOCK_SYNC();
        // radial and Wigner chains to dE/dd
        for(int k = tid; k < n; k += Bs)
        {
          const int64_t e = e0 + k;
          const double* rv = cx.rij + 3 * e;
          const double r = cx.rr[e];
          double e5, d5, e7, d7;
          envelope( W + g.env_c, g.nenv, r, g.rc, e5, d5 );
          envelope( W + g.rbf_c, g.nrbf, r, g.rc, e7, d7 );
          double gr0 = cx.Genv[e] * d5;
          const double* grb = cx.Grbf + size_t(e) * g.nrad;
          if( g.gauss != 0.0 ) for(int a = 0; a < g.nrad; a++)
          {
            const double dr = r - W[g.freq + a], ra = exp( g.gauss * dr * dr );
            gr0 += grb[a] * ra * ( d7 + 2.0 * g.gauss * dr * e7 );
          }
          else for(int a = 0; a < g.nrad; a++)
          {
            const double fr = W[g.freq + a], x = r * fr, sx = sin(x), cs = cos(x);
            gr0 += grb[a] * ( fr * sx / x * d7 + fr * fr * ( cs / x - sx / ( x * x ) ) * e7 );
          }
          double qv[4], J[12], gq[4];
          quaternion( rv, r, g.eps, g.weps, qv, J );
          wigner_t( v, g, qv, cx.GD + size_t(e) * v.nDq, gq );
          double* gv = cx.Gv + 3 * e;
          for(int x = 0; x < 3; x++)
          {
            double t = gr0 * rv[x] / r;
            for(int a = 0; a < 4; a++) t += gq[a] * J[a*3 + x];
            gv[x] += t;
          }
        }
      }
    };

    // forces and 9-component virials of the central atoms and their sources (atomics)
    struct ForcesFunctor
    {
      const Dpa4Stage2Context* cp;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const Dpa4Stage2Context& cx = *cp;
        const int i = cx.central_atoms[q];
        double fi[3] = { 0, 0, 0 }, vi[9] = { 0,0,0, 0,0,0, 0,0,0 };
        const int64_t b0 = cx.offset[i];
        for(int64_t b = b0; b < b0 + cx.ecount[i]; b++)
        {
          const double* gg = cx.Gv + 3 * b;
          const double* d = cx.rij + 3 * b;
          for(int x = 0; x < 3; x++) fi[x] += gg[x];
          for(int x = 0; x < 3; x++) for(int y = 0; y < 3; y++) vi[3*x + y] += -gg[x] * d[y];
          for(int x = 0; x < 3; x++) ONIKA_CU_ATOMIC_ADD( cx.f[ 3 * size_t( cx.nbh[b] ) + x ], -gg[x] );
        }
        for(int x = 0; x < 3; x++) ONIKA_CU_ATOMIC_ADD( cx.f[ 3 * size_t(i) + x ], fi[x] );
        for(int x = 0; x < 9; x++) ONIKA_CU_ATOMIC_ADD( cx.virial_atom[ 9 * size_t(i) + x ], vi[x] );
      }
    };

    // ------------------------------------------------------------------ the accelerator of dpa4_compute

    struct Dpa4Buffers
    {
      Dpa4DeviceModel model;
      const DPA4Model* built_for = nullptr;
      CudaMMVector<double> arena, yn, wn, dn;
      CudaMMVector<Dpa4BlockContext> ctx;
      CudaMMVector<double> arena2;
      CudaMMVector<Dpa4Stage2Context> gctx;
    };

    // grows with 25% headroom: managed arrays are value-initialized on the host when they grow, then migrate to the device
    template<class T> inline void grow_h( CudaMMVector<T>& v, size_t n ) { if( v.size() < n ) v.resize( n + n / 4 ); }

    template<class LaunchT>
    struct Dpa4DeviceAccel : public DPA4Accel
    {
      Dpa4Buffers& S;
      const LaunchT& pec;
      const DPA4Model& M;
      double scratch_gb = 1.0;
      Dpa4ScratchLayout lay;
      std::vector<int> cuts;

      Dpa4DeviceAccel( Dpa4Buffers& s, const LaunchT& p, const DPA4Model& m, double gb ) : S( s ), pec( p ), M( m ), scratch_gb( gb )
      {
        if( S.built_for != &M ) { S.model.build( M ); S.built_for = &M; }
      }
      bool ok() const { return S.model.ok; }

      const Dpa4BlockContext* ctx( DPA4Buffers& BB ) const
      {
        if( S.ctx.empty() ) S.ctx.resize( 1 );
        Dpa4BlockContext& c = S.ctx[0];
        c.v = S.model.v; c.y = lay; c.arena = S.arena.data();
        c.central_atoms = BB.c.flat.central_atoms.data(); c.type = BB.c.flat.type.data(); c.offset = BB.c.flat.offset.data(); c.nbh = BB.c.flat.nbh.data();
        c.ecount = BB.ecount.data(); c.rf = BB.rf.data(); c.Dq = BB.Dq.data(); c.envv = BB.envv.data();
        c.Xp = BB.Xp.data(); c.Kn = BB.Kn.data(); c.GD = BB.GD.data(); c.Grf = BB.Grf.data(); c.Genv = BB.Genv.data();
        c.GXp = BB.GXp.data(); c.GKn = BB.GKn.data();
        return S.ctx.data();
      }

      void node_prep( int b, DPA4Buffers& BB, size_t n_nodes )
      {
        const Dpa4View& v = S.model.v;
        const size_t DC = size_t( v.D ) * v.C, DW = size_t( v.D ) * v.Wd;
        grow_h( BB.Xp, n_nodes * DW ); grow_h( BB.Kn, n_nodes * v.Wd );
        grow_h( S.yn, n_nodes * DC ); grow_h( S.wn, n_nodes * ( v.C + 1 ) ); grow_h( S.dn, n_nodes * std::max( DC, size_t( v.Wd ) ) );
        pec.flat( n_nodes, NodePrepFunctor{ v, b, BB.X[b].data(), BB.Xp.data(), BB.Kn.data(), S.yn.data(), S.wn.data() }, "dpa4_node_prep" );
      }

      // scratch layouts for the most kept neighbors, chunks of atoms within dpa3_scratch_gb
      Dpa4Stage2ScratchLayout lay2;
      std::vector<int> cuts2;
      static void make_cuts( size_t stride, int n_central, double gb, std::vector<int>& cu, CudaMMVector<double>& arena )
      {
        const size_t per = std::max( size_t(1), size_t( gb * 1e9 / 8.0 ) / stride );
        cu.clear();
        for(size_t q = 0; q < size_t(n_central); q += per) cu.push_back( int(q) );
        cu.push_back( n_central );
        grow_h( arena, std::min( per, size_t( std::max( n_central, 1 ) ) ) * stride + 1 );
      }
      void setup( DPA4Buffers& BB, int n_central )
      {
        int nmax = 0, nlm = 0;
        for(int q = 0; q < n_central; q++) nmax = std::max( nmax, BB.ecount[ BB.c.flat.central_atoms[q] ] );
        for(const auto& P : M.blocks) nlm = std::max( nlm, int( P.foc[0].lin0.size() ) );
        lay = make_layout( S.model.v, nlm, nmax );
        make_cuts( lay.stride, n_central, scratch_gb, cuts, S.arena );
        lay2 = make_layout2( S.model.v, S.model.g, nmax );
        make_cuts( lay2.stride, n_central, scratch_gb, cuts2, S.arena2 );
      }
      const Dpa4Stage2Context* gctx( DPA4Buffers& BB, size_t n_nodes )
      {
        const Dpa4View& v = S.model.v;
        const size_t DC = size_t( v.D ) * v.C;
        const int NB = int( M.blocks.size() );
        if( S.gctx.empty() ) S.gctx.resize( 1 );
        Dpa4Stage2Context& c = S.gctx[0];
        c.v = v; c.g = S.model.g; c.y = lay2; c.arena = S.arena2.data();
        c.central_atoms = BB.c.flat.central_atoms.data(); c.type = BB.c.flat.type.data(); c.nbh = BB.c.flat.nbh.data(); c.ecount = BB.ecount.data();
        c.offset = BB.c.flat.offset.data(); c.rij = BB.c.flat.rij.data();
        c.rr = BB.rr.data(); c.envv = BB.envv.data(); c.rbf = BB.rbf.data(); c.Dq = BB.Dq.data(); c.rf = BB.rf.data(); c.gie = BB.gie.data();
        c.seed = BB.seed.data(); c.isd = BB.isd.data(); c.deg = BB.deg.data();
        c.X0 = BB.X[0].data(); c.XN = BB.X[NB].data(); c.GN = BB.G[NB].data(); c.G0 = BB.G[0].data(); c.energy_atom = BB.energy_atom.data();
        c.GD = BB.GD.data(); c.Grf = BB.Grf.data(); c.Genv = BB.Genv.data(); c.Grbf = BB.Grbf.data(); c.Gv = BB.Gv.data();
        c.f = BB.f.data(); c.virial_atom = BB.virial_atom.data();
        (void) DC; (void) n_nodes;
        return S.gctx.data();
      }
      void zero( CudaMMVector<double>& a, size_t n ) { grow_h( a, n + 1 ); pec.flat( n, dpa3_gpu::ZeroFunctor{ a.data() }, "dpa4_zero" ); }

      bool init_stage( DPA4Buffers& BB, int n_central, size_t n_nodes ) override final
      {
        const Dpa4View& v = S.model.v;
        const Dpa4GeometryWeights& g = S.model.g;
        const size_t DC = size_t( v.D ) * v.C, nb = size_t( BB.c.flat.offset[n_nodes] ), LC = size_t( v.L ) * v.C;
        const int NB = int( M.blocks.size() );
        setup( BB, n_central );
        grow_h( BB.rr, nb + 1 ); grow_h( BB.envv, nb + 1 ); grow_h( BB.rbf, nb * g.nrad + 1 ); grow_h( BB.Dq, nb * v.nDq + 1 );
        grow_h( BB.rf, nb * LC + 1 );
        zero( BB.GD, nb * v.nDq ); zero( BB.Grf, nb * LC ); zero( BB.Genv, nb ); zero( BB.Grbf, nb * g.nrad ); zero( BB.Gv, 3 * nb );
        grow_h( BB.isd, n_nodes + 1 ); grow_h( BB.deg, n_nodes + 1 );
        grow_h( BB.seed, n_nodes * size_t( g.Em ) * 4 + 1 ); grow_h( BB.gie, n_nodes * DC + 1 );
        if( int( BB.X.size() ) < NB + 1 ) BB.X.resize( NB + 1 );
        if( int( BB.G.size() ) < NB + 1 ) BB.G.resize( NB + 1 );
        for(auto& x : BB.X) grow_h( x, n_nodes * DC + 1 );
        zero( BB.X[0], n_nodes * DC );
        const Dpa4Stage2Context* c = gctx( BB, n_nodes );
        for(size_t k = 0; k + 1 < cuts2.size(); k++) pec.block( size_t( cuts2[k+1] - cuts2[k] ), InitFunctor{ c, cuts2[k] }, "dpa4_init" );
        return true;
      }

      bool readout_stage( DPA4Buffers& BB, int n_central, size_t n_nodes ) override final
      {
        const Dpa4View& v = S.model.v;
        const size_t DC = size_t( v.D ) * v.C;
        const int NB = int( M.blocks.size() );
        zero( BB.energy_atom, n_nodes );
        zero( BB.G[NB], n_nodes * DC );
        const Dpa4Stage2Context* c = gctx( BB, n_nodes );
        for(size_t k = 0; k + 1 < cuts2.size(); k++) pec.block( size_t( cuts2[k+1] - cuts2[k] ), ReadoutFunctor{ c, cuts2[k] }, "dpa4_readout" );
        (void) n_central;
        return true;
      }

      bool chain_stage( DPA4Buffers& BB, int n_central, size_t n_nodes ) override final
      {
        zero( BB.f, 3 * n_nodes );
        zero( BB.virial_atom, 9 * n_nodes );
        const Dpa4Stage2Context* c = gctx( BB, n_nodes );
        for(size_t k = 0; k + 1 < cuts2.size(); k++) pec.block( size_t( cuts2[k+1] - cuts2[k] ), ChainFunctor{ c, cuts2[k] }, "dpa4_chain" );
        pec.flat( size_t(n_central), ForcesFunctor{ c }, "dpa4_forces" );
        return true;
      }

      void forward_block( int b, DPA4Buffers& BB, int n_central, size_t n_nodes ) override final
      {
        (void) n_central;
        node_prep( b, BB, n_nodes );
        const Dpa4BlockContext* c = ctx( BB );
        for(size_t k = 0; k + 1 < cuts.size(); k++)
        {
          pec.block( size_t( cuts[k+1] - cuts[k] ), ForwardFunctor{ c, b, cuts[k], BB.X[b].data(), BB.X[b+1].data() }, "dpa4_forward" );
        }
      }

      void reverse_block( int b, DPA4Buffers& BB, int, size_t n_nodes ) override final
      {
        const Dpa4View& v = S.model.v;
        const size_t DC = size_t( v.D ) * v.C, DW = size_t( v.D ) * v.Wd;
        node_prep( b, BB, n_nodes );
        grow_h( BB.GXp, n_nodes * DW ); grow_h( BB.GKn, n_nodes * v.Wd ); grow_h( BB.dX1, n_nodes * DC );
        pec.flat( n_nodes * DW, dpa3_gpu::ZeroFunctor{ BB.GXp.data() }, "dpa4_zero" );
        pec.flat( n_nodes * v.Wd, dpa3_gpu::ZeroFunctor{ BB.GKn.data() }, "dpa4_zero" );
        const Dpa4BlockContext* c = ctx( BB );
        for(size_t k = 0; k + 1 < cuts.size(); k++)
        {
          pec.block( size_t( cuts[k+1] - cuts[k] ), ReverseFunctor{ c, b, cuts[k], BB.X[b].data(), BB.G[b+1].data(), BB.dX1.data() }, "dpa4_reverse" );
        }
        pec.flat( n_nodes, FoldFunctor{ v, b, BB.Xp.data(), BB.GKn.data(), BB.GXp.data(), S.dn.data() }, "dpa4_fold" );
      }

      void reverse_input( int b, DPA4Buffers& BB, int n_central, size_t n_nodes ) override final
      {
        const Dpa4View& v = S.model.v;
        const size_t DC = size_t( v.D ) * v.C;
        grow_h( BB.G[b], n_nodes * DC );
        pec.flat( n_nodes * DC, dpa3_gpu::ZeroFunctor{ BB.G[b].data() }, "dpa4_zero" );
        pec.flat( size_t(n_central), InputFunctor{ v, b, BB.c.flat.central_atoms.data(), BB.X[b].data(), BB.GXp.data(), BB.dX1.data(), BB.G[b].data(),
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
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa4_gpu::InitFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa4_gpu::ReadoutFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa4_gpu::ChainFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa4_gpu::ForcesFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

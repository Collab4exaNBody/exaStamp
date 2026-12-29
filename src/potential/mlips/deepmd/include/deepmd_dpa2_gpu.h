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

// DPA2 repformers (deepmd_dpa2.h) on the GPU: the phases of dpa2_compute as onika kernels, one block of threads per
// central atom, the formulas and order of dpa2_layer_forward / dpa2_layer_vjp. Passes A and C (repinit and three-body
// descriptors, deepmd_force.cu) stay on the host and exchange D0 / dE/dD0 with these kernels through unified memory.
//   geometry : DPA3's (no angle edges): the nnei nearest bonds, switch, normalized rows h2 and s
//   init     : g1 of layer 0 = act( T D0 + Tt tebd ) (z0 kept), g2 of layer 0 = act( Wg2 s ) per edge
//   forward  : per layer, g1 (all atoms, ghosts exchanged between layers) and the per-edge g2 (stored for every layer)
//   fitting  : DPA3's kernel on the last g1
//   reverse  : per layer from the top, the layer forward again, then its vector-Jacobian product: dE/dg1 of the atom and
//              its neighbours (atomics, ghosts folded between layers), dE/dg2 of the layer inputs, geometry gradients
//   dE/dD0   : T^T ( dE/dg1_0 act'(z0) ) for pass C; forces of the repformers, energies, virials into the grid

#include "deepmd_dpa2.h"
#include "deepmd_dpa3_gpu.h"

namespace exaStamp
{
  namespace dpa2_gpu
  {
    using onika::memory::CudaMMVector;
    using dpa3_gpu::Dpa3View;
    using dpa3_gpu::act_fdf;
    using dpa3_gpu::bias;
    using dpa3_gpu::wt;

    // ------------------------------------------------------------------ device view of the model

    struct Dpa2LayerWeights
    {
      DPA3Lin linear1, linear2, self_mlp, proj, mapqk, mapv, head_map;
      size_t lnw = 0, lnb = 0;
      double lneps = 1e-5;
      int chnnl2 = 0, attn = 0, ng1res = 0;
      size_t g1_res[4] = { 0, 0, 0, 0 }, g2_res[2] = { 0, 0 };
    };

    struct Dpa2View
    {
      Dpa3View b;                         // weights W, activation, geometry parameters (rc, rs, nnei, davg, dstd, switch)
      const Dpa2LayerWeights* L = nullptr;
      DPA3Lin g2_embd, shape, tebd_tr;
      const double* tebd = nullptr;
      int tdim = 0, g1d = 0, g2d = 0, ax = 0, nnei = 0, nh = 0, hid = 0, dim0 = 0, NL = 0, dm = 0, pw = 0;
      int out_conv = 1, out_mlp = 1, conv = 1, grrg = 1, drrd = 1, gate = 1, concat = 0, has_shape = 0, has_tebd_tr = 0, any_attn = 0;
      double s_sym = 1.0, shift = 20.0;
    };

    struct Dpa2DeviceModel
    {
      CudaMMVector<double> W, tebd, davg, dstd;
      CudaMMVector<Dpa2LayerWeights> layers;
      Dpa2View v;
      void build( const DPA2Model& M )
      {
        const DPA3Model& m = M.base;
        W.assign( m.W.begin(), m.W.end() );
        tebd.assign( M.tebd.begin(), M.tebd.end() );
        davg.assign( M.davg.begin(), M.davg.end() );
        dstd.assign( M.dstd.begin(), M.dstd.end() );
        std::vector<Dpa2LayerWeights> ls;
        for(const auto& P : M.layers)
        {
          Dpa2LayerWeights d;
          d.linear1 = P.linear1; d.linear2 = P.linear2; d.self_mlp = P.self_mlp; d.proj = P.proj; d.mapqk = P.mapqk; d.mapv = P.mapv;
          d.head_map = P.head_map; d.lnw = P.lnw; d.lnb = P.lnb; d.lneps = P.lneps; d.chnnl2 = P.chnnl2; d.attn = P.attn;
          if( P.g1_res.size() > 4 || P.g2_res.size() > 2 ) fatal_error() << "DPA2 GPU: unexpected number of residual weights" << std::endl;
          d.ng1res = int( P.g1_res.size() );
          for(size_t u=0;u<P.g1_res.size();u++) d.g1_res[u] = P.g1_res[u];
          for(size_t u=0;u<P.g2_res.size();u++) d.g2_res[u] = P.g2_res[u];
          ls.push_back( d );
          if( P.attn ) v.any_attn = 1;
        }
        layers.assign( ls.begin(), ls.end() );
        Dpa3View& b = v.b;
        b.W = W.data(); b.davg = davg.data(); b.dstd = dstd.data(); b.tebd = tebd.data();
        b.nnei = M.nnei; b.asel = 0; b.arc = 0.0; b.ars = 0.0;
        b.rc = M.rc; b.rs = M.rs; b.prot = M.prot;
        b.exp_sw = m.exp_sw; b.act = m.act; b.act_T = m.act_T; b.act_slope = m.act_slope; b.act_const = m.act_const;
        v.L = layers.data();
        v.g2_embd = M.g2_embd; v.shape = M.shape; v.tebd_tr = M.tebd_tr; v.tebd = tebd.data();
        v.has_shape = M.shape.valid(); v.has_tebd_tr = M.tebd_tr.valid();
        v.tdim = M.tdim; v.g1d = M.g1d; v.g2d = M.g2d; v.ax = M.axis; v.nnei = M.nnei; v.nh = M.nh; v.hid = M.hid; v.dim0 = M.dim0;
        v.NL = int( M.layers.size() );
        v.out_conv = M.out_conv; v.out_mlp = M.out_mlp; v.conv = M.conv; v.grrg = M.grrg; v.drrd = M.drrd; v.gate = M.gate;
        v.concat = M.concat_tebd; v.s_sym = M.s_sym; v.shift = M.shift;
        v.dm = ( M.out_mlp ? 0 : M.g1d ) + ( M.conv && !M.out_conv ? M.g2d : 0 ) + ( M.grrg ? M.axis * M.g2d : 0 ) + ( M.drrd ? M.axis * M.g1d : 0 );
        v.pw = M.out_conv ? M.g1d : M.g2d;
      }
    };

    // ------------------------------------------------------------------ per-atom data and scratch

    struct Dpa2Atoms
    {
      const int* central_atoms;
      const int* type;
      const int64_t* eoff;    // [n_central+1] edges
      const int64_t* poff;    // [n_central+1] edge pairs (n^2 when a layer has attention, else 0)
      const int* ej;
      const double *w, *h2, *s;
      int64_t E, P;
    };

    struct Dpa2ScratchSizes
    {
      double* XE = nullptr; double* XP = nullptr; double* XA = nullptr;
      int64_t e0 = 0, p0 = 0; int q0 = 0;
      int ke = 0, kp = 0, ka = 0;
    };

    inline void scratch_sizes( const Dpa2View& v, int& ke, int& kp, int& ka )
    {
      const int g1d = v.g1d, g2d = v.g2d, pw = v.pw, nq = v.hid * 2 * v.nh, nv = g2d * v.nh, dm = v.dm;
      ke = 2*pw + 6*g2d + 2*nq + 4*nv + 2 + g1d;
      kp = 2 * v.nh + 3;
      ka = 13*g1d + 2*pw + 6*g2d + 2*dm;
    }

    struct Dpa2ScratchPtrs
    {
      // edges
      double *P, *a2, *d2, *qk, *vv, *out, *zh, *xh, *sig, *dP, *dzt, *dout, *dv, *dqk, *t, *dgg1;
      // pairs
      double *L0, *Ab, *dA, *dS, *dHH;
      // atom
      double *a_self, *d_self, *c, *hg2, *hg1, *mlp, *a1, *d1, *dg1_in, *du, *dc, *dz1, *dmlp, *dM2, *dM1;
    };

    ONIKA_HOST_DEVICE_FUNC inline Dpa2ScratchPtrs atom_ptr( const Dpa2View& v, const Dpa2ScratchSizes& sc, int q, int64_t e0, int n, int64_t p0, int64_t np )
    {
      const int g1d = v.g1d, g2d = v.g2d, pw = v.pw, nq = v.hid * 2 * v.nh, nv = g2d * v.nh, dm = v.dm, nh = v.nh;
      Dpa2ScratchPtrs p;
      double* x = sc.XE + ( e0 - sc.e0 ) * sc.ke;
      auto take = [&]( double*& dst, int64_t cnt ) { dst = x; x += cnt; };
      take( p.P, n*pw ); take( p.a2, n*g2d ); take( p.d2, n*g2d ); take( p.qk, n*nq ); take( p.vv, n*nv ); take( p.out, n*nv );
      take( p.zh, n*g2d ); take( p.xh, n*g2d ); take( p.sig, n ); take( p.dP, n*pw ); take( p.dzt, n*g2d ); take( p.dout, n*nv );
      take( p.dv, n*nv ); take( p.dqk, n*nq ); take( p.t, n ); take( p.dgg1, n*g1d );
      x = sc.XP + ( p0 - sc.p0 ) * sc.kp;
      take( p.L0, nh*np ); take( p.Ab, nh*np ); take( p.dA, np ); take( p.dS, np ); take( p.dHH, np );
      x = sc.XA + int64_t( q - sc.q0 ) * sc.ka;
      take( p.a_self, g1d ); take( p.d_self, g1d ); take( p.c, pw ); take( p.hg2, 3*g2d ); take( p.hg1, 3*g1d ); take( p.mlp, dm );
      take( p.a1, g1d ); take( p.d1, g1d ); take( p.dg1_in, g1d ); take( p.du, g1d ); take( p.dc, pw ); take( p.dz1, g1d );
      take( p.dmlp, dm ); take( p.dM2, 3*g2d ); take( p.dM1, 3*g1d );
      return p;
    }

#   define D2_SYNC() ONIKA_CU_BLOCK_SYNC()
#   define D2_FOR(x, cnt) for(int64_t x = tid; x < int64_t(cnt); x += Bs)

    // ------------------------------------------------------------------ init

    // g1 of layer 0 of the central atoms (thread per value): z0 = T D0 (+ Tt tebd), N0 = act(z0)
    struct InitG1Functor
    {
      Dpa2View v;
      const int* central_atoms;
      const int* type;
      const double* D0;
      double* z0;
      double* N0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const
      {
        const size_t q = x / v.g1d; const int c = int( x % v.g1d );
        const int i = central_atoms[q];
        const double* d0 = D0 + size_t(i) * v.dim0;
        double z = 0.0;
        if( v.has_shape ) { for(int k=0;k<v.shape.nin;k++) z += d0[k] * wt( v.b, v.shape, k, c ); }
        else z = d0[c];
        if( v.has_tebd_tr ) { const double* tb = v.tebd + size_t( type[i] ) * v.tdim; for(int k=0;k<v.tebd_tr.nin;k++) z += tb[k] * wt( v.b, v.tebd_tr, k, c ); }
        z0[ size_t(i) * v.g1d + c ] = z;
        double a, d;
        act_fdf( v.b, z, a, d );
        N0[ size_t(i) * v.g1d + c ] = a;
      }
    };

    // g2 of layer 0 (thread per edge value)
    struct InitG2Functor
    {
      Dpa2View v;
      const double* s;
      double* G20;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const
      {
        const size_t k = x / v.g2d; const int c = int( x % v.g2d );
        const double z = bias( v.b, v.g2_embd, c ) + s[k] * wt( v.b, v.g2_embd, 0, c );
        double a, d;
        act_fdf( v.b, z, a, d );
        G20[x] = a;
      }
    };

    // dE/dD0 = T^T ( dE/dg1_0 act'(z0) ) of the central atoms (thread per value)
    struct DescriptorGradFunctor
    {
      Dpa2View v;
      const int* central_atoms;
      const double* G0;
      const double* z0;
      double* dD0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const
      {
        const size_t q = x / v.dim0; const int k = int( x % v.dim0 );
        const int i = central_atoms[q];
        const double* g = G0 + size_t(i) * v.g1d;
        const double* z = z0 + size_t(i) * v.g1d;
        double s = 0.0;
        if( v.has_shape )
        {
          for(int o=0;o<v.g1d;o++) { double a, d; act_fdf( v.b, z[o], a, d ); s += wt( v.b, v.shape, k, o ) * ( g[o] * d ); }
        }
        else if( k < v.g1d ) { double a, d; act_fdf( v.b, z[k], a, d ); s = g[k] * d; }
        dD0[ size_t(i) * v.dim0 + k ] = s;
      }
    };

    // ------------------------------------------------------------------ one layer of one atom (block)

    ONIKA_HOST_DEVICE_FUNC inline double hh_of( const Dpa2Atoms& A, int64_t e0, int a, int b )
    {
      const double* x = A.h2 + 3*(e0+a); const double* y = A.h2 + 3*(e0+b);
      return x[0]*y[0] + x[1]*y[1] + x[2]*y[2];
    }

    // forward of layer l; out_g1 / out_g2: outputs (nullptr: not written)
    ONIKA_HOST_DEVICE_FUNC inline void layer_forward( const Dpa2View& v, int l, const Dpa2Atoms& A, int64_t e0, int n,
                                                      const double* g1, const double* Nl, const double* g2,
                                                      const Dpa2ScratchPtrs& P, double* out_g1, double* out_g2, int Bs, int tid )
    {
      const Dpa3View& b = v.b;
      const Dpa2LayerWeights& L = v.L[l];
      const int g1d = v.g1d, g2d = v.g2d, ax = v.ax, nh = v.nh, hid = v.hid, pw = v.pw;
      const int nq = hid * 2 * nh, nv = g2d * nh;
      const double* W = b.W;
      // self mlp, conv products, symmetrization sums
      D2_FOR( x, ( v.out_mlp ? g1d : 0 ) + ( v.conv ? int64_t(n) * pw : 0 ) + ( v.grrg ? 3*g2d : 0 ) + ( v.drrd ? 3*g1d : 0 ) )
      {
        int64_t y = x;
        if( v.out_mlp ) { if( y < g1d ) { double z = bias( b, L.self_mlp, int(y) ); for(int i=0;i<g1d;i++) z += g1[i] * wt( b, L.self_mlp, i, int(y) );
                                          act_fdf( b, z, P.a_self[y], P.d_self[y] ); continue; } y -= g1d; }
        if( v.conv )
        {
          if( y < int64_t(n) * pw )
          {
            const int k = int( y / pw ), c = int( y % pw );
            double z = 0.0;
            if( v.out_conv ) { const double* x2 = g2 + size_t(k) * g2d; for(int i=0;i<g2d;i++) z += x2[i] * wt( b, L.proj, i, c ); }
            else { const double* nj = Nl + size_t( A.ej[e0+k] ) * g1d; for(int i=0;i<g1d;i++) z += nj[i] * wt( b, L.proj, i, c ); }
            P.P[y] = z;
            continue;
          }
          y -= int64_t(n) * pw;
        }
        if( v.grrg ) { if( y < 3*g2d ) { const int xx = int( y / g2d ), c = int( y % g2d ); double s = 0.0;
                                         for(int k=0;k<n;k++) s += A.h2[3*(e0+k)+xx] * ( A.w[e0+k] * v.s_sym ) * g2[size_t(k)*g2d + c];
                                         P.hg2[y] = s; continue; } y -= 3*g2d; }
        {
          const int xx = int( y / g1d ), c = int( y % g1d ); double s = 0.0;
          for(int k=0;k<n;k++) s += A.h2[3*(e0+k)+xx] * ( A.w[e0+k] * v.s_sym ) * Nl[ size_t( A.ej[e0+k] ) * g1d + c ];
          P.hg1[y] = s;
        }
      }
      D2_SYNC();
      // linear1 input: [ g1 (if not out_mlp), conv (if not out_conv), grrg, drrd ]; conv sum
      {
        const int o_conv = v.out_mlp ? 0 : g1d;
        const int o_grrg = o_conv + ( v.conv && !v.out_conv ? g2d : 0 );
        const int o_drrd = o_grrg + ( v.grrg ? ax * g2d : 0 );
        D2_FOR( x, ( v.out_mlp ? 0 : g1d ) + ( v.conv ? pw : 0 ) + ( v.grrg ? ax*g2d : 0 ) + ( v.drrd ? ax*g1d : 0 ) )
        {
          int64_t y = x;
          if( !v.out_mlp ) { if( y < g1d ) { P.mlp[y] = g1[y]; continue; } y -= g1d; }
          if( v.conv )
          {
            if( y < pw )
            {
              const int c = int(y);
              double s = 0.0;
              for(int k=0;k<n;k++)
              {
                const double f = A.w[e0+k] / v.nnei;
                const double xk = v.out_conv ? Nl[ size_t( A.ej[e0+k] ) * g1d + c ] : g2[size_t(k)*g2d + c];
                s += P.P[size_t(k)*pw + c] * xk * f;
              }
              P.c[c] = s;
              if( !v.out_conv ) P.mlp[o_conv + c] = s;
              continue;
            }
            y -= pw;
          }
          const double* M; int width, off;
          if( v.grrg && y < ax*g2d ) { M = P.hg2; width = g2d; off = o_grrg; }
          else { if( v.grrg ) y -= ax*g2d; M = P.hg1; width = g1d; off = o_drrd; }
          const int a = int( y / width ), c = int( y % width );
          P.mlp[off + y] = ( M[a] * M[c] + M[width + a] * M[width + c] + M[2*width + a] * M[2*width + c] ) / 3.0;
        }
      }
      D2_SYNC();
      // linear1, linear2, attention maps
      D2_FOR( x, g1d + ( L.chnnl2 ? int64_t(n) * g2d : 0 ) + ( L.attn ? int64_t(n) * ( nq + nv ) : 0 ) )
      {
        int64_t y = x;
        if( y < g1d ) { double z = bias( b, L.linear1, int(y) ); for(int i=0;i<v.dm;i++) z += P.mlp[i] * wt( b, L.linear1, i, int(y) );
                        act_fdf( b, z, P.a1[y], P.d1[y] ); continue; }
        y -= g1d;
        if( L.chnnl2 )
        {
          if( y < int64_t(n) * g2d )
          {
            const int k = int( y / g2d ), c = int( y % g2d );
            double z = W[L.linear2.b + c];
            for(int i=0;i<g2d;i++) z += g2[size_t(k)*g2d + i] * wt( b, L.linear2, i, c );
            act_fdf( b, z, P.a2[y], P.d2[y] );
            continue;
          }
          y -= int64_t(n) * g2d;
        }
        const int k = int( y / ( nq + nv ) ), c = int( y % ( nq + nv ) );
        const double* x2 = g2 + size_t(k) * g2d;
        double z = 0.0;
        if( c < nq ) { for(int i=0;i<g2d;i++) z += x2[i] * wt( b, L.mapqk, i, c ); P.qk[size_t(k)*nq + c] = z; }
        else { const int cv = c - nq; for(int i=0;i<g2d;i++) z += x2[i] * wt( b, L.mapv, i, cv ); P.vv[size_t(k)*nv + cv] = z; }
      }
      D2_SYNC();
      // g1 and g2 outputs (g2 before the attention term)
      if( out_g1 != nullptr )
      {
        D2_FOR( c, g1d )
        {
          double o = g1[c];
          int u = 0;
          if( v.out_mlp && u < L.ng1res ) { o += W[L.g1_res[u] + c] * P.a_self[c]; ++u; }
          if( v.conv && v.out_conv && u < L.ng1res ) { o += W[L.g1_res[u] + c] * P.c[c]; ++u; }
          if( u < L.ng1res ) o += W[L.g1_res[u] + c] * P.a1[c];
          out_g1[c] = o;
        }
        D2_FOR( x, int64_t(n) * g2d ) out_g2[x] = L.chnnl2 ? g2[x] + W[L.g2_res[0] + x % g2d] * P.a2[x] : g2[x];
      }
      if( !L.attn ) return;
      // attention, head by head
      const int64_t nn2 = int64_t(n) * n;
      const int npad = v.nnei - n;
      const double ish = 1.0 / sqrt( double(hid) ), is3 = 1.0 / sqrt( 3.0 );
      for(int h=0;h<nh;h++)
      {
        double* L0 = P.L0 + h * nn2;
        double* Ab = P.Ab + h * nn2;
        D2_FOR( x, nn2 )
        {
          const int a = int( x / n ), bb = int( x % n );
          const double* qa = P.qk + size_t(a) * nq;
          const double* kb = P.qk + size_t(bb) * nq;
          double s = 0.0;
          for(int c=0;c<hid;c++) s += qa[c*2*nh + h] * kb[c*2*nh + nh + h];
          const double l0 = ish * s;
          L0[x] = l0;
          const double ww = A.w[e0+a] * A.w[e0+bb];
          Ab[x] = v.gate ? ( l0 * hh_of( A, e0, a, bb ) + v.shift ) * ww - v.shift : ( l0 + v.shift ) * ww - v.shift;
        }
        D2_SYNC();
        D2_FOR( a, n )
        {
          double* r = Ab + a * n;
          double mx = npad > 0 ? -v.shift : -1e300;
          for(int bb=0;bb<n;bb++) mx = r[bb] > mx ? r[bb] : mx;
          for(int bb=0;bb<n;bb++) r[bb] = exp( r[bb] - mx );
          double z = npad > 0 ? npad * exp( -v.shift - mx ) : 0.0;
          for(int bb=0;bb<n;bb++) z += r[bb];
          const double iz = 1.0 / z;
          for(int bb=0;bb<n;bb++) r[bb] *= iz;
        }
        D2_SYNC();
        D2_FOR( x, int64_t(n) * g2d )
        {
          const int a = int( x / g2d ), c = int( x % g2d );
          double s = 0.0;
          for(int bb=0;bb<n;bb++)
          {
            const double am = Ab[a*n + bb] * ( A.w[e0+a] * A.w[e0+bb] ) * hh_of( A, e0, a, bb ) * is3;
            s += am * P.vv[size_t(bb)*nv + c*nh + h];
          }
          P.out[size_t(a)*nv + c*nh + h] = s;
        }
        D2_SYNC();
      }
      // head map, layer norm
      D2_FOR( x, int64_t(n) * g2d )
      {
        const int k = int( x / g2d ), c = int( x % g2d );
        double z = W[L.head_map.b + c];
        for(int j=0;j<nv;j++) z += P.out[size_t(k)*nv + j] * wt( b, L.head_map, j, c );
        P.zh[x] = z;
      }
      D2_SYNC();
      D2_FOR( k, n )
      {
        const double* z = P.zh + size_t(k) * g2d;
        double mu = 0.0, var = 0.0;
        for(int c=0;c<g2d;c++) mu += z[c];
        mu /= g2d;
        for(int c=0;c<g2d;c++) var += ( z[c] - mu ) * ( z[c] - mu );
        var /= g2d;
        const double sg = sqrt( var + L.lneps );
        P.sig[k] = sg;
        for(int c=0;c<g2d;c++)
        {
          const double xh = ( z[c] - mu ) / sg;
          P.xh[size_t(k)*g2d + c] = xh;
          if( out_g2 != nullptr ) out_g2[size_t(k)*g2d + c] += W[L.g2_res[1] + c] * ( xh * W[L.lnw + c] + W[L.lnb + c] );
        }
      }
    }

    // ------------------------------------------------------------------ kernels

    struct Dpa2LayerStore
    {
      double* N;      // [NL+1][n_nodes][g1d]
      double* G;      // [NL+1][n_nodes][g1d]
      double* SG2;    // [NL][E][g2d]
      size_t n_nodes;
    };

    struct ForwardFunctor
    {
      Dpa2View v;
      Dpa2Atoms A;
      Dpa2LayerStore S;
      Dpa2ScratchSizes sc;
      int l;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int q = sc.q0 + int(qq);
        const int i = A.central_atoms[q];
        const int64_t e0 = A.eoff[q], p0 = A.poff[q];
        const int n = int( A.eoff[q+1] - e0 );
        const int g1d = v.g1d, g2d = v.g2d;
        const Dpa2ScratchPtrs P = atom_ptr( v, sc, q, e0, n, p0, A.poff[q+1] - p0 );
        const double* Nl = S.N + size_t(l) * S.n_nodes * g1d;
        const double* g2 = S.SG2 + ( size_t(l) * A.E + e0 ) * g2d;
        double* out_g1 = S.N + ( size_t(l+1) * S.n_nodes + i ) * g1d;
        double* out_g2 = l + 1 < v.NL ? S.SG2 + ( size_t(l+1) * A.E + e0 ) * g2d : P.dzt;   // last layer: g2 output unused
        layer_forward( v, l, A, e0, n, Nl + size_t(i) * g1d, Nl, g2, P, out_g1, out_g2, Bs, tid );
      }
    };

    struct ReverseFunctor
    {
      Dpa2View v;
      Dpa2Atoms A;
      Dpa2LayerStore S;
      Dpa2ScratchSizes sc;
      int l;
      const double* dg2_up;    // dE/dg2 of the layer outputs, nullptr: zero
      double* dg2_down;        // dE/dg2 of the layer inputs
      double* GG;              // [E][10] geometry gradients (DPA3 layout: gh2[3] gw gr gs gu[3] gaw)
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int q = sc.q0 + int(qq);
        const int i = A.central_atoms[q];
        const int64_t e0 = A.eoff[q], p0 = A.poff[q];
        const int n = int( A.eoff[q+1] - e0 );
        const int64_t nn2 = int64_t(n) * n;
        const Dpa3View& b = v.b;
        const Dpa2LayerWeights& L = v.L[l];
        const int g1d = v.g1d, g2d = v.g2d, ax = v.ax, nh = v.nh, hid = v.hid, pw = v.pw, dm = v.dm;
        const int nq = hid * 2 * nh, nv = g2d * nh;
        const double* W = b.W;
        const Dpa2ScratchPtrs P = atom_ptr( v, sc, q, e0, n, p0, A.poff[q+1] - p0 );
        const double* Nl = S.N + size_t(l) * S.n_nodes * g1d;
        const double* g1 = Nl + size_t(i) * g1d;
        const double* g2 = S.SG2 + ( size_t(l) * A.E + e0 ) * g2d;
        layer_forward( v, l, A, e0, n, g1, Nl, g2, P, nullptr, nullptr, Bs, tid );
        D2_SYNC();
        const double* dg1 = S.G + ( size_t(l+1) * S.n_nodes + i ) * g1d;
        const double* dg2 = dg2_up != nullptr ? dg2_up + e0 * g2d : nullptr;
        double* dg2_in = dg2_down + e0 * g2d;
        double* gg = GG + e0 * 10;
        // residual weights of the g1 updates, deepmd's order
        int ui = 0;
        const int u_self = v.out_mlp ? ui++ : -1;
        const int u_conv = ( v.conv && v.out_conv ) ? ui++ : -1;
        const int u_lin1 = ui++;
        const int o_conv = v.out_mlp ? 0 : g1d;
        const int o_grrg = o_conv + ( v.conv && !v.out_conv ? g2d : 0 );
        const int o_drrd = o_grrg + ( v.grrg ? ax * g2d : 0 );
        // identities, update gradients
        D2_FOR( c, g1d )
        {
          P.dg1_in[c] = dg1[c];
          if( u_self >= 0 ) P.du[c] = W[L.g1_res[u_self] + c] * dg1[c] * P.d_self[c];
          if( u_conv >= 0 ) P.dc[c] = W[L.g1_res[u_conv] + c] * dg1[c];
          P.dz1[c] = W[L.g1_res[u_lin1] + c] * dg1[c] * P.d1[c];
        }
        D2_FOR( x, int64_t(n) * g2d ) dg2_in[x] = dg2 != nullptr ? dg2[x] : 0.0;
        D2_FOR( x, int64_t(n) * g1d ) P.dgg1[x] = 0.0;
        if( L.attn ) D2_FOR( x, nn2 ) { P.dS[x] = 0.0; P.dHH[x] = 0.0; }
        D2_SYNC();
        // linear1 and self mlp backward
        D2_FOR( x, dm + ( u_self >= 0 ? g1d : 0 ) )
        {
          if( x < dm ) { double s = 0.0; for(int o=0;o<g1d;o++) s += wt( b, L.linear1, int(x), o ) * P.dz1[o]; P.dmlp[x] = s; }
          else { const int c = int( x - dm ); double s = 0.0; for(int o=0;o<g1d;o++) s += wt( b, L.self_mlp, c, o ) * P.du[o]; P.dg1_in[c] += s; }
        }
        D2_SYNC();
        // linear1 input slices: g1, conv, grrg / drrd backward (dM = d hg)
        D2_FOR( x, g1d + ( v.conv && !v.out_conv ? g2d : 0 ) + ( v.grrg ? 3*g2d : 0 ) + ( v.drrd ? 3*g1d : 0 ) )
        {
          int64_t y = x;
          if( y < g1d ) { if( !v.out_mlp ) P.dg1_in[y] += P.dmlp[y]; continue; }
          y -= g1d;
          if( v.conv && !v.out_conv ) { if( y < g2d ) { P.dc[y] = P.dmlp[o_conv + y]; continue; } y -= g2d; }
          const double* Mh; const double* dG; double* dM; int width;
          if( v.grrg && y < 3*g2d ) { Mh = P.hg2; dG = P.dmlp + o_grrg; dM = P.dM2; width = g2d; }
          else { if( v.grrg ) y -= 3*g2d; Mh = P.hg1; dG = P.dmlp + o_drrd; dM = P.dM1; width = g1d; }
          const int xx = int( y / width ), c = int( y % width );
          double s = 0.0;
          for(int a=0;a<ax;a++) s += dG[size_t(a)*width + c] / 3.0 * Mh[xx*width + a];
          if( c < ax ) for(int cc=0;cc<width;cc++) s += dG[size_t(c)*width + cc] / 3.0 * Mh[xx*width + cc];
          dM[y] = s;
        }
        D2_SYNC();
        // conv backward: dP, direct input gradients, switch gradient
        if( v.conv )
        {
          D2_FOR( x, int64_t(n) * pw + n )
          {
            if( x < int64_t(n) * pw )
            {
              const int k = int( x / pw ), c = int( x % pw );
              const double f = A.w[e0+k] / v.nnei;
              const double xk = v.out_conv ? Nl[ size_t( A.ej[e0+k] ) * g1d + c ] : g2[size_t(k)*g2d + c];
              P.dP[x] = P.dc[c] * xk * f;
              if( v.out_conv ) P.dgg1[size_t(k)*g1d + c] += P.dc[c] * P.P[x] * f;
              else dg2_in[size_t(k)*g2d + c] += P.dc[c] * P.P[x] * f;
            }
            else
            {
              const int k = int( x - int64_t(n) * pw );
              double s = 0.0;
              for(int c=0;c<pw;c++)
              {
                const double xk = v.out_conv ? Nl[ size_t( A.ej[e0+k] ) * g1d + c ] : g2[size_t(k)*g2d + c];
                s += P.dc[c] * P.P[size_t(k)*pw + c] * xk;
              }
              gg[10*k + 3] += s / v.nnei;
            }
          }
          D2_SYNC();
        }
        // projection back, symmetrization backward (inputs), then geometry of the symmetrizations
        D2_FOR( x, int64_t(n) * ( g2d + g1d ) )
        {
          const int k = int( x / ( g2d + g1d ) ), c = int( x % ( g2d + g1d ) );
          const double* h = A.h2 + 3*(e0+k);
          const double f = A.w[e0+k] * v.s_sym;
          if( c < g2d )
          {
            double& d = dg2_in[size_t(k)*g2d + c];
            if( v.conv && v.out_conv ) { double s = 0.0; for(int o=0;o<g1d;o++) s += P.dP[size_t(k)*pw + o] * wt( b, L.proj, c, o ); d += s; }
            if( v.grrg ) for(int xx=0;xx<3;xx++) d += h[xx] * f * P.dM2[xx*g2d + c];
          }
          else
          {
            const int cc = c - g2d;
            double& d = P.dgg1[size_t(k)*g1d + cc];
            if( v.conv && !v.out_conv ) { double s = 0.0; for(int o=0;o<g2d;o++) s += P.dP[size_t(k)*pw + o] * wt( b, L.proj, cc, o ); d += s; }
            if( v.drrd ) for(int xx=0;xx<3;xx++) d += h[xx] * f * P.dM1[xx*g1d + cc];
          }
        }
        D2_FOR( k, n )
        {
          const double* h = A.h2 + 3*(e0+k);
          const double f = A.w[e0+k] * v.s_sym;
          for(int pass=0;pass<2;pass++)
          {
            if( pass == 0 && !v.grrg ) continue;
            if( pass == 1 && !v.drrd ) continue;
            const int width = pass == 0 ? g2d : g1d;
            const double* X = pass == 0 ? g2 + size_t(k) * g2d : Nl + size_t( A.ej[e0+k] ) * g1d;
            const double* dM = pass == 0 ? P.dM2 : P.dM1;
            double gsw = 0.0;
            for(int xx=0;xx<3;xx++)
            {
              double gh = 0.0;
              for(int c=0;c<width;c++) gh += X[c] * dM[xx*width + c];
              gg[10*k + xx] += gh * f;
              gsw += gh * h[xx];
            }
            gg[10*k + 3] += gsw * v.s_sym;
          }
        }
        D2_SYNC();
        if( L.chnnl2 && dg2 != nullptr )
        {
          // linear2
          D2_FOR( x, int64_t(n) * g2d ) P.dzt[x] = W[L.g2_res[0] + x % g2d] * dg2[x] * P.d2[x];
          D2_SYNC();
          D2_FOR( x, int64_t(n) * g2d )
          {
            const int k = int( x / g2d ), c = int( x % g2d );
            double s = 0.0;
            for(int o=0;o<g2d;o++) s += P.dzt[size_t(k)*g2d + o] * wt( b, L.linear2, c, o );
            dg2_in[x] += s;
          }
          D2_SYNC();
          if( L.attn )
          {
            const double ish = 1.0 / sqrt( double(hid) ), is3 = 1.0 / sqrt( 3.0 );
            // layer norm, head map
            D2_FOR( k, n )
            {
              const double* xh = P.xh + size_t(k) * g2d;
              double* dz = P.dzt + size_t(k) * g2d;
              double m1 = 0.0, m2 = 0.0;
              for(int c=0;c<g2d;c++) { const double gv = W[L.g2_res[1] + c] * dg2[size_t(k)*g2d + c] * W[L.lnw + c]; dz[c] = gv; m1 += gv; m2 += gv * xh[c]; }
              m1 /= g2d; m2 /= g2d;
              for(int c=0;c<g2d;c++) dz[c] = ( dz[c] - m1 - xh[c] * m2 ) / P.sig[k];
            }
            D2_SYNC();
            D2_FOR( x, int64_t(n) * nv )
            {
              const int k = int( x / nv ), j = int( x % nv );
              double s = 0.0;
              for(int c=0;c<g2d;c++) s += P.dzt[size_t(k)*g2d + c] * wt( b, L.head_map, j, c );
              P.dout[x] = s;
            }
            D2_SYNC();
            for(int h=0;h<nh;h++)
            {
              const double* L0 = P.L0 + h * nn2;
              const double* Ab = P.Ab + h * nn2;
              double* dA = P.dA;
              // dE/dA, dE/dv of the head
              D2_FOR( x, nn2 + int64_t(n) * g2d )
              {
                if( x < nn2 )
                {
                  const int a = int( x / n ), bb = int( x % n );
                  double s = 0.0;
                  for(int c=0;c<g2d;c++) s += P.dout[size_t(a)*nv + c*nh + h] * P.vv[size_t(bb)*nv + c*nh + h];
                  dA[x] = s;
                }
                else
                {
                  const int64_t y = x - nn2;
                  const int bb = int( y / g2d ), c = int( y % g2d );
                  double s = 0.0;
                  for(int a=0;a<n;a++)
                  {
                    const double am = Ab[a*n + bb] * ( A.w[e0+a] * A.w[e0+bb] ) * hh_of( A, e0, a, bb ) * is3;
                    s += am * P.dout[size_t(a)*nv + c*nh + h];
                  }
                  P.dv[size_t(bb)*nv + c*nh + h] = s;
                }
              }
              D2_SYNC();
              D2_FOR( a, n )
              {
                double t = 0.0;
                for(int bb=0;bb<n;bb++)
                {
                  const int64_t x = int64_t(a) * n + bb;
                  t += dA[x] * ( A.w[e0+a] * A.w[e0+bb] ) * hh_of( A, e0, a, bb ) * is3 * Ab[x];
                }
                P.t[a] = t;
              }
              D2_SYNC();
              D2_FOR( x, nn2 )
              {
                const int a = int( x / n ), bb = int( x % n );
                const double dAx = dA[x], ab = Ab[x], S2 = A.w[e0+a] * A.w[e0+bb], hx = hh_of( A, e0, a, bb ), l0 = L0[x];
                P.dS[x] += dAx * ab * hx * is3;
                P.dHH[x] += dAx * ab * S2 * is3;
                const double dlp = ab * ( dAx * S2 * hx * is3 - P.t[a] );
                const double lg = v.gate ? l0 * hx : l0;
                P.dS[x] += dlp * ( lg + v.shift );
                const double dlg = dlp * S2;
                P.dHH[x] += v.gate ? dlg * l0 : 0.0;
                dA[x] = ( v.gate ? dlg * hx : dlg ) * ish;
              }
              D2_SYNC();
              // dE/dQ, dE/dK
              D2_FOR( x, int64_t(n) * 2 * hid )
              {
                const int a = int( x / ( 2*hid ) ), cc = int( x % ( 2*hid ) );
                double s = 0.0;
                if( cc < hid ) { for(int bb=0;bb<n;bb++) s += dA[int64_t(a)*n + bb] * P.qk[size_t(bb)*nq + cc*2*nh + nh + h]; P.dqk[size_t(a)*nq + cc*2*nh + h] = s; }
                else { const int c = cc - hid; for(int a2=0;a2<n;a2++) s += dA[int64_t(a2)*n + a] * P.qk[size_t(a2)*nq + c*2*nh + h]; P.dqk[size_t(a)*nq + c*2*nh + nh + h] = s; }
              }
              D2_SYNC();
            }
            // maps back to g2, geometry of the attention
            D2_FOR( x, int64_t(n) * g2d )
            {
              const int k = int( x / g2d ), c = int( x % g2d );
              double s = 0.0;
              for(int o=0;o<nv;o++) s += P.dv[size_t(k)*nv + o] * wt( b, L.mapv, c, o );
              dg2_in[x] += s;
              s = 0.0;
              for(int o=0;o<nq;o++) s += P.dqk[size_t(k)*nq + o] * wt( b, L.mapqk, c, o );
              dg2_in[x] += s;
            }
            D2_FOR( a, n )
            {
              double gw = 0.0, gh[3] = { 0.0, 0.0, 0.0 };
              for(int bb=0;bb<n;bb++)
              {
                const int64_t x = int64_t(a) * n + bb, y = int64_t(bb) * n + a;
                gw += ( P.dS[x] + P.dS[y] ) * A.w[e0+bb];
                const double dh = P.dHH[x] + P.dHH[y];
                for(int xx=0;xx<3;xx++) gh[xx] += dh * A.h2[3*(e0+bb) + xx];
              }
              gg[10*a + 3] += gw;
              for(int xx=0;xx<3;xx++) gg[10*a + xx] += gh[xx];
            }
            D2_SYNC();
          }
        }
        // dE/dg1 of the atom and its neighbours
        double* Gl = S.G + size_t(l) * S.n_nodes * g1d;
        D2_FOR( c, g1d ) ONIKA_CU_ATOMIC_ADD( Gl[ size_t(i) * g1d + c ] , P.dg1_in[c] );
        D2_FOR( x, int64_t(n) * g1d )
        {
          const int k = int( x / g1d ), c = int( x % g1d );
          ONIKA_CU_ATOMIC_ADD( Gl[ size_t( A.ej[e0+k] ) * g1d + c ] , P.dgg1[x] );
        }
        // layer 0: initial g2 embedding into the gradient of s
        if( l == 0 )
        {
          D2_FOR( k, n )
          {
            double gx = 0.0;
            for(int c=0;c<g2d;c++)
            {
              const double z = wt( b, v.g2_embd, 0, c ) * A.s[e0+k] + bias( b, v.g2_embd, c );
              double a_, d_;
              act_fdf( b, z, a_, d_ );
              gx += dg2_in[size_t(k)*g2d + c] * d_ * wt( b, v.g2_embd, 0, c );
            }
            gg[10*k + 5] += gx;
          }
        }
      }
    };

#   undef D2_FOR
#   undef D2_SYNC

    // ------------------------------------------------------------------ buffers and driver

    struct Dpa2Buffers
    {
      Dpa2DeviceModel model;
      const DPA2Model* built_for = nullptr;
      mlip_utils::FlatBonds flat;
      CudaMMVector<int> nsel, na;
      CudaMMVector<int64_t> eoff, poff, aoff;
      CudaMMVector<int> ej;
      CudaMMVector<int64_t> eb;
      CudaMMVector<double> d, r, qq, w, dw, h2, s, u, aw, adw, cosv;
      CudaMMVector<double> D0, dD0, z0, N, G, SG2, dSG2[2], GG, f, energy_atom, virial_atom, XE, XP, XA, FX;
    };

    template<class T> inline void grow( CudaMMVector<T>& v, size_t n ) { if( v.size() < n ) v.resize( n ); }

    // after pass A (D0 of the central atoms in B.D0, sized by dpa2_gpu_prepare): repformers, fitting, reverse layers; dE/dD0
    // of the central atoms into B.dD0, energies, repformer forces and virials into the grid. Returns false (nothing
    // computed) when the stored g2 would exceed store_gb.
    template<class GridT, class LaunchT>
    inline bool dpa2_gpu_compute( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                  const DPA2Model& M, const DeepmdModelView& fit, const std::vector<int>& species_type,
                                  const exanb::GhostCommunicationScheme* scheme, MPI_Comm comm, Dpa2Buffers& B, double store_gb,
                                  double scratch_gb, const LaunchT& pec )
    {
      using namespace exanb;
      static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;
      static constexpr double conv_energy = EXASTAMP_CONST_QUANTITY( 1. * eV );
      if( B.built_for != &M ) { B.model.build( M ); B.built_for = &M; }
      const Dpa2View& v = B.model.v;
      const Dpa3View& b = v.b;
      const int g1d = v.g1d, g2d = v.g2d, NL = v.NL;

      mlip_utils::BondsView bv;
      mlip_utils::OutputsView out;
      mlip_utils::gather_bonds_gpu( grid, chunk_neighbors, domain, species_type, M.nt, M.rc, false, B.flat, bv, out, pec );
      const int n_central = bv.n_central;
      const size_t n_nodes = bv.n_nodes;
      const size_t* cpoff = grid.cell_particle_offset_data();

      // ---- edges, edge pairs (attention), store size
      grow( B.nsel, n_central ); grow( B.na, n_central );
      pec.flat( n_central, dpa3_gpu::CountFunctor{ b, bv, B.nsel.data(), B.na.data() }, "dpa2_count" );
      grow( B.eoff, size_t(n_central) + 1 ); grow( B.poff, size_t(n_central) + 1 ); grow( B.aoff, size_t(n_central) + 1 );
      B.eoff[0] = 0; B.poff[0] = 0; B.aoff[0] = 0;
      for(int q=0;q<n_central;q++)
      {
        B.eoff[q+1] = B.eoff[q] + B.nsel[q];
        B.poff[q+1] = B.poff[q] + ( v.any_attn ? int64_t( B.nsel[q] ) * B.nsel[q] : 0 );
        B.aoff[q+1] = 0;
      }
      const int64_t E = B.eoff[n_central], P = B.poff[n_central];
      if( 8.0 * double(E) * g2d * ( NL + 2 ) > store_gb * 1e9 ) return false;

      // ---- geometry (DPA3's kernel, no angle edges)
      grow( B.ej, E ); grow( B.eb, E );
      for(auto* x : { &B.d, &B.h2, &B.u }) grow( *x, 3 * size_t(E) + 1 );
      for(auto* x : { &B.r, &B.qq, &B.w, &B.dw, &B.s, &B.aw, &B.adw }) grow( *x, size_t(E) + 1 );
      grow( B.cosv, 1 );
      dpa3_gpu::GeomEdges ge{ B.ej.data(), B.eb.data(), B.d.data(), B.r.data(), B.qq.data(), B.w.data(), B.dw.data(), B.h2.data(), B.s.data(),
                              B.u.data(), B.aw.data(), B.adw.data(), B.cosv.data() };
      pec.block( n_central, dpa3_gpu::GeometryFunctor{ b, bv, B.eoff.data(), B.aoff.data(), B.na.data(), ge }, "dpa2_geometry" );
      const Dpa2Atoms A{ bv.central_atoms, bv.type, B.eoff.data(), B.poff.data(), B.ej.data(), B.w.data(), B.h2.data(), B.s.data(), E, P };
      const dpa3_gpu::Dpa3Atoms A3{ bv.central_atoms, bv.type, B.eoff.data(), B.aoff.data(), B.na.data(), B.ej.data(), B.eb.data(),
                                  B.d.data(), B.r.data(), B.qq.data(), B.w.data(), B.dw.data(), B.h2.data(), B.s.data(), B.u.data(),
                                  B.aw.data(), B.adw.data(), B.cosv.data(), E, 0 };

      auto exchange = [&]( double* buf, bool to_ghost )
      {
        if( scheme == nullptr ) fatal_error() << "DPA2: no ghost communication scheme (a ghost update must run before deepmd_force)" << std::endl;
        GhostFlatBuffer fb;
        fb.m_data = buf; fb.m_row_size = g1d; fb.m_row_stride = g1d; fb.m_nrows = n_nodes;
        fb.m_type = GhostFlatBuffer::ValueType::Double;
        if( to_ghost ) flat_buffer_ghost_exchange<true>( comm, *scheme, cpoff, fb, 323 );
        else flat_buffer_ghost_exchange<false>( comm, *scheme, cpoff, fb, 324 );
      };

      // ---- g1, g2 of layer 0
      const size_t nrow = n_nodes * g1d;
      grow( B.N, nrow * ( NL + 1 ) ); grow( B.G, nrow * ( NL + 1 ) ); grow( B.z0, nrow );
      grow( B.SG2, size_t(E) * g2d * NL + 1 );
      pec.flat( nrow * ( NL + 1 ), dpa3_gpu::ZeroFunctor{ B.N.data() }, "dpa2_zero" );
      pec.flat( size_t(n_central) * g1d, InitG1Functor{ v, bv.central_atoms, bv.type, B.D0.data(), B.z0.data(), B.N.data() }, "dpa2_init_g1" );
      pec.flat( size_t(E) * g2d, InitG2Functor{ v, B.s.data(), B.SG2.data() }, "dpa2_init_g2" );
      exchange( B.N.data(), true );
      const Dpa2LayerStore S{ B.N.data(), B.G.data(), B.SG2.data(), n_nodes };

      // ---- per-atom scratch, by chunks of atoms
      Dpa2ScratchSizes sc;
      scratch_sizes( v, sc.ke, sc.kp, sc.ka );
      std::vector<int> cuts;
      dpa3_gpu::make_chunks( B.eoff.data(), B.poff.data(), n_central, sc.ke, sc.kp, sc.ka, scratch_gb * 1e9 / 8.0, cuts );
      int64_t mE = 0, mP = 0; int mQ = 0;
      for(size_t c=0;c+1<cuts.size();c++)
      {
        mE = std::max( mE, B.eoff[cuts[c+1]] - B.eoff[cuts[c]] );
        mP = std::max( mP, B.poff[cuts[c+1]] - B.poff[cuts[c]] );
        mQ = std::max( mQ, cuts[c+1] - cuts[c] );
      }
      grow( B.XE, size_t( mE ) * sc.ke + 1 ); grow( B.XP, size_t( mP ) * sc.kp + 1 ); grow( B.XA, size_t( mQ ) * sc.ka + 1 );
      sc.XE = B.XE.data(); sc.XP = B.XP.data(); sc.XA = B.XA.data();
      auto set_chunk = [&]( size_t c ) { sc.q0 = cuts[c]; sc.e0 = B.eoff[cuts[c]]; sc.p0 = B.poff[cuts[c]]; return size_t( cuts[c+1] - cuts[c] ); };

      // ---- forward layers
      for(int l=0;l<NL;l++)
      {
        for(size_t c=0;c+1<cuts.size();c++) { const size_t nq = set_chunk( c ); pec.block( nq, ForwardFunctor{ v, A, S, sc, l }, "dpa2_forward" ); }
        exchange( B.N.data() + size_t(l+1) * nrow, true );
      }

      // ---- fitting network
      grow( B.f, 3 * n_nodes ); grow( B.energy_atom, n_nodes ); grow( B.virial_atom, 9 * n_nodes );
      pec.flat( n_nodes, dpa3_gpu::ZeroFunctor{ B.energy_atom.data() }, "dpa2_zero" );
      pec.flat( nrow * ( NL + 1 ), dpa3_gpu::ZeroFunctor{ B.G.data() }, "dpa2_zero" );
      {
        int wmax = 1, nlmax = 1;
        const int nfit = fit.fitting_mixed_types ? 1 : M.nt;
        for(int t=0;t<nfit;t++)
        {
          const DPNet& net = fit.fitting[t];
          nlmax = std::max( nlmax, net.nlayers );
          for(int l=0;l<net.nlayers;l++) wmax = std::max( wmax, fit.layers[ net.first_layer + l ].nout );
        }
        const int din = g1d + ( v.concat ? v.tdim : 0 );
        const int gw = std::max( wmax, din );
        const int kx = gw + 2 * nlmax * wmax + 3 * gw;
        grow( B.FX, size_t(n_central) * kx );
        pec.block( n_central, dpa3_gpu::FitFunctor{ fit, g1d, v.tdim, v.concat, v.tebd, bv.central_atoms, bv.type, B.N.data() + size_t(NL) * nrow,
                                               B.G.data() + size_t(NL) * nrow, B.energy_atom.data(), B.FX.data(), kx, wmax, gw }, "dpa2_fit" );
      }

      // ---- reverse layers, dE/dg2 ping-pong between dSG2[0] and dSG2[1]
      grow( B.GG, size_t(E) * 10 + 1 );
      pec.flat( size_t(E) * 10, dpa3_gpu::ZeroFunctor{ B.GG.data() }, "dpa2_zero" );
      for(int k=0;k<2;k++) grow( B.dSG2[k], size_t(E) * g2d + 1 );
      for(int L=NL-1;L>=0;L--)
      {
        ReverseFunctor rf{ v, A, S, sc, L, L < NL - 1 ? B.dSG2[(L+1)&1].data() : nullptr, B.dSG2[L&1].data(), B.GG.data() };
        for(size_t c=0;c+1<cuts.size();c++) { const size_t nq = set_chunk( c ); rf.sc = sc; pec.block( nq, rf, "dpa2_reverse" ); }
        exchange( B.G.data() + size_t(L) * nrow, false );
      }

      // ---- dE/dD0 for pass C, forces, energies, virials
      grow( B.dD0, n_nodes * v.dim0 );
      pec.flat( n_nodes * v.dim0, dpa3_gpu::ZeroFunctor{ B.dD0.data() }, "dpa2_zero" );
      pec.flat( size_t(n_central) * v.dim0, DescriptorGradFunctor{ v, bv.central_atoms, B.G.data(), B.z0.data(), B.dD0.data() }, "dpa2_dD0" );
      pec.flat( 3 * n_nodes, dpa3_gpu::ZeroFunctor{ B.f.data() }, "dpa2_zero" );
      pec.flat( 9 * n_nodes, dpa3_gpu::ZeroFunctor{ B.virial_atom.data() }, "dpa2_zero" );
      pec.block( n_central, dpa3_gpu::ForcesFunctor{ b, A3, B.GG.data(), B.f.data(), B.virial_atom.data() }, "dpa2_forces" );
      pec.flat( grid.number_of_cells(), dpa3_gpu::ScatterFunctor<typename GridT::CellParticles, has_virial_field>{ grid.kernel_cells( pec.gpu() ), cpoff, B.f.data(),
                B.energy_atom.data(), B.virial_atom.data(), conv_energy }, "dpa2_scatter" );
      return true;
    }
  }
}

namespace onika
{
  namespace parallel
  {
    template<> struct ParallelForFunctorTraits< exaStamp::dpa2_gpu::InitG1Functor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa2_gpu::InitG2Functor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa2_gpu::DescriptorGradFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa2_gpu::ForwardFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa2_gpu::ReverseFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

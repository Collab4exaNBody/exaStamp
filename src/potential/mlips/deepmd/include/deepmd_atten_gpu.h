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

// se_atten / DPA1 (deepmd_atten_op.h) on the GPU, on the flat bonds of mlips/utils: one block of threads per central
// atom, the formulas and order of DeepmdAttenOp::forward / backward.
//   geometry : the nnei nearest bonds within rcut (rank by distance, ties by bond order), environment rows, unit vectors
//   forward  : embedding networks (a thread per output value, layer by layer), attention layers, descriptor
//   fitting  : DPA3's kernel on the descriptors (+ type embedding)
//   backward : descriptor, attention layers, embeddings, environment rows -> dE/dd per bond, forces and virials
// Chunks of atoms bound the per-atom scratch (O(nnei^2) per attention layer); forward, fitting and backward run per chunk.

#include "deepmd_atten_op.h"
#include "deepmd_dpa3_gpu.h"

namespace exaStamp
{
  namespace atten_gpu
  {
    using onika::memory::CudaMMVector;

    struct AttenView
    {
      DeepmdForceOp base;     // model view, environment rows, embedding networks
      DeepmdAttenView a;
      int NL = 0, hd = 0, ng = 0, m2 = 0, nnei = 0, nt = 0, nd = 0;
      int nemb = 0;           // embedding layers (all networks have the same widths)
      int ew = 0;             // sum of the embedding layer widths
      int maxw = 0;           // widest embedding layer input or output
    };

    struct AttenEdges
    {
      const int* central_atoms;
      const int* type;
      const int64_t* eoff;
      const int64_t* poff;
      int* ej; int* tj;
      double *d, *rh, *u, *vn, *r, *w, *dw, *q;   // [E][3], [E][4], [E][3], [E], ...
    };

    struct AttenScratchSizes
    {
      double* XE = nullptr; double* XP = nullptr; double* XA = nullptr;
      int64_t e0 = 0, p0 = 0; int q0 = 0;
      int ke = 0, kp = 0, ka = 0;
    };

    inline void scratch_sizes( const AttenView& v, int& ke, int& kp, int& ka )
    {
      const int NL = v.NL, hd = v.hd, ng = v.ng;
      ke = 2*v.ew + ng + (NL+1)*ng + 3*NL*hd + 3*NL + NL*ng + NL + hd + ng + ng + hd + 3*hd + 4 + 3 + 1 + 2*v.maxw + 2;
      kp = 2*NL + 3;
      ka = 8*ng;
    }

    struct AttenScratchPtrs
    {
      double *emb, *gs, *X, *Q, *N, *XH, *SG, *O, *dX, *dY, *dO, *dP, *drh, *du, *dsw, *eg0, *eg1, *t, *eds;   // edges
      double *LG, *AB, *dA, *dS, *dW;                                                                       // pairs
      double *gr, *dgr;                                                                                     // atom
    };

    // per-edge arrays are [n][width] blocks; X: [NL+1][n][ng], Q: [NL][n][3 hd] (q k v), N: [NL][n][3] norms
    ONIKA_HOST_DEVICE_FUNC inline AttenScratchPtrs atom_ptr( const AttenView& v, const AttenScratchSizes& sc, int q, int64_t e0, int n, int64_t p0 )
    {
      const int NL = v.NL, hd = v.hd, ng = v.ng;
      const int64_t np = int64_t(n) * n;
      AttenScratchPtrs p;
      double* x = sc.XE + ( e0 - sc.e0 ) * sc.ke;
      auto take = [&]( double*& dst, int64_t cnt ) { dst = x; x += cnt; };
      take( p.emb, int64_t(n) * 2 * v.ew ); take( p.gs, int64_t(n) * ng ); take( p.X, int64_t(NL+1) * n * ng );
      take( p.Q, int64_t(NL) * n * 3 * hd ); take( p.N, int64_t(NL) * n * 3 ); take( p.XH, int64_t(NL) * n * ng ); take( p.SG, int64_t(NL) * n );
      take( p.O, int64_t(n) * hd ); take( p.dX, int64_t(n) * ng ); take( p.dY, int64_t(n) * ng ); take( p.dO, int64_t(n) * hd );
      take( p.dP, int64_t(n) * 3 * hd ); take( p.drh, int64_t(n) * 4 ); take( p.du, int64_t(n) * 3 ); take( p.dsw, n );
      take( p.eg0, int64_t(n) * v.maxw ); take( p.eg1, int64_t(n) * v.maxw ); take( p.t, n ); take( p.eds, n );
      x = sc.XP + ( p0 - sc.p0 ) * sc.kp;
      take( p.LG, NL * np ); take( p.AB, NL * np ); take( p.dA, np ); take( p.dS, np ); take( p.dW, np );
      x = sc.XA + int64_t( q - sc.q0 ) * sc.ka;
      take( p.gr, 4 * ng ); take( p.dgr, 4 * ng );
      return p;
    }

#   define A_SYNC() ONIKA_CU_BLOCK_SYNC()
#   define A_FOR(x, cnt) for(int64_t x = tid; x < int64_t(cnt); x += Bs)

    ONIKA_HOST_DEVICE_FUNC inline void act_fdf( int act, double z, double& a, double& d )
    {
      if( act == DP_ACT_TANH ) { a = tanh( z ); d = 1.0 - a * a; return; }
      a = dp_activation( act, z ); d = dp_activation_grad( act, z );
    }

    // ------------------------------------------------------------------ geometry (block per atom)

    struct GeometryFunctor
    {
      AttenView v;
      mlip_utils::BondsView bv;
      AttenEdges g;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int i = bv.central_atoms[q], ti = bv.type[i];
        const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
        const double rc2 = v.base.m.rcut * v.base.m.rcut;
        const int64_t e0 = g.eoff[q];
        const int n = int( g.eoff[q+1] - e0 );
        for(int64_t b=b0+tid;b<b1;b+=Bs)
        {
          const double* x = bv.rij + 3*b;
          const double d2 = x[0]*x[0] + x[1]*x[1] + x[2]*x[2];
          if( !( d2 < rc2 && d2 > 0.0 ) ) continue;
          int rank = 0;
          for(int64_t c=b0;c<b1;c++)
          {
            const double* y = bv.rij + 3*c;
            const double e2 = y[0]*y[0] + y[1]*y[1] + y[2]*y[2];
            if( !( e2 < rc2 && e2 > 0.0 ) ) continue;
            if( e2 < d2 || ( e2 == d2 && c < b ) ) ++rank;
          }
          if( rank >= n ) continue;
          const int64_t k = e0 + rank;
          const int j = bv.j[b], tj = bv.type[j];
          g.ej[k] = j; g.tj[k] = tj;
          for(int c=0;c<3;c++) g.d[3*k+c] = x[c];
          DeepmdForceOp::EnvRow e;
          v.base.env_row( Vec3d{ x[0], x[1], x[2] }, d2, ti, tj, e );
          for(int c=0;c<4;c++) g.rh[4*k+c] = e.rh[c];
          g.r[k] = e.r; g.w[k] = e.w; g.dw[k] = e.dw; g.q[k] = e.q;
          const double vn = sqrt( e.rh[1]*e.rh[1] + e.rh[2]*e.rh[2] + e.rh[3]*e.rh[3] );
          g.vn[k] = vn;
          const double inv = 1.0 / ( vn > 1e-12 ? vn : 1e-12 );
          for(int c=0;c<3;c++) g.u[3*k+c] = e.rh[1+c] * inv;
        }
      }
    };

    // ------------------------------------------------------------------ forward (block per atom)

    struct ForwardFunctor
    {
      AttenView v;
      AttenEdges g;
      AttenScratchSizes sc;
      double* DESC;     // [n_nodes][ng m2]
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const DeepmdModelView& m = v.base.m;
        const DeepmdAttenView& a = v.a;
        const int q = sc.q0 + int(qq);
        const int i = g.central_atoms[q], ti = g.type[i];
        const int64_t e0 = g.eoff[q], p0 = g.poff[q];
        const int n = int( g.eoff[q+1] - e0 );
        const int NL = v.NL, hd = v.hd, ng = v.ng, nt = v.nt;
        const int64_t np = int64_t(n) * n;
        const int npad = v.nnei - n;
        const AttenScratchPtrs P = atom_ptr( v, sc, q, e0, n, p0 );
        // ---- embedding networks, layer by layer: Y_l [n][nout] then D_l [n][nout] in P.emb
        {
          int64_t off = 0;
          for(int l=0;l<v.nemb;l++)
          {
            const DPNet& net0 = a.strip ? m.embedding[0] : v.base.embedding_net( ti, 0 );
            const int nout = m.layers[ net0.first_layer + l ].nout;
            const int64_t rows = int64_t(n) * nout;
            const int64_t prev_off = off - ( l > 0 ? 2 * int64_t(n) * m.layers[ net0.first_layer + l - 1 ].nout : 0 );
            A_FOR( x, rows )
            {
              const int k = int( x / nout ), o = int( x % nout );
              const DPNet& net = a.strip ? m.embedding[0] : v.base.embedding_net( ti, g.tj[e0+k] );
              const DPLayer& L = m.layers[ net.first_layer + l ];
              const double* xin = l == 0 ? g.rh + 4*(e0+k) : P.emb + prev_off + int64_t(k) * L.nin;
              double z = m.weights[L.b + o];
              for(int r=0;r<L.nin;r++) z += xin[r] * m.weights[ L.w + size_t(r) * L.nout + o ];
              double y, d;
              act_fdf( L.activation, z, y, d );
              if( L.idt != size_t(-1) ) { y *= m.weights[L.idt + o]; d *= m.weights[L.idt + o]; }
              if( L.resnet == 1 ) y += xin[o];
              else if( L.resnet == 2 ) y += xin[ o % L.nin ];
              P.emb[off + x] = y;
              P.emb[off + rows + x] = d;
            }
            A_SYNC();
            off += 2 * rows;
          }
          // G = g (concat) or g ( 1 + T f ) (strip)
          const int64_t last = off - 2 * int64_t(n) * ng;
          A_FOR( x, int64_t(n) * ng )
          {
            const int k = int( x / ng ), c = int( x % ng );
            const double gv = P.emb[last + x];
            if( !a.strip ) P.X[x] = gv;
            else
            {
              const double* T = a.strip_table + size_t( m.type_one_side ? g.tj[e0+k] : ti * nt + g.tj[e0+k] ) * ng;
              const double f = a.smooth ? g.w[e0+k] : 1.0;
              P.gs[x] = gv;
              P.X[x] = gv * ( 1.0 + T[c] * f );
            }
          }
          A_SYNC();
        }
        // ---- attention layers
        for(int l=0;l<NL;l++)
        {
          const DPAttnLayer& L = a.layers[l];
          const double *Win = m.weights + L.in_w, *bin = m.weights + L.in_b, *Wout = m.weights + L.out_w, *bout = m.weights + L.out_b;
          const double *lnw = m.weights + L.ln_w, *lnb = m.weights + L.ln_b;
          const double* X = P.X + int64_t(l) * n * ng;
          double* Xo = P.X + int64_t(l+1) * n * ng;
          double* Q = P.Q + int64_t(l) * n * 3 * hd;     // [k][q | k | v]
          double* NR = P.N + int64_t(l) * n * 3;
          double* LG = P.LG + l * np;
          double* AB = P.AB + l * np;
          double* XH = P.XH + int64_t(l) * n * ng;
          double* SG = P.SG + int64_t(l) * n;
          A_FOR( x, int64_t(n) * 3 * hd )
          {
            const int k = int( x / ( 3*hd ) ), c = int( x % ( 3*hd ) );
            const double* xi = X + int64_t(k) * ng;
            double s = bin[c];
            for(int a2=0;a2<ng;a2++) s += xi[a2] * Win[ size_t(a2) * 3 * hd + c ];
            Q[x] = s;
          }
          A_SYNC();
          if( a.normalize )
          {
            A_FOR( x, int64_t(n) * 3 )
            {
              double* r = Q + x * hd;    // row (k, t) of q / k / v
              double s = 0.0;
              for(int c=0;c<hd;c++) s += r[c] * r[c];
              const double nr = sqrt( s );
              NR[x] = nr;
              for(int c=0;c<hd;c++) r[c] /= nr;
            }
            A_SYNC();
          }
          A_FOR( x, np )
          {
            const int ii = int( x / n ), jj = int( x % n );
            const double* qi = Q + int64_t(ii) * 3 * hd;
            const double* kj = Q + int64_t(jj) * 3 * hd + hd;
            double s = 0.0;
            for(int c=0;c<hd;c++) s += qi[c] * kj[c];
            s *= a.scaling;
            LG[x] = s;
            AB[x] = a.smooth ? ( s + a.shift ) * g.w[e0+ii] * g.w[e0+jj] - a.shift : s;
          }
          A_SYNC();
          A_FOR( ii, n )
          {
            double* ai = AB + ii * n;
            double mx = -1e300;
            for(int jj=0;jj<n;jj++) mx = ai[jj] > mx ? ai[jj] : mx;
            if( a.smooth && npad > 0 ) mx = mx > -a.shift ? mx : -a.shift;
            double z = 0.0;
            for(int jj=0;jj<n;jj++) { ai[jj] = exp( ai[jj] - mx ); z += ai[jj]; }
            if( a.smooth ) z += npad * exp( -a.shift - mx );
            for(int jj=0;jj<n;jj++) ai[jj] /= z;
          }
          A_SYNC();
          A_FOR( x, int64_t(n) * hd )
          {
            const int ii = int( x / hd ), c = int( x % hd );
            const double* ai = AB + ii * n;
            const double* ui = g.u + 3*(e0+ii);
            double s = 0.0;
            for(int jj=0;jj<n;jj++)
            {
              double w = ai[jj];
              if( a.smooth ) w *= g.w[e0+ii] * g.w[e0+jj];
              if( a.dotr ) { const double* uj = g.u + 3*(e0+jj); w *= ui[0]*uj[0] + ui[1]*uj[1] + ui[2]*uj[2]; }
              s += w * Q[ int64_t(jj) * 3 * hd + 2 * hd + c ];
            }
            P.O[x] = s;
          }
          A_SYNC();
          A_FOR( x, int64_t(n) * ng )
          {
            const int ii = int( x / ng ), c = int( x % ng );
            double y = X[x] + bout[c];
            for(int h=0;h<hd;h++) y += P.O[int64_t(ii)*hd + h] * Wout[ size_t(h) * ng + c ];
            Xo[x] = y;
          }
          A_SYNC();
          A_FOR( ii, n )
          {
            double* yo = Xo + int64_t(ii) * ng;
            double mu = 0.0, var = 0.0;
            for(int c=0;c<ng;c++) mu += yo[c];
            mu /= ng;
            for(int c=0;c<ng;c++) var += ( yo[c] - mu ) * ( yo[c] - mu );
            var /= ng;
            const double sg = sqrt( var + L.ln_eps );
            SG[ii] = sg;
            double* xh = XH + int64_t(ii) * ng;
            for(int c=0;c<ng;c++) { xh[c] = ( yo[c] - mu ) / sg; yo[c] = xh[c] * lnw[c] + lnb[c]; }
          }
          A_SYNC();
        }
        // ---- descriptor
        const double* Xf = P.X + int64_t(NL) * n * ng;
        A_FOR( x, 4 * ng )
        {
          const int c = int( x / 4 ), k = int( x % 4 );
          double s = npad * m.pad[ size_t( ti * nt ) * ng * 4 + x ];
          for(int qn=0;qn<n;qn++) s += Xf[int64_t(qn)*ng + c] * g.rh[4*(e0+qn) + k];
          P.gr[x] = s * ( 1.0 / v.nnei );
        }
        A_SYNC();
        A_FOR( k, ng * v.m2 )
        {
          const double* ga = P.gr + ( k / v.m2 ) * 4;
          const double* gb = P.gr + ( k % v.m2 ) * 4;
          DESC[ size_t(i) * v.nd + k ] = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2] + ga[3] * gb[3];
        }
      }
    };

    // ------------------------------------------------------------------ backward (block per atom)

    struct BackwardFunctor
    {
      AttenView v;
      AttenEdges g;
      AttenScratchSizes sc;
      const double* DDESC;   // [n_nodes][nd] dE/ddescriptor (eV)
      double* f;             // [n_nodes][3]
      double* virial_atom;         // [n_nodes][9]
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const DeepmdModelView& m = v.base.m;
        const DeepmdAttenView& a = v.a;
        const int q = sc.q0 + int(qq);
        const int i = g.central_atoms[q], ti = g.type[i];
        const int64_t e0 = g.eoff[q], p0 = g.poff[q];
        const int n = int( g.eoff[q+1] - e0 );
        const int NL = v.NL, hd = v.hd, ng = v.ng, nt = v.nt, m2 = v.m2;
        const int64_t np = int64_t(n) * n;
        const AttenScratchPtrs P = atom_ptr( v, sc, q, e0, n, p0 );
        const double* dd = DDESC + size_t(i) * v.nd;
        const double* Xf = P.X + int64_t(NL) * n * ng;
        A_FOR( k, ng * 4 )
        {
          const int c = int( k / 4 ), kk = int( k % 4 );
          double s = 0.0;
          for(int b=0;b<m2;b++) s += dd[c*m2 + b] * P.gr[b*4 + kk];
          if( c < m2 ) for(int c2=0;c2<ng;c2++) s += dd[c2*m2 + c] * P.gr[c2*4 + kk];
          P.dgr[k] = s * ( 1.0 / v.nnei );
        }
        A_SYNC();
        A_FOR( x, int64_t(n) * ( ng + 4 ) + int64_t(n) * 4 )
        {
          if( x < int64_t(n) * ng )
          {
            const int qn = int( x / ng ), c = int( x % ng );
            const double* r = g.rh + 4*(e0+qn);
            const double* gd = P.dgr + c * 4;
            P.dX[x] = gd[0]*r[0] + gd[1]*r[1] + gd[2]*r[2] + gd[3]*r[3];
          }
          else if( x < int64_t(n) * ( ng + 4 ) )
          {
            const int64_t y = x - int64_t(n) * ng;
            const int qn = int( y / 4 ), k = int( y % 4 );
            double s = 0.0;
            for(int c=0;c<ng;c++) s += P.dgr[c*4 + k] * Xf[int64_t(qn)*ng + c];
            P.drh[y] = s;
          }
          else
          {
            const int64_t y = x - int64_t(n) * ( ng + 4 );
            const int qn = int( y / 4 ), k = int( y % 4 );
            if( k < 3 ) P.du[3*qn + k] = 0.0; else P.dsw[qn] = 0.0;
          }
        }
        A_SYNC();
        // ---- attention layers
        for(int l=NL-1;l>=0;l--)
        {
          const DPAttnLayer& L = a.layers[l];
          const double *Win = m.weights + L.in_w, *Wout = m.weights + L.out_w, *lnw = m.weights + L.ln_w;
          const double* Q = P.Q + int64_t(l) * n * 3 * hd;
          const double* NR = P.N + int64_t(l) * n * 3;
          const double* LG = P.LG + l * np;
          const double* AB = P.AB + l * np;
          const double* XH = P.XH + int64_t(l) * n * ng;
          const double* SG = P.SG + int64_t(l) * n;
          A_FOR( ii, n )
          {
            const double* xh = XH + int64_t(ii) * ng;
            const double* dx = P.dX + int64_t(ii) * ng;
            double* dy = P.dY + int64_t(ii) * ng;
            double m1 = 0.0, m2s = 0.0;
            for(int c=0;c<ng;c++) { const double gv = dx[c] * lnw[c]; dy[c] = gv; m1 += gv; m2s += gv * xh[c]; }
            m1 /= ng; m2s /= ng;
            for(int c=0;c<ng;c++) dy[c] = ( dy[c] - m1 - xh[c] * m2s ) / SG[ii];
          }
          A_SYNC();
          A_FOR( x, int64_t(n) * hd )
          {
            const int ii = int( x / hd ), h = int( x % hd );
            double s = 0.0;
            for(int c=0;c<ng;c++) s += P.dY[int64_t(ii)*ng + c] * Wout[ size_t(h) * ng + c ];
            P.dO[x] = s;
          }
          A_SYNC();
          // dE/dA', dE/dS, dE/dOm per pair; dv_j = sum_i A_ij dO_i
          A_FOR( x, np + int64_t(n) * hd )
          {
            if( x < np )
            {
              const int ii = int( x / n ), jj = int( x % n );
              double s = 0.0;
              for(int h=0;h<hd;h++) s += P.dO[int64_t(ii)*hd + h] * Q[ int64_t(jj) * 3 * hd + 2 * hd + h ];
              const double S = a.smooth ? g.w[e0+ii] * g.w[e0+jj] : 1.0;
              const double* ui = g.u + 3*(e0+ii); const double* uj = g.u + 3*(e0+jj);
              const double Om = a.dotr ? ui[0]*uj[0] + ui[1]*uj[1] + ui[2]*uj[2] : 1.0;
              P.dA[x] = s * S * Om;
              P.dS[x] = a.smooth ? s * AB[x] * Om : 0.0;
              P.dW[x] = a.dotr ? s * AB[x] * S : 0.0;
            }
            else
            {
              const int64_t y = x - np;
              const int jj = int( y / hd ), h = int( y % hd );
              const double* uj = g.u + 3*(e0+jj);
              double s = 0.0;
              for(int ii=0;ii<n;ii++)
              {
                const double S = a.smooth ? g.w[e0+ii] * g.w[e0+jj] : 1.0;
                const double* ui = g.u + 3*(e0+ii);
                const double Om = a.dotr ? ui[0]*uj[0] + ui[1]*uj[1] + ui[2]*uj[2] : 1.0;
                s += AB[int64_t(ii)*n + jj] * S * Om * P.dO[int64_t(ii)*hd + h];
              }
              P.dP[ int64_t(jj) * 3 * hd + 2 * hd + h ] = s;
            }
          }
          A_SYNC();
          // softmax backward, smooth logits: dA <- dE/d(q_i . k_j)
          A_FOR( ii, n )
          {
            const double* ai = AB + ii * n;
            double* da = P.dA + ii * n;
            double t = 0.0;
            for(int jj=0;jj<n;jj++) t += da[jj] * ai[jj];
            for(int jj=0;jj<n;jj++)
            {
              double dl = ai[jj] * ( da[jj] - t );
              if( a.smooth )
              {
                const double S = g.w[e0+ii] * g.w[e0+jj];
                P.dS[ii*n + jj] += dl * ( LG[ii*n + jj] + a.shift );
                dl *= S;
              }
              da[jj] = dl * a.scaling;
            }
          }
          A_SYNC();
          // dq, dk; switch and unit vector gradients
          A_FOR( x, int64_t(n) * 2 * hd + n )
          {
            if( x < int64_t(n) * 2 * hd )
            {
              const int e = int( x / ( 2*hd ) ), c = int( x % ( 2*hd ) );
              double s = 0.0;
              if( c < hd ) { for(int jj=0;jj<n;jj++) s += P.dA[int64_t(e)*n + jj] * Q[ int64_t(jj) * 3 * hd + hd + c ]; }
              else { const int h = c - hd; for(int ii=0;ii<n;ii++) s += P.dA[int64_t(ii)*n + e] * Q[ int64_t(ii) * 3 * hd + h ]; }
              P.dP[ int64_t(e) * 3 * hd + c ] = s;
            }
            else
            {
              const int e = int( x - int64_t(n) * 2 * hd );
              double ds = 0.0, du[3] = { 0.0, 0.0, 0.0 };
              for(int jj=0;jj<n;jj++)
              {
                const int64_t xy = int64_t(e) * n + jj, yx = int64_t(jj) * n + e;
                ds += ( P.dS[xy] + P.dS[yx] ) * g.w[e0+jj];
                const double dw = P.dW[xy] + P.dW[yx];
                for(int c=0;c<3;c++) du[c] += dw * g.u[3*(e0+jj) + c];
              }
              P.dsw[e] += ds;
              for(int c=0;c<3;c++) P.du[3*e + c] += du[c];
            }
          }
          A_SYNC();
          if( a.normalize )
          {
            A_FOR( x, int64_t(n) * 3 )
            {
              const double* xs = Q + x * hd;
              double* gv = P.dP + x * hd;
              double p = 0.0;
              for(int h=0;h<hd;h++) p += xs[h] * gv[h];
              for(int h=0;h<hd;h++) gv[h] = ( gv[h] - xs[h] * p ) / NR[x];
            }
            A_SYNC();
          }
          A_FOR( x, int64_t(n) * ng )
          {
            const int ii = int( x / ng ), c = int( x % ng );
            const double* gv = P.dP + int64_t(ii) * 3 * hd;
            const double* w = Win + size_t(c) * 3 * hd;
            double s = P.dY[x];
            for(int h=0;h<3*hd;h++) s += gv[h] * w[h];
            P.dX[x] = s;
          }
          A_SYNC();
        }
        // ---- embeddings backward
        const DPNet& net0 = a.strip ? m.embedding[0] : v.base.embedding_net( ti, 0 );
        A_FOR( x, int64_t(n) * ng + ( a.strip && a.smooth ? n : 0 ) )
        {
          if( x < int64_t(n) * ng )
          {
            const int k = int( x / ng ), c = int( x % ng );
            double y = P.dX[x];
            if( a.strip )
            {
              const double* T = a.strip_table + size_t( m.type_one_side ? g.tj[e0+k] : ti * nt + g.tj[e0+k] ) * ng;
              y *= 1.0 + T[c] * ( a.smooth ? g.w[e0+k] : 1.0 );
            }
            P.eg0[int64_t(k) * v.maxw + c] = y;
          }
          else
          {
            const int k = int( x - int64_t(n) * ng );
            const double* T = a.strip_table + size_t( m.type_one_side ? g.tj[e0+k] : ti * nt + g.tj[e0+k] ) * ng;
            double s = 0.0;
            for(int c=0;c<ng;c++) s += P.dX[int64_t(k)*ng + c] * P.gs[int64_t(k)*ng + c] * T[c];
            P.dsw[k] += s;
          }
        }
        A_SYNC();
        {
          int64_t off = 0;
          for(int l=0;l<v.nemb;l++) off += 2 * int64_t(n) * m.layers[ net0.first_layer + l ].nout;
          double* dy = P.eg0;
          double* dx = P.eg1;
          for(int l=v.nemb-1;l>=0;l--)
          {
            const DPLayer& L0 = m.layers[ net0.first_layer + l ];
            const int64_t rows = int64_t(n) * L0.nout;
            off -= 2 * rows;
            A_FOR( x, int64_t(n) * L0.nin )
            {
              const int k = int( x / L0.nin ), r = int( x % L0.nin );
              const DPNet& net = a.strip ? m.embedding[0] : v.base.embedding_net( ti, g.tj[e0+k] );
              const DPLayer& L = m.layers[ net.first_layer + l ];
              const double* D = P.emb + off + rows + int64_t(k) * L.nout;
              const double* gy = dy + int64_t(k) * v.maxw;
              double s = 0.0;
              for(int o=0;o<L.nout;o++) s += ( gy[o] * D[o] ) * m.weights[ L.w + size_t(r) * L.nout + o ];
              if( L.resnet == 1 ) s += gy[r];
              else if( L.resnet == 2 ) s += gy[r] + gy[r + L.nin];
              dx[int64_t(k) * v.maxw + r] = s;
            }
            A_SYNC();
            double* t = dy; dy = dx; dx = t;
          }
          A_FOR( k, n ) P.eds[k] = dy[int64_t(k) * v.maxw];
        }
        A_SYNC();
        // ---- environment rows -> dE/dd, forces, virials
        double fi[3] = { 0.0, 0.0, 0.0 }, vi[9] = { 0,0,0, 0,0,0, 0,0,0 };
        A_FOR( k, n )
        {
          const int64_t e = e0 + k;
          double drh[4];
          for(int c=0;c<4;c++) drh[c] = P.drh[4*k + c];
          drh[0] += P.eds[k];
          if( a.dotr )
          {
            const double* u = g.u + 3*e;
            const double* du = P.du + 3*k;
            if( g.vn[e] > 1e-12 )
            {
              const double p = u[0]*du[0] + u[1]*du[1] + u[2]*du[2];
              for(int c=0;c<3;c++) drh[1+c] += ( du[c] - u[c] * p ) / g.vn[e];
            }
            else for(int c=0;c<3;c++) drh[1+c] += du[c] / 1e-12;
          }
          const Vec3d d = { g.d[3*e], g.d[3*e+1], g.d[3*e+2] };
          DeepmdForceOp::EnvRow er;
          for(int c=0;c<4;c++) er.rh[c] = g.rh[4*e + c];
          er.r = g.r[e]; er.w = g.w[e]; er.dw = g.dw[e]; er.q = g.q[e];
          Vec3d gv = v.base.env_row_grad( d, er, drh, ti, g.tj[e] );
          gv = gv + d * ( P.dsw[k] * er.dw / er.r );
          const double gg[3] = { gv.x, gv.y, gv.z }, dv[3] = { d.x, d.y, d.z };
          for(int x=0;x<3;x++) fi[x] += gg[x];
          for(int x=0;x<3;x++) for(int y=0;y<3;y++) vi[3*x+y] += -gg[x] * dv[y];
          const int j = g.ej[e];
          for(int x=0;x<3;x++) ONIKA_CU_ATOMIC_ADD( f[ 3*size_t(j) + x ] , -gg[x] );
        }
        for(int x=0;x<3;x++) if( fi[x] != 0.0 ) ONIKA_CU_ATOMIC_ADD( f[ 3*size_t(i) + x ] , fi[x] );
        for(int x=0;x<9;x++) if( vi[x] != 0.0 ) ONIKA_CU_ATOMIC_ADD( virial_atom[ 9*size_t(i) + x ] , vi[x] );
      }
    };

#   undef A_FOR
#   undef A_SYNC

    // ------------------------------------------------------------------ driver

    struct AttenBuffers
    {
      mlip_utils::FlatBonds flat;
      CudaMMVector<int> nsel, na, ej, tj;
      CudaMMVector<int64_t> eoff, poff;
      CudaMMVector<double> d, rh, u, vn, r, w, dw, q, DESC, DDESC, f, energy_atom, virial_atom, XE, XP, XA, FX;
    };

    template<class T> inline void grow( CudaMMVector<T>& v, size_t n ) { if( v.size() < n ) v.resize( n ); }

    // the view of a se_atten model, or false when its embedding networks differ in widths (host path)
    inline bool make_view( const DeepmdContext& c, const DeepmdModelView& mv, const DeepmdAttenView& av, AttenView& v )
    {
      v.base = DeepmdForceOp{ mv };
      v.a = av;
      v.NL = av.nlayers; v.hd = av.hidden; v.ng = c.ng; v.m2 = c.axis_neuron; v.nnei = c.nnei; v.nt = c.ntypes;
      v.nd = c.ng * c.axis_neuron;
      const size_t nnet = av.strip ? 1 : c.embedding.size();
      if( nnet == 0 ) return false;
      const DPNet& n0 = c.embedding[0];
      v.nemb = n0.nlayers; v.ew = 0; v.maxw = 0;
      for(size_t k=0;k<nnet;k++)
      {
        const DPNet& net = c.embedding[k];
        if( net.nlayers != n0.nlayers ) return false;
        for(int l=0;l<net.nlayers;l++)
        {
          const DPLayer& L = c.layers[ net.first_layer + l ];
          const DPLayer& L0 = c.layers[ n0.first_layer + l ];
          if( L.nin != L0.nin || L.nout != L0.nout || L.b == size_t(-1) ) return false;
        }
      }
      for(int l=0;l<n0.nlayers;l++)
      {
        const DPLayer& L = c.layers[ n0.first_layer + l ];
        v.ew += L.nout;
        v.maxw = std::max( v.maxw, std::max( L.nin, L.nout ) );
      }
      if( c.layers[ n0.first_layer ].nin > 4 || c.layers[ n0.first_layer + n0.nlayers - 1 ].nout != c.ng ) return false;
      return true;
    }

    // gathered bonds, edges and chunks of one se_atten evaluation
    struct AttenPrepared
    {
      mlip_utils::BondsView bv;
      AttenEdges g;
      AttenScratchSizes sc;
      std::vector<int> cuts;
      int n_central = 0, mQ = 0;
      size_t n_nodes = 0;
    };

    // bonds, nnei nearest neighbours, geometry, zeroed outputs (f, energy_atom, virial_atom), chunks of atoms whose scratch (plus extra_ka
    // values per atom) fits scratch_gb
    template<class GridT, class LaunchT>
    inline void atten_gpu_prepare( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                   const DeepmdContext& c, const AttenView& v, const std::vector<int>& species_type,
                                   AttenBuffers& B, double scratch_gb, int extra_ka, const LaunchT& pec, AttenPrepared& P )
    {
      mlip_utils::OutputsView out;
      mlip_utils::gather_bonds_gpu( grid, chunk_neighbors, domain, species_type, c.ntypes, c.rcut, false, B.flat, P.bv, out, pec );
      const mlip_utils::BondsView& bv = P.bv;
      const int n_central = bv.n_central;
      const size_t n_nodes = bv.n_nodes;
      P.n_central = n_central; P.n_nodes = n_nodes;

      // ---- edges (DPA3's count kernel: nnei nearest within rcut, no angle edges), pairs
      dpa3_gpu::Dpa3View cv;
      cv.rc = c.rcut; cv.nnei = c.nnei; cv.asel = 0; cv.arc = 0.0;
      grow( B.nsel, n_central ); grow( B.na, n_central );
      pec.flat( n_central, dpa3_gpu::CountFunctor{ cv, bv, B.nsel.data(), B.na.data() }, "atten_count" );
      grow( B.eoff, size_t(n_central) + 1 ); grow( B.poff, size_t(n_central) + 1 );
      B.eoff[0] = 0; B.poff[0] = 0;
      for(int qn=0;qn<n_central;qn++) { B.eoff[qn+1] = B.eoff[qn] + B.nsel[qn]; B.poff[qn+1] = B.poff[qn] + int64_t( B.nsel[qn] ) * B.nsel[qn]; }
      const int64_t E = B.eoff[n_central];
      grow( B.ej, E + 1 ); grow( B.tj, E + 1 );
      grow( B.d, 3*size_t(E) + 1 ); grow( B.rh, 4*size_t(E) + 1 ); grow( B.u, 3*size_t(E) + 1 );
      for(auto* x : { &B.vn, &B.r, &B.w, &B.dw, &B.q }) grow( *x, size_t(E) + 1 );
      P.g = AttenEdges{ bv.central_atoms, bv.type, B.eoff.data(), B.poff.data(), B.ej.data(), B.tj.data(), B.d.data(), B.rh.data(), B.u.data(),
                    B.vn.data(), B.r.data(), B.w.data(), B.dw.data(), B.q.data() };
      pec.block( n_central, GeometryFunctor{ v, bv, P.g }, "atten_geometry" );

      // ---- outputs
      grow( B.DESC, n_nodes * v.nd + 1 ); grow( B.DDESC, n_nodes * v.nd + 1 );
      grow( B.f, 3 * n_nodes + 1 ); grow( B.energy_atom, n_nodes + 1 ); grow( B.virial_atom, 9 * n_nodes + 1 );
      pec.flat( 3 * n_nodes, dpa3_gpu::ZeroFunctor{ B.f.data() }, "atten_zero" );
      pec.flat( 9 * n_nodes, dpa3_gpu::ZeroFunctor{ B.virial_atom.data() }, "atten_zero" );
      pec.flat( n_nodes, dpa3_gpu::ZeroFunctor{ B.energy_atom.data() }, "atten_zero" );

      // ---- chunks
      scratch_sizes( v, P.sc.ke, P.sc.kp, P.sc.ka );
      dpa3_gpu::make_chunks( B.eoff.data(), B.poff.data(), n_central, P.sc.ke, P.sc.kp, P.sc.ka + extra_ka, scratch_gb * 1e9 / 8.0, P.cuts );
      int64_t mE = 0, mP = 0; int mQ = 0;
      for(size_t k=0;k+1<P.cuts.size();k++)
      {
        mE = std::max( mE, B.eoff[P.cuts[k+1]] - B.eoff[P.cuts[k]] );
        mP = std::max( mP, B.poff[P.cuts[k+1]] - B.poff[P.cuts[k]] );
        mQ = std::max( mQ, P.cuts[k+1] - P.cuts[k] );
      }
      P.mQ = mQ;
      grow( B.XE, size_t( mE ) * P.sc.ke + 1 ); grow( B.XP, size_t( mP ) * P.sc.kp + 1 ); grow( B.XA, size_t( mQ ) * P.sc.ka + 1 );
      P.sc.XE = B.XE.data(); P.sc.XP = B.XP.data(); P.sc.XA = B.XA.data();
    }

    // chunk k of the atoms: sets the scratch origin, returns its number of atoms
    inline size_t set_chunk( AttenPrepared& P, const AttenBuffers& B, size_t k )
    {
      P.sc.q0 = P.cuts[k]; P.sc.e0 = B.eoff[P.cuts[k]]; P.sc.p0 = B.poff[P.cuts[k]];
      return size_t( P.cuts[k+1] - P.cuts[k] );
    }

    template<class GridT, class LaunchT>
    inline void atten_gpu_compute( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                   const DeepmdContext& c, const AttenView& v, const std::vector<int>& species_type,
                                   AttenBuffers& B, double scratch_gb, const LaunchT& pec )
    {
      using namespace exanb;
      static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;
      static constexpr double conv_energy = EXASTAMP_CONST_QUANTITY( 1. * eV );
      const DeepmdModelView& m = v.base.m;
      const size_t* cpoff = grid.cell_particle_offset_data();

      // fitting sizes
      int wmax = 1, nlmax = 1;
      const int nfit = m.fitting_mixed_types ? 1 : c.ntypes;
      for(int t=0;t<nfit;t++)
      {
        const DPNet& net = c.fitting[t];
        nlmax = std::max( nlmax, net.nlayers );
        for(int l=0;l<net.nlayers;l++) wmax = std::max( wmax, c.layers[ net.first_layer + l ].nout );
      }
      const int concat = v.a.concat_output_tebd ? 1 : 0;
      const int din = v.nd + ( concat ? v.a.tebd_dim : 0 );
      const int gw = std::max( wmax, din );
      const int kx = gw + 2 * nlmax * wmax + 3 * gw;

      AttenPrepared P;
      atten_gpu_prepare( grid, chunk_neighbors, domain, c, v, species_type, B, scratch_gb, kx, pec, P );
      grow( B.FX, size_t( P.mQ ) * kx + 1 );

      // ---- per chunk of atoms: forward, fitting, backward
      for(size_t k=0;k+1<P.cuts.size();k++)
      {
        const size_t nq = set_chunk( P, B, k );
        pec.block( nq, ForwardFunctor{ v, P.g, P.sc, B.DESC.data() }, "atten_forward" );
        pec.block( nq, dpa3_gpu::FitFunctor{ m, v.nd, v.a.tebd_dim, concat, v.a.tebd, P.bv.central_atoms + P.sc.q0, P.bv.type, B.DESC.data(), B.DDESC.data(),
                                             B.energy_atom.data(), B.FX.data(), kx, wmax, gw }, "atten_fit" );
        pec.block( nq, BackwardFunctor{ v, P.g, P.sc, B.DDESC.data(), B.f.data(), B.virial_atom.data() }, "atten_backward" );
      }
      pec.flat( grid.number_of_cells(), dpa3_gpu::ScatterFunctor<typename GridT::CellParticles, has_virial_field>{ grid.kernel_cells( pec.gpu() ), cpoff, B.f.data(),
                B.energy_atom.data(), B.virial_atom.data(), conv_energy }, "atten_scatter" );
    }
  }
}

namespace onika
{
  namespace parallel
  {
    template<> struct BlockParallelForFunctorTraits< exaStamp::atten_gpu::GeometryFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::atten_gpu::ForwardFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::atten_gpu::BackwardFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

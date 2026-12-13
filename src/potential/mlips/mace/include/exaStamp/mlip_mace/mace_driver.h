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

// MACE evaluation on the host (OpenMP): the program of mace_model.h run forward, then backward with hand-written
// vector-Jacobian products, on flat atoms and the CSR bonds of the central atoms.
//
// Graph: n_nodes flat atoms (central atoms and ghosts), the central ones listed by central_atoms; bond q of central atom i
// (offset[i] <= q < offset[i+1]) has sender nbh[q] and r_ij = r_sender - r_i (the edge vector of MACE, from sender to
// receiver, is -r_ij). Message passing: a node value read at the senders of bonds (conv input, edge_mlp input A) is
// either computed on every atom, when it depends on the species only, or computed on the central atoms then copied to
// the ghosts by the exchange callback before the first reader; in the backward pass the gradients that reach ghost
// rows are summed into the owners by the same callback before the producer's own backward. Gradients only flow
// through values that depend on the bond geometry (r and Y).
//
// Outputs (eV, eV/Angstrom), added into: forces on every flat atom (ghosts included, to fold back to the owners), the
// energy of each central atom, and per-atom virials (xx yy zz xy xz yz): the virial of each bond on its central atom,
// -0.5 (v (x) g + g (x) v) with v the edge vector and g = dE/dv.

#pragma once

#include <exaStamp/mlip_mace/mace_model.h>
#include <exaStamp/mlip_mace/mace_spline.h>
#include <exaStamp/mlip_mace/mace_sh.h>

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <ostream>
#include <vector>

namespace exaStamp
{
  namespace mlip_mace
  {
    struct MaceGraph
    {
      int n_nodes = 0;
      const int* type = nullptr;        // [n_nodes] model element, -1: not in the model
      int n_central = 0;
      const int* central_atoms = nullptr;       // [n_central] central atoms
      const int64_t* offset = nullptr;  // [n_nodes+1] bonds of each atom (ghosts have none)
      const int* nbh = nullptr;         // [nbonds] sender
      const double* rij = nullptr;      // [nbonds][3] r_sender - r_receiver
    };

    struct MaceOutputs
    {
      double* f = nullptr;              // [n_nodes][3]
      double* energy_atom = nullptr;          // [n_nodes]
      double* virial_atom = nullptr;          // [n_nodes][6] or nullptr
    };

    // rows of a node buffer (row values, row stride = row) to the ghosts (to_ghost) or from the ghosts, summed
    using MaceExchange = std::function<void( double* buf , size_t row , bool to_ghost )>;

    struct MaceWork
    {
      std::vector< std::vector<double> > val, grad;
      std::vector<int> rcv;             // [nbonds] receiver
      std::vector<int64_t> soff;        // [n_nodes+1] sender CSR
      std::vector<int64_t> sbond;       // [nbonds] bonds by sender, ascending
      std::vector<int> all;             // atoms in the model (central and ghosts)
      std::vector<double> gvec;         // [nbonds][3] dE / d(edge vector)
      std::vector<double> scratch;      // edge_mlp: per bond gradient of the first layer; conv: per bond sender shares
      // bond chunks (radial values above edge_memory_gb recomputed by node ranges for each consumer)
      double edge_memory_gb = 8.0;
      size_t last_chunks = 0;           // chunks of the last call (1: none)
      const MaceProgram* plan_for = nullptr;
      MaceChunkPlan plan;
      std::vector<double> rbuf, gbuf;   // [chunk bonds][radial width] values and gradients
      std::vector<int64_t> qoff;        // [n_nodes+1] central atoms before each node
      std::vector<int> qmap;            // [n_central] central atoms in node order
      const MaceSpline* spline = nullptr;   // radial tables (radial ops without a table: exact MLP)
      // per op seconds (forward, backward), summed over calls; geometry and forces in the last slot
      std::vector<double> t_fwd, t_bwd;
      long calls = 0;
    };

    // ---------------------------------------------------------------- scalar functions

    static inline double mace_act(int fn, double x)
    {
      switch( fn )
      {
        case MACE_ACT_SILU: return x / ( 1.0 + std::exp(-x) );
        case MACE_ACT_TANH: return std::tanh(x);
        case MACE_ACT_ABS: return std::abs(x);
        case MACE_ACT_SIGMOID: return 1.0 / ( 1.0 + std::exp(-x) );
        default: return x;
      }
    }
    static inline double mace_dact(int fn, double x)
    {
      switch( fn )
      {
        case MACE_ACT_SILU: { const double s = 1.0 / ( 1.0 + std::exp(-x) ); return s * ( 1.0 + x * ( 1.0 - s ) ); }
        case MACE_ACT_TANH: { const double t = std::tanh(x); return 1.0 - t * t; }
        case MACE_ACT_ABS: return x > 0 ? 1.0 : ( x < 0 ? -1.0 : 0.0 );
        case MACE_ACT_SIGMOID: { const double s = 1.0 / ( 1.0 + std::exp(-x) ); return s * ( 1.0 - s ); }
        default: return 1.0;
      }
    }

    // polynomial envelope of MACE and its derivative, zero beyond rmax
    static inline void mace_poly_cutoff(double r, double rmax, int p, double& f, double& df)
    {
      if( r >= rmax ) { f = 0.0; df = 0.0; return; }
      const double u = r / rmax;
      const double up = std::pow( u, p );
      const double c1 = 0.5 * ( p + 1.0 ) * ( p + 2.0 ), c2 = p * ( p + 2.0 ), c3 = 0.5 * p * ( p + 1.0 );
      f = 1.0 - c1 * up + c2 * up * u - c3 * up * u * u;
      df = 0.5 * p * ( p + 1.0 ) * ( p + 2.0 ) * ( - up / u + 2.0 * up - up * u ) / rmax;
    }

    // transformed distance x(r) and the radial basis with its r derivative (db may be null); cut, dcut: envelope
    static inline void mace_radial_basis(const MaceRadialBasis& rb, double r, int ts, int tr, double* b, double* db, double& cut, double& dcut)
    {
      mace_poly_cutoff( r, rb.cut_rmax, rb.cut_p, cut, dcut );
      double x = r, dx = 1.0;
      if( rb.transform == 1 )
      {
        const double r0 = 0.5 * ( rb.radii[ts] + rb.radii[tr] );
        const double u = r / r0;
        const double uq = std::pow( u, rb.tq ), uqp = std::pow( u, rb.tq - rb.tp );
        const double den = 1.0 + uqp;
        const double g = rb.ta * uq / den;
        const double dg = rb.ta * ( rb.tq * uq / u * den - uq * ( rb.tq - rb.tp ) * uqp / u ) / ( den * den );
        x = 1.0 / ( 1.0 + g );
        dx = - dg / ( ( 1.0 + g ) * ( 1.0 + g ) ) / r0;
      }
      else if( rb.transform == 2 )
      {
        const double r0 = rb.radii[ts] + rb.radii[tr];
        const double p0 = 0.75 * r0, p1 = ( 4.0 / 3.0 ) * r0, m = 0.5 * ( p0 + p1 );
        const double al = rb.talpha / ( p1 - p0 );
        const double t = std::tanh( al * ( r - m ) );
        x = p0 + ( r - p0 ) * 0.5 * ( 1.0 + t );
        dx = 0.5 * ( 1.0 + t ) + ( r - p0 ) * 0.5 * al * ( 1.0 - t * t );
      }
      const int n = rb.nbasis;
      if( rb.basis == 0 )
      {
        for(int k=0;k<n;k++)
        {
          const double w = rb.bw[k], s = std::sin( w * x ), c = std::cos( w * x );
          b[k] = rb.prefactor * s / x;
          if( db ) db[k] = rb.prefactor * ( w * c * x - s ) / ( x * x ) * dx;
        }
      }
      else if( rb.basis == 1 )
      {
        for(int k=0;k<n;k++)
        {
          const double d = x - rb.bw[k], e = std::exp( rb.gcoeff * d * d );
          b[k] = e;
          if( db ) db[k] = 2.0 * rb.gcoeff * d * e * dx;
        }
      }
      else
      {
        double t0 = 1.0, t1 = x, d0 = 0.0, d1 = 1.0;
        for(int k=0;k<n;k++)
        {
          b[k] = t1;
          if( db ) db[k] = d1 * dx;
          const double t2 = 2.0 * x * t1 - t0, d2 = 2.0 * t1 + 2.0 * x * d1 - d0;
          t0 = t1; t1 = t2; d0 = d1; d1 = d2;
        }
      }
    }

    // dense layer with its tangent (dx, dy may be null): y = act( ln( x W + b ) )
    static inline void mace_dense_fwd(const MaceDense& L, const double* x, const double* dx, double* y, double* dy)
    {
      for(int o=0;o<L.nout;o++) { y[o] = L.b.empty() ? 0.0 : L.b[o]; if( dy ) dy[o] = 0.0; }
      for(int i=0;i<L.nin;i++)
      {
        const double* w = L.w.data() + size_t(i) * L.nout;
        const double xi = x[i];
        for(int o=0;o<L.nout;o++) y[o] += xi * w[o];
        if( dy ) { const double dxi = dx[i]; for(int o=0;o<L.nout;o++) dy[o] += dxi * w[o]; }
      }
      if( !L.lng.empty() )
      {
        const int n = L.nout;
        double mean = 0.0, var = 0.0;
        for(int o=0;o<n;o++) mean += y[o];
        mean /= n;
        for(int o=0;o<n;o++) var += ( y[o] - mean ) * ( y[o] - mean );
        var /= n;
        const double is = 1.0 / std::sqrt( var + L.ln_eps );
        double dmean = 0.0, dnh = 0.0;
        if( dy )
        {
          for(int o=0;o<n;o++) dmean += dy[o];
          dmean /= n;
          for(int o=0;o<n;o++) dnh += ( y[o] - mean ) * is * dy[o];
          dnh /= n;
        }
        for(int o=0;o<n;o++)
        {
          const double nh = ( y[o] - mean ) * is;
          if( dy ) dy[o] = L.lng[o] * ( dy[o] - dmean - nh * dnh ) * is;
          y[o] = nh * L.lng[o] + L.lnb[o];
        }
      }
      if( L.act >= 0 )
        for(int o=0;o<L.nout;o++)
        {
          if( dy ) dy[o] *= L.cst * mace_dact( L.act, y[o] );
          y[o] = L.cst * mace_act( L.act, y[o] );
        }
    }

    // ---------------------------------------------------------------- radial MLP on tiles of bonds

    static constexpr int kMaceTile = 48;

    // Y[b][o] = bias[o] (or 0) + sum_{k<K} X[b][k] W[k][o], o < n, for the B rows of a tile; W as panels of
    // kMacePanel columns (mace_pack_panels). Register micro-tiles of MR rows x one panel; a panel (K x 8 doubles) stays
    // in L1 while the row groups of the tile go by.
    template<int MR>
    static inline void mace_panel_rows(int K, const double* X, int ldx, const double* wp, const double* bias, double* Y, int ldy, int on)
    {
      constexpr int NC = kMacePanel;
      double acc[MR][NC];
      for(int r=0;r<MR;r++) for(int c=0;c<NC;c++) acc[r][c] = bias ? bias[c] : 0.0;
      for(int k=0;k<K;k++)
      {
        const double* w = wp + size_t(k) * NC;
        for(int r=0;r<MR;r++)
        {
          const double x = X[ size_t(r) * ldx + k ];
#         pragma omp simd
          for(int c=0;c<NC;c++) acc[r][c] += x * w[c];
        }
      }
      for(int r=0;r<MR;r++) for(int c=0;c<on;c++) Y[ size_t(r) * ldy + c ] = acc[r][c];
    }

    static inline void mace_tile_gemm(int B, int K, int n, const double* X, int ldx, const double* Wp, const double* bias, double* Y, int ldy)
    {
      constexpr int NC = kMacePanel, MR = 6;
      const int nb = ( n + NC - 1 ) / NC;
      double bpad[NC];
      for(int j=0;j<nb;j++)
      {
        const double* wp = Wp + size_t(j) * K * NC;
        const int o0 = j * NC, on = std::min( NC , n - o0 );
        const double* bj = nullptr;
        if( bias ) { for(int c=0;c<NC;c++) bpad[c] = c < on ? bias[o0+c] : 0.0; bj = bpad; }
        int b = 0;
        for(;b+MR<=B;b+=MR) mace_panel_rows<MR>( K, X + size_t(b) * ldx, ldx, wp, bj, Y + size_t(b) * ldy + o0, ldy, on );
        for(;b<B;b++) mace_panel_rows<1>( K, X + size_t(b) * ldx, ldx, wp, bj, Y + size_t(b) * ldy + o0, ldy, on );
      }
    }

    // layer norm and activation of a dense layer, in place on the B rows of a tile; keeps what its VJP needs when
    // pre (activation inputs), nh (normalized values) and is (inverse deviations) are given
    static inline void mace_dense_tile_post(const MaceDense& L, int B, double* Y, int ldy, double* pre, double* nh, double* is)
    {
      const int n = L.nout;
      for(int b=0;b<B;b++)
      {
        double* y = Y + size_t(b) * ldy;
        if( !L.lng.empty() )
        {
          double mean = 0.0, var = 0.0;
          for(int o=0;o<n;o++) mean += y[o];
          mean /= n;
          for(int o=0;o<n;o++) var += ( y[o] - mean ) * ( y[o] - mean );
          var /= n;
          const double s = 1.0 / std::sqrt( var + L.ln_eps );
          if( is ) is[b] = s;
          for(int o=0;o<n;o++)
          {
            const double v = ( y[o] - mean ) * s;
            if( nh ) nh[ size_t(b) * n + o ] = v;
            y[o] = v * L.lng[o] + L.lnb[o];
          }
        }
        if( L.act >= 0 )
          for(int o=0;o<n;o++)
          {
            if( pre ) pre[ size_t(b) * n + o ] = y[o];
            y[o] = L.cst * mace_act( L.act, y[o] );
          }
      }
    }

    // VJP of mace_dense_tile_post, in place: G holds the gradients of the layer outputs, then of the linear outputs
    static inline void mace_dense_tile_post_vjp(const MaceDense& L, int B, double* Gy, int ldg, const double* pre, const double* nh, const double* is)
    {
      const int n = L.nout;
      for(int b=0;b<B;b++)
      {
        double* g = Gy + size_t(b) * ldg;
        if( L.act >= 0 ) for(int o=0;o<n;o++) g[o] *= L.cst * mace_dact( L.act, pre[ size_t(b) * n + o ] );
        if( !L.lng.empty() )
        {
          const double* v = nh + size_t(b) * n;
          double m1 = 0.0, m2 = 0.0;
          for(int o=0;o<n;o++) { g[o] *= L.lng[o]; m1 += g[o]; m2 += g[o] * v[o]; }
          m1 /= n; m2 /= n;
          for(int o=0;o<n;o++) g[o] = is[b] * ( g[o] - m1 - v[o] * m2 );
        }
      }
    }

    // radial op on a tile of B bonds. Forward (gR null): R[b][0..n_out) written, row stride ldR. Backward (gR given,
    // dE/dR with row stride ldR): gr[b] += dE/dr. The hidden layers are recomputed in the backward and the wide last
    // layer only when its outputs enter the chain rule (activation, layer norm, tanh_sq, cutoff applied after it).
    static inline void mace_radial_tile(const MaceOp& op, int B, const double* r, const int* ts, const int* tr, double* R, const double* gR, size_t ldR, double* gr, std::vector<double>& buf,
                                        const std::vector<int>* gsel = nullptr)
    {
      const int nb = op.rb.nbasis;
      const bool bwd = gR != nullptr;
      // workspace: basis, its derivative, cutoff and derivative, then per layer input / pre-activation / normalized / is
      size_t need = size_t(B) * ( 2 * nb + 2 );
      for(const auto& G : op.groups)
      {
        size_t ng = 0; int wi = nb + ( G.pair ? G.src_w + G.tgt_w : 0 );
        for(const auto& L : G.layers) { ng += size_t(B) * ( wi + 2 * L.nout + 1 ); wi = L.nout; }
        ng += 2 * size_t(B) * wi;  // last output and its gradient
        need += ng;
      }
      if( buf.size() < need ) buf.resize( need );
      double* bs = buf.data(); double* dbs = bs + size_t(B) * nb; double* cut = dbs + size_t(B) * nb; double* dcut = cut + B;
      for(int b=0;b<B;b++)
      {
        mace_radial_basis( op.rb, r[b], ts[b], tr[b], bs + size_t(b) * nb, bwd ? dbs + size_t(b) * nb : nullptr, cut[b], dcut[b] );
        if( op.rb.apply_cutoff )
          for(int k=0;k<nb;k++) { if( bwd ) dbs[ size_t(b) * nb + k ] = dbs[ size_t(b) * nb + k ] * cut[b] + bs[ size_t(b) * nb + k ] * dcut[b]; bs[ size_t(b) * nb + k ] *= cut[b]; }
      }
      double* ws = dcut + B;
      const int ngr = gsel ? int( gsel->size() ) : int( op.groups.size() );
      for(int gq=0;gq<ngr;gq++)
      {
        const auto& G = op.groups[ gsel ? (*gsel)[gq] : gq ];
        const int nl = int( G.layers.size() );
        const MaceDense& LL = G.layers.back();
        const bool post_last = LL.act >= 0 || !LL.lng.empty() || G.tanh_sq || !op.rb.apply_cutoff;
        // layer inputs, carved from the workspace
        std::vector<double*> X( nl + 1 ), pre( nl ), nh( nl ), is( nl );
        int w0 = nb + ( G.pair ? G.src_w + G.tgt_w : 0 );
        double* p = ws;
        {
          int wi = w0;
          for(int l=0;l<nl;l++) { X[l] = p; p += size_t(B) * wi; pre[l] = p; p += size_t(B) * G.layers[l].nout; nh[l] = p; p += size_t(B) * G.layers[l].nout; is[l] = p; p += B; wi = G.layers[l].nout; }
          X[nl] = p; p += size_t(B) * wi;
        }
        double* gz = p;
        for(int b=0;b<B;b++)
        {
          double* x = X[0] + size_t(b) * w0;
          for(int k=0;k<nb;k++) x[k] = bs[ size_t(b) * nb + k ];
          if( G.pair )
          {
            for(int k=0;k<G.src_w;k++) x[nb+k] = G.src[ size_t(ts[b]) * G.src_w + k ];
            for(int k=0;k<G.tgt_w;k++) x[nb+G.src_w+k] = G.tgt[ size_t(tr[b]) * G.tgt_w + k ];
          }
        }
        const int nfwd = ( bwd && !post_last ) ? nl - 1 : nl;
        for(int l=0;l<nfwd;l++)
        {
          const MaceDense& L = G.layers[l];
          mace_tile_gemm( B, L.nin, L.nout, X[l], L.nin, L.wp.data(), L.b.empty() ? nullptr : L.b.data(), X[l+1], L.nout );
          mace_dense_tile_post( L, B, X[l+1], L.nout, bwd ? pre[l] : nullptr, bwd ? nh[l] : nullptr, bwd ? is[l] : nullptr );
        }
        const int nc = G.ncol;
        if( !bwd )
        {
          for(int b=0;b<B;b++)
          {
            const double* z = X[nl] + size_t(b) * nc;
            double* y = R + size_t(b) * ldR + G.col;
            for(int c=0;c<nc;c++)
            {
              double v = z[c];
              if( G.tanh_sq ) v = std::tanh( v * v );
              if( !op.rb.apply_cutoff ) v *= cut[b];
              y[c] = v;
            }
          }
          continue;
        }
        // gradient of the last layer outputs
        for(int b=0;b<B;b++)
        {
          const double* g = gR + size_t(b) * ldR + G.col;
          double* gzb = gz + size_t(b) * nc;
          if( !post_last ) { for(int c=0;c<nc;c++) gzb[c] = g[c]; continue; }
          const double* z = X[nl] + size_t(b) * nc;
          double s = 0.0;
          for(int c=0;c<nc;c++)
          {
            double v = z[c], dv = 1.0;
            if( G.tanh_sq ) { const double t = std::tanh( v * v ); dv = ( 1.0 - t * t ) * 2.0 * v; v = t; }
            if( !op.rb.apply_cutoff ) { s += g[c] * v; dv *= cut[b]; }
            gzb[c] = g[c] * dv;
          }
          if( !op.rb.apply_cutoff ) gr[b] += s * dcut[b];
        }
        // back through the layers; the gradient of layer l's input overwrites X[l] (no longer needed)
        double* gcur = gz;
        for(int l=nl-1;l>=0;l--)
        {
          const MaceDense& L = G.layers[l];
          mace_dense_tile_post_vjp( L, B, gcur, L.nout, pre[l], nh[l], is[l] );
          const int nin = l == 0 ? nb : L.nin;   // only the basis part of the first input depends on r
          mace_tile_gemm( B, L.nout, nin, gcur, L.nout, L.wtp.data(), nullptr, X[l], L.nin );
          gcur = X[l];
        }
        for(int b=0;b<B;b++)
        {
          double s = 0.0;
          for(int k=0;k<nb;k++) s += gcur[ size_t(b) * w0 + k ] * dbs[ size_t(b) * nb + k ];
          gr[b] += s;
        }
      }
    }

    // ZBL pair energy of one bond (half, on the receiver) and its r derivative
    static inline double mace_zbl_edge(const MaceOp& op, double r, int ts, int tr, double& dv)
    {
      const double Zu = op.zZ[ts], Zv = op.zZ[tr];
      const double aa = op.a_pref * 0.529 / ( std::pow( Zu, op.a_exp ) + std::pow( Zv, op.a_exp ) );
      const double ra = r / aa;
      static const double bk[4] = { 3.2, 0.9423, 0.4028, 0.2016 };
      double phi = 0.0, dphi = 0.0;
      for(int k=0;k<4;k++) { const double e = op.zc[k] * std::exp( - bk[k] * ra ); phi += e; dphi -= bk[k] * e / aa; }
      const double pre = 14.3996 * Zu * Zv;
      const double v = pre / r * phi, dvr = pre * ( dphi / r - phi / ( r * r ) );
      double cut, dcut;
      mace_poly_cutoff( r, op.zradii[ts] + op.zradii[tr], op.zp, cut, dcut );
      dv = 0.5 * ( dvr * cut + v * dcut );
      return 0.5 * v * cut;
    }

    // ---------------------------------------------------------------- evaluation

    static inline void mace_compute( const MaceProgram& P, const MaceGraph& G, const MaceOutputs& out, const MaceExchange& exchange, MaceWork& W, bool want_forces = true )
    {
      const int N = G.n_nodes, n_central = G.n_central;
      const int64_t* offset = G.offset;
      const size_t nbonds = N > 0 ? size_t( offset[N] ) : 0;
      const int nY = P.nY();
      const int lmax = P.sh_lmax;
      const int* type = G.type;

      // bond receivers, sender CSR, atoms of the model
      W.rcv.resize( nbonds );
#     pragma omp parallel for schedule(static)
      for(int q=0;q<n_central;q++) { const int i = G.central_atoms[q]; for(int64_t e=offset[i];e<offset[i+1];e++) W.rcv[e] = i; }
      W.soff.assign( size_t(N) + 1, 0 );
      for(size_t e=0;e<nbonds;e++) ++ W.soff[ size_t( G.nbh[e] ) + 1 ];
      for(int i=0;i<N;i++) W.soff[i+1] += W.soff[i];
      W.sbond.resize( nbonds );
      {
        std::vector<int64_t> cur( W.soff.begin(), W.soff.end() - 1 );
        for(size_t e=0;e<nbonds;e++) W.sbond[ cur[ G.nbh[e] ]++ ] = int64_t(e);
      }
      W.all.clear();
      for(int i=0;i<N;i++) if( type[i] >= 0 ) W.all.push_back( i );
      const int nall = int( W.all.size() );

      // bond chunks: when the radial values (and gradients) exceed edge_memory_gb, each consumer recomputes them by node
      // ranges [cnode[c], cnode[c+1]) whose bonds [offset[i0], offset[i1]) fit in rbuf / gbuf; receivers of a range:
      // qmap[ qoff[i0] .. qoff[i1] )
      const size_t nv = P.values.size();
      if( W.plan_for != &P ) { W.plan = mace_chunk_plan( P ); W.plan_for = &P; }
      std::vector<int> chunked( nv, 0 );
      std::vector<int> cnode( 1, 0 );
      int wchunk = 0;
      {
        const double per = want_forces ? 16.0 : 8.0;   // value and gradient
        double full = 0.0;
        for(size_t k=0;k<nv;k++) if( W.plan.chunkable[k] ) { full += per * double(nbonds) * P.values[k].width; wchunk = std::max( wchunk, P.values[k].width ); }
        if( wchunk > 0 && full > W.edge_memory_gb * 1e9 )
        {
          chunked = W.plan.chunkable;
          const int64_t cap = std::max( int64_t(1024), int64_t( W.edge_memory_gb * 1e9 / ( per * wchunk ) ) );
          size_t maxb = 0;
          while( cnode.back() < N )
          {
            const int i0 = cnode.back();
            int i1 = int( std::upper_bound( offset + i0 + 1, offset + N + 1, offset[i0] + cap ) - offset ) - 1;
            if( i1 <= i0 ) i1 = i0 + 1;
            cnode.push_back( i1 );
            maxb = std::max( maxb, size_t( offset[i1] - offset[i0] ) );
          }
          W.qoff.assign( size_t(N) + 1, 0 );
          for(int q=0;q<n_central;q++) W.qoff[ size_t( G.central_atoms[q] ) + 1 ] = 1;
          for(int i=0;i<N;i++) W.qoff[i+1] += W.qoff[i];
          W.qmap.resize( n_central );
          for(int q=0;q<n_central;q++) W.qmap[ W.qoff[ G.central_atoms[q] ] ] = G.central_atoms[q];
          W.rbuf.resize( maxb * wchunk );
          if( want_forces ) W.gbuf.resize( maxb * wchunk );
        }
        else
        {
          cnode.push_back( N );
          std::vector<double>().swap( W.rbuf ); std::vector<double>().swap( W.gbuf );
        }
      }
      W.last_chunks = cnode.size() - 1;

      // buffers
      W.val.resize( nv ); W.grad.resize( nv );
      for(size_t v=0;v<nv;v++)
      {
        const MaceValue& V = P.values[v];
        if( chunked[v] ) { std::vector<double>().swap( W.val[v] ); std::vector<double>().swap( W.grad[v] ); continue; }
        const size_t n = ( V.kind == MACE_EDGE ? nbonds : size_t(N) ) * V.width;
        W.val[v].resize( n );   // every value is written before it is read (rows of the op, ghosts by the exchange)
        if( want_forces && V.needs_grad )
        {
          W.grad[v].resize( n );
          double* g = W.grad[v].data();
#         pragma omp parallel for schedule(static)
          for(size_t k=0;k<n;k++) g[k] = 0.0;
        }
        else W.grad[v].clear();
      }

      // r and Y; edge vector v = -r_ij
      {
        double* R = W.val[kMaceR].data();
        double* Y = W.val[kMaceY].data();
#       pragma omp parallel for schedule(static)
        for(size_t e=0;e<nbonds;e++)
        {
          const double* d = G.rij + 3 * e;
          const double r = std::sqrt( d[0]*d[0] + d[1]*d[1] + d[2]*d[2] );
          R[e] = r;
          sph::eval<double>( lmax, -d[0] / r, -d[1] / r, -d[2] / r, Y + e * nY );
        }
      }

      // rows of an op: every atom of the model for species-only values, else the central atoms
      auto for_rows = [&](bool local, auto func)
      {
        if( local )
        {
#         pragma omp parallel for schedule(static)
          for(int k=0;k<nall;k++) func( W.all[k] );
        }
        else
        {
#         pragma omp parallel for schedule(dynamic, 16)
          for(int k=0;k<n_central;k++) func( G.central_atoms[k] );
        }
      };

      // radial groups gs of op rop on bonds [eb,ee): values into Rb (rows e - eb) in the forward pass, dE/dr into gr from
      // the gradients gRb (rows e - eb) in the backward pass
      auto radial_range = [&](const MaceOp& rop, const std::vector<int>* gs, size_t eb, size_t ee, double* Rb, const double* gRb, double* gr)
      {
        const double* r = W.val[kMaceR].data();
        const size_t ldR = size_t( P.values[rop.out].width );
        const MaceSplineTable* T = W.spline ? W.spline->of( int( &rop - P.ops.data() ) ) : nullptr;
        if( T != nullptr )
        {
          // tables: A + t ( B + t ( C + t D ) ) on the bond's interval, dR/dr = ( B + t ( 2 C + 3 t D ) ) / h
          const int ngr = gs ? int( gs->size() ) : int( rop.groups.size() );
          const size_t nc = size_t( T->ncol );
#         pragma omp parallel for schedule(static)
          for(size_t e=eb;e<ee;e++)
          {
            const int tab = T->tab_of[ size_t( type[ G.nbh[e] ] ) * T->n_el + type[ W.rcv[e] ] ];
            double t, ih;
            const double* A = T->row( tab, r[e], t, ih );
            const double* B = A + nc; const double* C = B + nc; const double* D = C + nc;
            if( Rb )
            {
              double* y = Rb + ( e - eb ) * ldR;
              for(int gq=0;gq<ngr;gq++)
              {
                const auto& Gr = rop.groups[ gs ? (*gs)[gq] : gq ];
#               pragma omp simd
                for(int c=Gr.col;c<Gr.col+Gr.ncol;c++) y[c] = A[c] + t * ( B[c] + t * ( C[c] + t * D[c] ) );
              }
            }
            else
            {
              const double* g = gRb + ( e - eb ) * ldR;
              double s = 0.0;
              for(int gq=0;gq<ngr;gq++)
              {
                const auto& Gr = rop.groups[ gs ? (*gs)[gq] : gq ];
#               pragma omp simd reduction(+:s)
                for(int c=Gr.col;c<Gr.col+Gr.ncol;c++) s += g[c] * ( B[c] + t * ( 2.0 * C[c] + 3.0 * t * D[c] ) );
              }
              gr[e] += s * ih;
            }
          }
          return;
        }
        const size_t ntiles = ( ee - eb + kMaceTile - 1 ) / kMaceTile;
#       pragma omp parallel
        {
          std::vector<double> buf;
          int ts[kMaceTile], tr[kMaceTile];
#         pragma omp for schedule(dynamic, 2)
          for(size_t t=0;t<ntiles;t++)
          {
            const size_t e0 = eb + t * kMaceTile; const int B = int( std::min( ee - e0 , size_t(kMaceTile) ) );
            for(int b=0;b<B;b++) { ts[b] = type[ G.nbh[e0+b] ]; tr[b] = type[ W.rcv[e0+b] ]; }
            mace_radial_tile( rop, B, r + e0, ts, tr, Rb ? Rb + ( e0 - eb ) * ldR : nullptr, gRb ? gRb + ( e0 - eb ) * ldR : nullptr, ldR, gr ? gr + e0 : nullptr, buf, gs );
          }
        }
      };
      // consumer o of the chunked radial value rv: per chunk, the radial values of its groups (fwd_radial) then f
      auto by_chunk = [&](size_t o, int rv, bool fwd_radial, auto&& f)
      {
        const MaceOp& rop = P.ops[ W.plan.producer[rv] ];
        const std::vector<int>& gs = W.plan.groups[o];
        for(size_t c=0;c+1<cnode.size();c++)
        {
          const int i0 = cnode[c], i1 = cnode[c+1];
          const size_t eb = size_t( offset[i0] ), ee = size_t( offset[i1] );
          if( fwd_radial && !gs.empty() ) radial_range( rop, &gs, eb, ee, W.rbuf.data(), nullptr, nullptr );
          f( rop, gs, eb, ee, int( W.qoff[i0] ), int( W.qoff[i1] ) );
        }
      };
      auto for_range = [&](int q0, int q1, auto func)
      {
#       pragma omp parallel for schedule(dynamic, 2)
        for(int k=q0;k<q1;k++) func( W.qmap[k] );
      };
      // gradient columns of a consumer's groups zeroed for the bonds of a chunk
      auto zero_groups = [&](const MaceOp& rop, const std::vector<int>& gs, double* gb, size_t nb)
      {
        const size_t ld = size_t( P.values[rop.out].width );
#       pragma omp parallel for schedule(static)
        for(size_t b=0;b<nb;b++) for(int gi : gs) { const auto& Gr = rop.groups[gi]; std::fill( gb + b * ld + Gr.col, gb + b * ld + Gr.col + Gr.ncol, 0.0 ); }
      };

      W.t_fwd.resize( P.ops.size() + 1, 0.0 ); W.t_bwd.resize( P.ops.size() + 1, 0.0 );
      ++ W.calls;
      double tmark = omp_get_wtime();
      auto lap = [&](double& acc) { const double t = omp_get_wtime(); acc += t - tmark; tmark = t; };
      lap( W.t_fwd.back() );

      // ---------------- forward
      for(size_t o=0;o<P.ops.size();o++)
      {
        lap( W.t_fwd.back() );
        const MaceOp& op = P.ops[o];
        const MaceValue& V = P.values[op.out];
        const int wout = V.width;
        double* y = W.val[op.out].data();
        const double* x = op.in.empty() ? nullptr : W.val[op.in[0]].data();
        const int win = op.in.empty() ? 0 : P.values[op.in[0]].width;
        switch( op.kind )
        {
          case MACE_EMBED:
            for_rows( V.local, [&](int i) { std::copy( op.table.data() + size_t(type[i]) * wout, op.table.data() + size_t(type[i] + 1) * wout, y + size_t(i) * wout ); } );
            break;

          case MACE_LINEAR: case MACE_ELEM_LINEAR:
            for_rows( V.local, [&](int i)
            {
              double* yi = y + size_t(i) * wout;
              const double* xi = x + size_t(i) * win;
              for(int k=0;k<wout;k++) yi[k] = 0.0;
              const int e = op.kind == MACE_ELEM_LINEAR ? type[i] : 0;
              for(size_t p=0;p<op.path_in.size();p++)
              {
                const int bi = op.path_in[p], bo = op.path_out[p];
                const int mi = op.ir_in.mul[bi], mo = op.ir_out.mul[bo], d = 2 * op.ir_in.l[bi] + 1;
                const double* Wp = op.pw[p].data() + size_t(e) * mi * mo;
                for(int m=0;m<d;m++)
                {
                  const double* xm = xi + op.ir_in.off[bi] + m * mi;
                  double* ym = yi + op.ir_out.off[bo] + m * mo;
                  for(int a=0;a<mi;a++) { const double xa = xm[a]; const double* wa = Wp + size_t(a) * mo; for(int c=0;c<mo;c++) ym[c] += xa * wa[c]; }
                }
              }
              for(size_t k=0;k<op.bias_block.size();k++)
              {
                const int bo = op.bias_block[k];
                for(int c=0;c<op.ir_out.mul[bo];c++) yi[ op.ir_out.off[bo] + c ] += op.bias[k][c];
              }
            } );
            break;

          case MACE_RADIAL:
            if( !chunked[op.out] ) radial_range( op, nullptr, 0, nbonds, y, nullptr, nullptr );
            break;

          case MACE_EDGE_MLP:
          {
            const double* r = W.val[kMaceR].data();
            const double* A = W.val[op.in[1]].data();
            const double* B = W.val[op.in[2]].data();
            const int w0 = op.mlp[0].nout;
#           pragma omp parallel
            {
              std::vector<double> b( op.rb.nbasis ), h( 1024 ), h2( 1024 );
#             pragma omp for schedule(static)
              for(size_t e=0;e<nbonds;e++)
              {
                const int s = G.nbh[e], t = W.rcv[e];
                double cut, dcut;
                mace_radial_basis( op.rb, r[e], type[s], type[t], b.data(), nullptr, cut, dcut );
                if( op.rb.apply_cutoff ) for(auto& v : b) v *= cut;
                MaceDense L0 = op.mlp[0]; L0.act = -1;
                mace_dense_fwd( L0, b.data(), nullptr, h.data(), nullptr );
                for(int c=0;c<w0;c++) { h[c] += A[ size_t(s) * w0 + c ] + B[ size_t(t) * w0 + c ]; if( op.mlp[0].act >= 0 ) h[c] = op.mlp[0].cst * mace_act( op.mlp[0].act, h[c] ); }
                for(size_t j=1;j<op.mlp.size();j++) { mace_dense_fwd( op.mlp[j], h.data(), nullptr, h2.data(), nullptr ); std::swap( h, h2 ); }
                const double mask = ( r[e] < op.mlp_rmax ? 1.0 : 0.0 ) * ( op.rb.apply_cutoff ? 1.0 : cut );
                for(int c=0;c<wout;c++) y[ e * wout + c ] = h[c] * mask;
              }
            }
          } break;

          case MACE_ZBL:
          {
            const double* r = W.val[kMaceR].data();
            for_rows( false, [&](int i)
            {
              double s = 0.0, dv;
              for(int64_t e=offset[i];e<offset[i+1];e++) s += mace_zbl_edge( op, r[e], type[ G.nbh[e] ], type[i], dv );
              y[i] = s;
            } );
          } break;

          case MACE_CONV:
          {
            const double* Y = W.val[kMaceY].data();
            const int wr = P.values[op.in[2]].width;
            // receiver i, edge weights of bond e at Rw + ( e - rb ) * wr
            auto conv = [&](int i, const double* Rw, size_t rb)
            {
              double* yi = y + size_t(i) * wout;
              for(int k=0;k<wout;k++) yi[k] = 0.0;
              for(int64_t e=offset[i];e<offset[i+1];e++)
              {
                const double* xs = x + size_t( G.nbh[e] ) * win;
                const double* ye = Y + e * nY;
                const double* re = Rw + ( e - rb ) * wr;
                for(const auto& I : op.ins)
                {
                  const int C = op.ir_in.mul[I.in_block];
                  const double* xb = xs + op.ir_in.off[I.in_block];
                  double* yb = yi + op.ir_out.off[I.out_block];
                  const double* we = re + I.w_off;
                  for(size_t k=0;k<I.val.size();k++)
                  {
                    const double cy = I.val[k] * ye[ I.sh_off + I.m2[k] ];
                    const double* xm = xb + I.m1[k] * C;
                    double* ym = yb + I.mo[k] * C;
                    for(int c=0;c<C;c++) ym[c] += cy * xm[c] * we[c];
                  }
                }
              }
            };
            if( chunked[op.in[2]] )
              by_chunk( o, op.in[2], true, [&](const MaceOp&, const std::vector<int>&, size_t eb, size_t, int q0, int q1) { for_range( q0, q1, [&](int i) { conv( i, W.rbuf.data(), eb ); } ); } );
            else for_rows( false, [&](int i) { conv( i, W.val[op.in[2]].data(), 0 ); } );
          } break;

          case MACE_EDGE_SUM:
          {
            const int wr = win;
            auto esum = [&](int i, const double* X, size_t rb) { double s = 0.0; for(int64_t e=offset[i];e<offset[i+1];e++) s += X[ ( e - rb ) * wr + op.col ]; y[i] = s; };
            if( chunked[op.in[0]] )
              by_chunk( o, op.in[0], true, [&](const MaceOp&, const std::vector<int>&, size_t eb, size_t, int q0, int q1) { for_range( q0, q1, [&](int i) { esum( i, W.rbuf.data(), eb ); } ); } );
            else for_rows( false, [&](int i) { esum( i, x, 0 ); } );
          } break;

          case MACE_NODE_DIV:
          {
            const double* rho = W.val[op.in[1]].data();
            for_rows( V.local, [&](int i) { const double d = op.a * rho[i] + op.b; for(int k=0;k<wout;k++) y[ size_t(i) * wout + k ] = x[ size_t(i) * win + k ] / d; } );
          } break;

          case MACE_ADD:
          {
            const double* x2 = W.val[op.in[1]].data();
            for_rows( V.local, [&](int i) { for(int k=0;k<wout;k++) y[ size_t(i) * wout + k ] = x[ size_t(i) * wout + k ] + x2[ size_t(i) * wout + k ]; } );
          } break;

          case MACE_ACT:
            for_rows( V.local, [&](int i) { for(int k=0;k<wout;k++) y[ size_t(i) * wout + k ] = op.cst * mace_act( op.fn, x[ size_t(i) * wout + k ] ); } );
            break;

          case MACE_GATE:
            for_rows( V.local, [&](int i)
            {
              const double* xi = x + size_t(i) * win;
              double* yi = y + size_t(i) * wout;
              const int ns = op.n_scalars;
              for(int c=0;c<ns;c++) yi[ op.ir_out.off[0] + c ] = op.cst_s * mace_act( op.act_s, xi[c] );
              for(size_t g=0;g<op.gated.size()/3;g++)
              {
                const int bi = op.gated[3*g], bo = op.gated[3*g+1], go = op.gated[3*g+2];
                const int mul = op.ir_in.mul[bi], d = 2 * op.ir_in.l[bi] + 1;
                for(int c=0;c<mul;c++)
                {
                  const double gt = op.cst_g * mace_act( op.act_g, xi[ ns + go + c ] );
                  for(int m=0;m<d;m++) yi[ op.ir_out.off[bo] + m * mul + c ] = xi[ op.ir_in.off[bi] + m * mul + c ] * gt;
                }
              }
            } );
            break;

          case MACE_SYMCON:
            for_rows( V.local, [&](int i)
            {
              const double* xi = x + size_t(i) * win;    // components in block order: [n_comp][C]
              double* yi = y + size_t(i) * wout;
              const int C = op.C;
              const int e = op.agnostic ? 0 : type[i];
              thread_local std::vector<double> mv;
              for(size_t b=0;b<op.sym.size();b++)
              {
                const MaceSymBlock& B = op.sym[b];
                mv.assign( size_t(B.n_mono) * C, 1.0 );
                for(int mo=0;mo<B.n_mono;mo++)
                  for(int dd=0;dd<B.corr;dd++)
                  {
                    const int comp = B.mono[ size_t(mo) * B.corr + dd ];
                    if( comp < 0 ) continue;
                    for(int c=0;c<C;c++) mv[ size_t(mo) * C + c ] *= xi[ size_t(comp) * C + c ];
                  }
                double* yb = yi + op.ir_out.off[b];
                for(int k=0;k<( 2 * B.L + 1 ) * C;k++) yb[k] = 0.0;
                const double* wb = B.w.data() + size_t(e) * B.K * C;
                for(size_t u=0;u<B.uval.size();u++)
                {
                  const double* wk = wb + size_t(B.u_K[u]) * C;
                  const double* m = mv.data() + size_t(B.u_mono[u]) * C;
                  double* yo = yb + B.u_M[u] * C;
                  const double uv = B.uval[u];
                  for(int c=0;c<C;c++) yo[c] += uv * wk[c] * m[c];
                }
              }
            } );
            break;

          case MACE_ENERGY:
            for_rows( false, [&](int i)
            {
              double tot = 0.0, uns = 0.0;
              for(int k=0;k<int(op.in.size());k++) { const double v = W.val[op.in[k]][i]; if( k < op.n_scaled ) tot += v; else uns += v; }
              const double ei = op.e0[ type[i] ] + op.scale * tot + op.shift + uns;
              y[i] = ei;
              out.energy_atom[i] += ei;
            } );
            break;
        }
        if( V.kind == MACE_NODE && V.sender_read && !V.local ) exchange( y, size_t(wout), true );
        lap( W.t_fwd[o] );
      }
      if( !want_forces ) return;

      // ---------------- backward
      {
        const MaceOp& eop = P.ops[ P.energy_op ];
        for(int k=0;k<int(eop.in.size());k++)
        {
          if( !P.values[eop.in[k]].needs_grad ) continue;
          double* g = W.grad[eop.in[k]].data();
          const double s = k < eop.n_scaled ? eop.scale : 1.0;
          for(int q=0;q<n_central;q++) g[ G.central_atoms[q] ] += s;
        }
      }
      for(size_t o=P.ops.size();o-->0;)
      {
        lap( W.t_bwd.back() );
        const MaceOp& op = P.ops[o];
        if( op.kind == MACE_ENERGY ) continue;
        const MaceValue& V = P.values[op.out];
        if( !V.needs_grad ) continue;
        const int wout = V.width;
        double* gy = W.grad[op.out].data();
        if( V.kind == MACE_NODE && V.sender_read && !V.local ) exchange( gy, size_t(wout), false );
        const int win = op.in.empty() ? 0 : P.values[op.in[0]].width;
        const bool g0 = !op.in.empty() && P.values[op.in[0]].needs_grad;
        double* gx = g0 && !chunked[op.in[0]] ? W.grad[op.in[0]].data() : nullptr;
        const double* x = op.in.empty() ? nullptr : W.val[op.in[0]].data();

        switch( op.kind )
        {
          case MACE_LINEAR: case MACE_ELEM_LINEAR:
            if( !g0 ) break;
            for_rows( false, [&](int i)
            {
              const double* gi = gy + size_t(i) * wout;
              double* gxi = gx + size_t(i) * win;
              const int e = op.kind == MACE_ELEM_LINEAR ? type[i] : 0;
              for(size_t p=0;p<op.path_in.size();p++)
              {
                const int bi = op.path_in[p], bo = op.path_out[p];
                const int mi = op.ir_in.mul[bi], mo = op.ir_out.mul[bo], d = 2 * op.ir_in.l[bi] + 1;
                const double* Wp = op.pw[p].data() + size_t(e) * mi * mo;
                for(int m=0;m<d;m++)
                {
                  const double* gm = gi + op.ir_out.off[bo] + m * mo;
                  double* xm = gxi + op.ir_in.off[bi] + m * mi;
                  for(int a=0;a<mi;a++) { const double* wa = Wp + size_t(a) * mo; double s = 0.0; for(int c=0;c<mo;c++) s += gm[c] * wa[c]; xm[a] += s; }
                }
              }
            } );
            break;

          case MACE_RADIAL:
            if( !chunked[op.out] ) radial_range( op, nullptr, 0, nbonds, nullptr, gy, W.grad[kMaceR].data() );
            break;

          case MACE_EDGE_MLP:
          {
            const double* r = W.val[kMaceR].data();
            double* gr = W.grad[kMaceR].data();
            const double* A = W.val[op.in[1]].data();
            const double* B = W.val[op.in[2]].data();
            const int w0 = op.mlp[0].nout;
            const int nl = int( op.mlp.size() );
            W.scratch.assign( nbonds * w0, 0.0 );
            double* gh0 = W.scratch.data();
#           pragma omp parallel
            {
              std::vector<double> b( op.rb.nbasis ), db( op.rb.nbasis );
              std::vector< std::vector<double> > pre( nl ), post( nl );
#             pragma omp for schedule(static)
              for(size_t e=0;e<nbonds;e++)
              {
                const int s = G.nbh[e], t = W.rcv[e];
                double cut, dcut;
                mace_radial_basis( op.rb, r[e], type[s], type[t], b.data(), db.data(), cut, dcut );
                if( op.rb.apply_cutoff ) for(int k=0;k<op.rb.nbasis;k++) { db[k] = db[k] * cut + b[k] * dcut; b[k] *= cut; }
                // forward, keeping pre-activations
                for(int j=0;j<nl;j++)
                {
                  const MaceDense& L = op.mlp[j];
                  pre[j].assign( L.nout, 0.0 ); post[j].resize( L.nout );
                  const double* in = j == 0 ? b.data() : post[j-1].data();
                  for(int a=0;a<L.nin;a++) for(int c=0;c<L.nout;c++) pre[j][c] += in[a] * L.w[ size_t(a) * L.nout + c ];
                  if( j == 0 ) for(int c=0;c<w0;c++) pre[0][c] += A[ size_t(s) * w0 + c ] + B[ size_t(t) * w0 + c ];
                  for(int c=0;c<L.nout;c++) post[j][c] = L.act >= 0 ? L.cst * mace_act( L.act, pre[j][c] ) : pre[j][c];
                }
                const bool in_range = r[e] < op.mlp_rmax;
                const double mask = ( in_range ? 1.0 : 0.0 ) * ( op.rb.apply_cutoff ? 1.0 : cut );
                std::vector<double> g( wout );
                double grr = 0.0;
                for(int c=0;c<wout;c++)
                {
                  g[c] = gy[ e * wout + c ] * mask;
                  if( !op.rb.apply_cutoff && in_range ) grr += gy[ e * wout + c ] * post[nl-1][c] * dcut;
                }
                for(int j=nl-1;j>=0;j--)
                {
                  const MaceDense& L = op.mlp[j];
                  for(int c=0;c<L.nout;c++) if( L.act >= 0 ) g[c] *= L.cst * mace_dact( L.act, pre[j][c] );
                  if( j == 0 ) break;
                  std::vector<double> gp( L.nin, 0.0 );
                  for(int a=0;a<L.nin;a++) for(int c=0;c<L.nout;c++) gp[a] += g[c] * L.w[ size_t(a) * L.nout + c ];
                  g.swap( gp );
                }
                for(int c=0;c<w0;c++) gh0[ e * w0 + c ] = g[c];
                const MaceDense& L0 = op.mlp[0];
                for(int a=0;a<L0.nin;a++) { double sa = 0.0; for(int c=0;c<w0;c++) sa += g[c] * L0.w[ size_t(a) * w0 + c ]; grr += sa * db[a]; }
                gr[e] += grr;
              }
            }
            // A at the senders (ghosts included), B at the receivers
            if( P.values[op.in[1]].needs_grad )
            {
              double* gA = W.grad[op.in[1]].data();
#             pragma omp parallel for schedule(dynamic, 64)
              for(int j=0;j<N;j++) for(int64_t k=W.soff[j];k<W.soff[j+1];k++) { const int64_t e = W.sbond[k]; for(int c=0;c<w0;c++) gA[ size_t(j) * w0 + c ] += gh0[ e * w0 + c ]; }
            }
            if( P.values[op.in[2]].needs_grad )
            {
              double* gB = W.grad[op.in[2]].data();
              for_rows( false, [&](int i) { for(int64_t e=offset[i];e<offset[i+1];e++) for(int c=0;c<w0;c++) gB[ size_t(i) * w0 + c ] += gh0[ e * w0 + c ]; } );
            }
          } break;

          case MACE_ZBL:
          {
            const double* r = W.val[kMaceR].data();
            double* gr = W.grad[kMaceR].data();
            for_rows( false, [&](int i)
            {
              for(int64_t e=offset[i];e<offset[i+1];e++) { double dv; mace_zbl_edge( op, r[e], type[ G.nbh[e] ], type[i], dv ); gr[e] += gy[i] * dv; }
            } );
          } break;

          case MACE_CONV:
          {
            const double* Y = W.val[kMaceY].data();
            double* gY = W.grad[kMaceY].data();
            const int ir = op.in[2];
            const bool gwr = P.values[ir].needs_grad;
            const int wr = P.values[ir].width;
            // per bond, from the receiver's output gradient: gradients of the harmonics and of the edge weights, and the
            // bond's share of the sender feature gradient (T, summed per sender below: no write conflicts). Rows of the
            // edge weights, their gradients and T: e - rb
            double* T = nullptr;
            auto conv_b = [&](int i, const double* Rw, double* gR, size_t rb)
            {
              const double* gi = gy + size_t(i) * wout;
              for(int64_t e=offset[i];e<offset[i+1];e++)
              {
                const double* xs = x + size_t( G.nbh[e] ) * win;
                const double* ye = Y + e * nY;
                const double* re = Rw + ( e - rb ) * wr;
                double* gye = gY + e * nY;
                double* gre = gR ? gR + ( e - rb ) * wr : nullptr;
                double* te = T ? T + ( e - rb ) * win : nullptr;
                if( te ) for(int k=0;k<win;k++) te[k] = 0.0;
                for(const auto& I : op.ins)
                {
                  const int C = op.ir_in.mul[I.in_block];
                  const double* xb = xs + op.ir_in.off[I.in_block];
                  const double* gb = gi + op.ir_out.off[I.out_block];
                  const double* we = re + I.w_off;
                  double* tb = te ? te + op.ir_in.off[I.in_block] : nullptr;
                  for(size_t k=0;k<I.val.size();k++)
                  {
                    const double* xm = xb + I.m1[k] * C;
                    const double* gm = gb + I.mo[k] * C;
                    const double cy = I.val[k] * ye[ I.sh_off + I.m2[k] ];
                    double sy = 0.0;
                    if( gre )
                    {
                      double* gw = gre + I.w_off;
#                     pragma omp simd reduction(+:sy)
                      for(int c=0;c<C;c++) { const double t = xm[c] * gm[c]; sy += t * we[c]; gw[c] += cy * t; }
                    }
                    else
                    {
#                     pragma omp simd reduction(+:sy)
                      for(int c=0;c<C;c++) sy += xm[c] * gm[c] * we[c];
                    }
                    if( tb )
                    {
                      double* tm = tb + I.m1[k] * C;
#                     pragma omp simd
                      for(int c=0;c<C;c++) tm[c] += cy * we[c] * gm[c];
                    }
                    gye[ I.sh_off + I.m2[k] ] += I.val[k] * sy;
                  }
                }
              }
            };
            // sender features: sum of the bond shares of bonds [eb,ee) per sender (ghosts included), T rows e - eb
            auto send_sum = [&](size_t eb, size_t ee)
            {
#             pragma omp parallel for schedule(dynamic, 64)
              for(int j=0;j<N;j++)
              {
                const int64_t* k0 = W.sbond.data() + W.soff[j];
                const int64_t* k1 = W.sbond.data() + W.soff[j+1];
                if( k0 == k1 || k1[-1] < int64_t(eb) || k0[0] >= int64_t(ee) ) continue;
                if( k0[0] < int64_t(eb) ) k0 = std::lower_bound( k0, k1, int64_t(eb) );   // bonds of j ascending
                double* gxj = gx + size_t(j) * win;
                for(const int64_t* k=k0;k<k1 && *k<int64_t(ee);k++)
                {
                  const double* te = T + ( *k - int64_t(eb) ) * win;
#                 pragma omp simd
                  for(int c=0;c<win;c++) gxj[c] += te[c];
                }
              }
            };
            if( chunked[ir] )
            {
              by_chunk( o, ir, true, [&](const MaceOp& rop, const std::vector<int>& gs, size_t eb, size_t ee, int q0, int q1)
              {
                if( g0 ) { W.scratch.resize( ( ee - eb ) * size_t(win) ); T = W.scratch.data(); }
                double* gb = gwr ? W.gbuf.data() : nullptr;
                if( gb ) zero_groups( rop, gs, gb, ee - eb );
                for_range( q0, q1, [&](int i) { conv_b( i, W.rbuf.data(), gb, eb ); } );
                if( g0 ) send_sum( eb, ee );
                if( gb && !gs.empty() ) radial_range( rop, &gs, eb, ee, nullptr, gb, W.grad[kMaceR].data() );
              } );
              break;
            }
            if( g0 ) { W.scratch.resize( nbonds * size_t(win) ); T = W.scratch.data(); }
            for_rows( false, [&](int i) { conv_b( i, W.val[ir].data(), gwr ? W.grad[ir].data() : nullptr, 0 ); } );
            if( g0 ) send_sum( 0, nbonds );
          } break;

          case MACE_EDGE_SUM:
          {
            if( !g0 ) break;
            if( chunked[op.in[0]] )
            {
              by_chunk( o, op.in[0], false, [&](const MaceOp& rop, const std::vector<int>& gs, size_t eb, size_t ee, int q0, int q1)
              {
                double* gb = W.gbuf.data();
                zero_groups( rop, gs, gb, ee - eb );
                for_range( q0, q1, [&](int i) { for(int64_t e=offset[i];e<offset[i+1];e++) gb[ ( e - eb ) * win + op.col ] += gy[i]; } );
                if( !gs.empty() ) radial_range( rop, &gs, eb, ee, nullptr, gb, W.grad[kMaceR].data() );
              } );
              break;
            }
            for_rows( false, [&](int i) { for(int64_t e=offset[i];e<offset[i+1];e++) gx[ e * win + op.col ] += gy[i]; } );
          } break;

          case MACE_NODE_DIV:
          {
            const double* rho = W.val[op.in[1]].data();
            double* grho = P.values[op.in[1]].needs_grad ? W.grad[op.in[1]].data() : nullptr;
            for_rows( false, [&](int i)
            {
              const double d = op.a * rho[i] + op.b;
              double s = 0.0;
              for(int k=0;k<wout;k++)
              {
                const double g = gy[ size_t(i) * wout + k ];
                if( gx ) gx[ size_t(i) * win + k ] += g / d;
                s += g * x[ size_t(i) * win + k ];
              }
              if( grho ) grho[i] -= s * op.a / ( d * d );
            } );
          } break;

          case MACE_ADD:
          {
            double* gx2 = P.values[op.in[1]].needs_grad ? W.grad[op.in[1]].data() : nullptr;
            for_rows( false, [&](int i)
            {
              for(int k=0;k<wout;k++)
              {
                const double g = gy[ size_t(i) * wout + k ];
                if( gx ) gx[ size_t(i) * wout + k ] += g;
                if( gx2 ) gx2[ size_t(i) * wout + k ] += g;
              }
            } );
          } break;

          case MACE_ACT:
            if( !g0 ) break;
            for_rows( false, [&](int i) { for(int k=0;k<wout;k++) gx[ size_t(i) * wout + k ] += gy[ size_t(i) * wout + k ] * op.cst * mace_dact( op.fn, x[ size_t(i) * wout + k ] ); } );
            break;

          case MACE_GATE:
            if( !g0 ) break;
            for_rows( false, [&](int i)
            {
              const double* xi = x + size_t(i) * win;
              const double* gi = gy + size_t(i) * wout;
              double* gxi = gx + size_t(i) * win;
              const int ns = op.n_scalars;
              for(int c=0;c<ns;c++) gxi[c] += gi[ op.ir_out.off[0] + c ] * op.cst_s * mace_dact( op.act_s, xi[c] );
              for(size_t g=0;g<op.gated.size()/3;g++)
              {
                const int bi = op.gated[3*g], bo = op.gated[3*g+1], go = op.gated[3*g+2];
                const int mul = op.ir_in.mul[bi], d = 2 * op.ir_in.l[bi] + 1;
                for(int c=0;c<mul;c++)
                {
                  const double s = xi[ ns + go + c ];
                  const double gt = op.cst_g * mace_act( op.act_g, s );
                  double acc = 0.0;
                  for(int m=0;m<d;m++)
                  {
                    const double gm = gi[ op.ir_out.off[bo] + m * mul + c ];
                    gxi[ op.ir_in.off[bi] + m * mul + c ] += gm * gt;
                    acc += gm * xi[ op.ir_in.off[bi] + m * mul + c ];
                  }
                  gxi[ ns + go + c ] += acc * op.cst_g * mace_dact( op.act_g, s );
                }
              }
            } );
            break;

          case MACE_SYMCON:
            if( !g0 ) break;
            for_rows( false, [&](int i)
            {
              const double* xi = x + size_t(i) * win;
              const double* gi = gy + size_t(i) * wout;
              double* gxi = gx + size_t(i) * win;
              const int C = op.C;
              const int e = op.agnostic ? 0 : type[i];
              thread_local std::vector<double> gm, pr;
              pr.resize( C );
              for(size_t b=0;b<op.sym.size();b++)
              {
                const MaceSymBlock& B = op.sym[b];
                gm.assign( size_t(B.n_mono) * C, 0.0 );
                const double* gb = gi + op.ir_out.off[b];
                const double* wb = B.w.data() + size_t(e) * B.K * C;
                for(size_t u=0;u<B.uval.size();u++)
                {
                  const double* wk = wb + size_t(B.u_K[u]) * C;
                  const double* go = gb + B.u_M[u] * C;
                  double* g = gm.data() + size_t(B.u_mono[u]) * C;
                  const double uv = B.uval[u];
                  for(int c=0;c<C;c++) g[c] += uv * wk[c] * go[c];
                }
                for(int mo=0;mo<B.n_mono;mo++)
                {
                  const int* comp = B.mono.data() + size_t(mo) * B.corr;
                  const double* g = gm.data() + size_t(mo) * C;
                  for(int dd=0;dd<B.corr;dd++)
                  {
                    if( comp[dd] < 0 ) continue;
                    double* gxc = gxi + size_t(comp[dd]) * C;
                    double* p = pr.data();
                    for(int c=0;c<C;c++) p[c] = g[c];
                    for(int d2=0;d2<B.corr;d2++)
                    {
                      if( d2 == dd || comp[d2] < 0 ) continue;
                      const double* xc = xi + size_t(comp[d2]) * C;
#                     pragma omp simd
                      for(int c=0;c<C;c++) p[c] *= xc[c];
                    }
#                   pragma omp simd
                    for(int c=0;c<C;c++) gxc[c] += p[c];
                  }
                }
              }
            } );
            break;

          default: break;
        }
        lap( W.t_bwd[o] );
      }

      // ---------------- forces and virials from dE/dY and dE/dr
      W.gvec.assign( 3 * nbonds, 0.0 );
      {
        const double* gY = W.grad[kMaceY].data();
        const double* gr = W.grad[kMaceR].data();
#       pragma omp parallel for schedule(static)
        for(size_t e=0;e<nbonds;e++)
        {
          const double* d = G.rij + 3 * e;
          const double r = std::sqrt( d[0]*d[0] + d[1]*d[1] + d[2]*d[2] );
          const double v[3] = { -d[0], -d[1], -d[2] };
          double Yb[ ( kMaceMaxL + 1 ) * ( kMaceMaxL + 1 ) ], Gd[ 3 * ( kMaceMaxL + 1 ) * ( kMaceMaxL + 1 ) ];
          sph::eval_grad<double>( lmax, v[0] / r, v[1] / r, v[2] / r, 1.0 / r, Yb, Gd );
          double g[3] = { 0, 0, 0 };
          for(int k=0;k<nY;k++) { const double w = gY[ e * nY + k ]; g[0] += w * Gd[3*k]; g[1] += w * Gd[3*k+1]; g[2] += w * Gd[3*k+2]; }
          for(int c=0;c<3;c++) W.gvec[ 3 * e + c ] = g[c] + gr[e] * v[c] / r;
        }
      }
      const double* gv = W.gvec.data();
      // receiver: F_i = - sum g; sender: F_j = + sum g
      for_rows( false, [&](int i)
      {
        double f[3] = { 0, 0, 0 }, vir[6] = { 0, 0, 0, 0, 0, 0 };
        for(int64_t e=offset[i];e<offset[i+1];e++)
        {
          const double* g = gv + 3 * e;
          const double* d = G.rij + 3 * e;      // v = -d
          for(int c=0;c<3;c++) f[c] -= g[c];
          vir[0] += d[0] * g[0]; vir[1] += d[1] * g[1]; vir[2] += d[2] * g[2];
          vir[3] += 0.5 * ( d[0] * g[1] + d[1] * g[0] );
          vir[4] += 0.5 * ( d[0] * g[2] + d[2] * g[0] );
          vir[5] += 0.5 * ( d[1] * g[2] + d[2] * g[1] );
        }
        for(int c=0;c<3;c++) out.f[ 3 * size_t(i) + c ] += f[c];
        if( out.virial_atom ) for(int c=0;c<6;c++) out.virial_atom[ 6 * size_t(i) + c ] += vir[c];
      } );
#     pragma omp parallel for schedule(dynamic, 64)
      for(int j=0;j<N;j++)
      {
        if( W.soff[j] == W.soff[j+1] ) continue;
        double f[3] = { 0, 0, 0 };
        for(int64_t k=W.soff[j];k<W.soff[j+1];k++) { const double* g = gv + 3 * W.sbond[k]; for(int c=0;c<3;c++) f[c] += g[c]; }
        for(int c=0;c<3;c++) out.f[ 3 * size_t(j) + c ] += f[c];
      }
      lap( W.t_bwd.back() );
    }

    // per op profile of mace_compute (ms per call)
    static inline void mace_print_profile( const MaceProgram& P, const MaceWork& W, std::ostream& os )
    {
      if( W.calls == 0 ) return;
      const double s = 1e3 / W.calls;
      double tf = 0, tb = 0;
      for(size_t o=0;o<P.ops.size();o++)
      {
        tf += W.t_fwd[o]; tb += W.t_bwd[o];
        os << "  " << mace_op_name( P.ops[o].kind ) << " -> " << P.values[ P.ops[o].out ].name << " : fwd " << W.t_fwd[o] * s << " ms, bwd " << W.t_bwd[o] * s << " ms\n";
      }
      os << "  other (geometry, exchange, forces): fwd " << W.t_fwd.back() * s << " ms, bwd " << W.t_bwd.back() * s << " ms\n";
      os << "  total: fwd " << tf * s << " ms, bwd " << tb * s << " ms\n";
    }

  }
}

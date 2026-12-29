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

// DPA3 (deepmd_dpa3.h) on the GPU: the phases of dpa3_compute (deepmd_dpa3_driver.h) as onika kernels on the flat bonds of
// mlips/utils, one block of threads per central atom, the same formulas in the same order as the host code.
//   geometry : the nnei nearest bonds of each atom (rank by distance, ties by bond order like the host stable sort),
//              switches, normalized rows, angle edges (the first a_sel ones within a_rcut), cosines
//   init     : node features of every atom, edge / angle features of layer 0 (kept for every layer: store mode)
//   forward  : per layer, node / edge / angle updates; node features of all atoms, ghosts exchanged between layers
//   fitting  : energies and dE/dn of the last layer (block per atom)
//   reverse  : per layer from the top, the layer forward again from the stored inputs, its vector-Jacobian product:
//              node gradients into the atom and its neighbours (atomics), edge / angle gradients for the layer below,
//              geometry gradients accumulated per edge; ghosts folded into their owners between layers
//   forces   : geometry gradients -> dE/dr per bond -> forces and 9-component per-atom virials, then into the grid
// Per-atom intermediates live in chunk scratch arrays (edges, angle pairs, atom vectors). The edge / angle features of
// all layers must fit dpa3_store_gb, else deepmd_force runs the host path.

#include "deepmd_dpa3.h"
#include "deepmd_force_op.h"

#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include <exaStamp/mlip_utils/mlip_onika_launch.h>

#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/parallel_for.h>
#include <onika/parallel/block_parallel_for.h>

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace exaStamp
{
  namespace dpa3_gpu
  {
    using onika::memory::CudaMMVector;

    // ------------------------------------------------------------------ device view of the model

    struct Dpa3View
    {
      const double* W = nullptr;
      const DPA3Layer* L = nullptr;
      const double* tebd = nullptr;
      const double* davg = nullptr;
      const double* dstd = nullptr;
      DPA3Lin edge_embd, angle_embd;
      int nd = 0, ed = 0, ad = 0, ax = 0, nnei = 0, asel = 0, nca = 0, eca = 0, compress = 0, NL = 0;
      double rc = 0, rs = 0, arc = 0, ars = 0, prot = 0;
      int exp_sw = 0, use_dist = 0, smooth_edge = 1, act = 0, concat = 0;
      double act_T = 3.0, act_slope = 0.0, act_const = 0.0, s_sym = 1.0, s_msg = 1.0, s_ang = 1.0;
    };

    struct Dpa3DeviceModel
    {
      CudaMMVector<double> W, tebd, davg, dstd;
      CudaMMVector<DPA3Layer> layers;
      Dpa3View v;
      void build( const DPA3Model& m )
      {
        W.assign( m.W.begin(), m.W.end() );
        tebd.assign( m.tebd.begin(), m.tebd.end() );
        davg.assign( m.davg.begin(), m.davg.end() );
        dstd.assign( m.dstd.begin(), m.dstd.end() );
        layers.assign( m.layers.begin(), m.layers.end() );
        v.W = W.data(); v.L = layers.data(); v.tebd = tebd.data(); v.davg = davg.data(); v.dstd = dstd.data();
        v.edge_embd = m.edge_embd; v.angle_embd = m.angle_embd;
        v.nd = m.n_dim; v.ed = m.e_dim; v.ad = m.a_dim; v.ax = m.axis; v.nnei = m.nnei; v.asel = m.a_sel; v.nca = m.nca; v.eca = m.eca;
        v.compress = m.compress; v.NL = int( m.layers.size() );
        v.rc = m.rc; v.rs = m.rs; v.arc = m.arc; v.ars = m.ars; v.prot = m.prot;
        v.exp_sw = m.exp_sw; v.use_dist = m.use_dist; v.smooth_edge = m.smooth_edge; v.act = m.act; v.concat = m.concat_tebd;
        v.act_T = m.act_T; v.act_slope = m.act_slope; v.act_const = m.act_const;
        v.s_sym = m.s_sym; v.s_msg = m.s_msg; v.s_ang = m.s_ang;
      }
    };

    ONIKA_HOST_DEVICE_FUNC inline double sig( double z ) { return 1.0 / ( 1.0 + exp( -z ) ); }

    ONIKA_HOST_DEVICE_FUNC inline void act_fdf( const Dpa3View& v, double x, double& a, double& d )
    {
      switch( v.act )
      {
        case DPA3_SILUT :
          if( x < v.act_T ) { const double s = sig( x ); a = x * s; d = s + x * s * ( 1.0 - s ); }
          else { const double t = tanh( v.act_slope * ( x - v.act_T ) ); a = t + v.act_const; d = v.act_slope * ( 1.0 - t*t ); }
          return;
        case DPA3_SILU : { const double s = sig( x ); a = x * s; d = s + x * s * ( 1.0 - s ); return; }
        case DPA3_TANH : { const double t = tanh( x ); a = t; d = 1.0 - t*t; return; }
        case DPA3_RELU : a = x > 0.0 ? x : 0.0; d = x > 0.0 ? 1.0 : 0.0; return;
        case DPA3_GELU :
        {
          const double k = 0.7978845608028654, t = tanh( k * ( x + 0.044715 * x*x*x ) );
          a = 0.5 * x * ( 1.0 + t );
          d = 0.5 * ( 1.0 + t ) + 0.5 * x * ( 1.0 - t*t ) * k * ( 1.0 + 3.0 * 0.044715 * x*x );
          return;
        }
        case DPA3_SIGMOID : { const double s = sig( x ); a = s; d = s * ( 1.0 - s ); return; }
        case DPA3_SOFTPLUS : a = x > 30.0 ? x : log1p( exp( x ) ); d = sig( x ); return;
        default : a = x; d = 1.0;
      }
    }

    ONIKA_HOST_DEVICE_FUNC inline void sw_fdf( const Dpa3View& v, double r, double rs, double rc, double& w, double& dw )
    {
      if( v.exp_sw )
      {
        if( r >= rc ) { const double e = exp( 20.0 / rs * ( rc - rs ) ); w = exp( -e ); dw = 0.0; return; }
        const double a = 20.0 / rs, e = exp( a * ( r - rs ) );
        w = exp( -e );
        dw = -w * e * a;
        return;
      }
      if( r <= rs ) { w = 1.0; dw = 0.0; return; }
      if( r >= rc ) { w = 0.0; dw = 0.0; return; }
      const double u = ( r - rs ) / ( rc - rs ), u2 = u * u;
      w = u2 * u * ( -6.0 * u2 + 15.0 * u - 10.0 ) + 1.0;
      dw = u2 * ( -30.0 * u2 + 60.0 * u - 30.0 ) / ( rc - rs );
    }

    ONIKA_HOST_DEVICE_FUNC inline double bias( const Dpa3View& v, const DPA3Lin& L, int o ) { return L.b != size_t(-1) ? v.W[L.b + o] : 0.0; }
    // weight of input row r, output o
    ONIKA_HOST_DEVICE_FUNC inline double wt( const Dpa3View& v, const DPA3Lin& L, int r, int o ) { return v.W[ L.w + size_t(r) * L.nout + o ]; }

    // ------------------------------------------------------------------ per-atom data

    // edges / angle pairs of the central atoms (q: index in central_atoms), store of the layer inputs
    struct Dpa3Atoms
    {
      const int* central_atoms;
      const int* type;
      const int64_t* eoff;    // [n_central+1] edges
      const int64_t* poff;    // [n_central+1] angle pairs (na^2)
      const int* na;          // [n_central]
      // edges
      const int* ej;          // neighbour
      const int64_t* eb;      // bond
      const double *d, *r, *qq, *w, *dw, *h2, *s, *u, *aw, *adw;   // [E][3] d, h2, u
      const double* cosv;     // [P]
      int64_t E, P;
    };

    // per-atom scratch sizes (values per edge, per pair, per atom)
    struct Dpa3ScratchSizes
    {
      double* XE = nullptr;   // chunk edges x ke
      double* XP = nullptr;   // chunk pairs x kp
      double* XA = nullptr;   // chunk atoms x ka
      int64_t e0 = 0, p0 = 0; // first edge / pair of the chunk
      int q0 = 0;             // first atom of the chunk
      int ke = 0, kp = 0, ka = 0;
    };

    inline void scratch_sizes( const Dpa3View& v, int& ke, int& kp, int& ka )
    {
      const int nd = v.nd, ed = v.ed, ad = v.ad, ax = v.ax, nca = v.nca, eca = v.eca;
      ke = 2*nd + 2*ed + eca + 2*ed + 2*ad + ed + ed + 2*ed     // forward: a_msg d_msg a_es d_es ec pk1 pj1 pk2 pj2 red full a_e2 d_e2
         + nd + ed + nd + ed + ed + ed + 2*ed + 2*ad + eca;     // vjp: dZm dZe dnj dZe2 dfull dred rs1 cs1 rs2 cs2 dec
      kp = 2*ed + 2*ad + ed + ad;                                // a_ea d_ea a_as d_as dZa1 dZa2
      ka = 4*nd + 3*ed + 3*nd + ax*(ed+nd) + nd + ed + nd + nca + ed + ad   // a_self d_self a_sym d_sym hg_e hg_n sym_in base_m base_e msg nc bn1 bn2
         + nd + nd + ax*(ed+nd) + 3*ed + 3*nd + nd + ed + ed + ad + nca;    // dn_in dzs dsym dhg_e dhg_n dbase_n dbase_e t1 t2 dnc
    }

    // pointers into the scratch of one atom (n edges, np pairs)
    struct Dpa3ScratchPtrs
    {
      // edges
      double *a_msg, *d_msg, *a_es, *d_es, *ec, *pk1, *pj1, *pk2, *pj2, *red, *full, *a_e2, *d_e2;
      double *dZm, *dZe, *dnj, *dZe2, *dfull, *dred, *rs1, *cs1, *rs2, *cs2, *dec;
      // pairs
      double *a_ea, *d_ea, *a_as, *d_as, *dZa1, *dZa2;
      // atom
      double *a_self, *d_self, *a_sym, *d_sym, *hg_e, *hg_n, *sym_in, *base_m, *base_e, *msg, *nc, *bn1, *bn2;
      double *dn_in, *dzs, *dsym, *dhg_e, *dhg_n, *dbase_n, *dbase_e, *t1, *t2, *dnc;
    };

    ONIKA_HOST_DEVICE_FUNC inline Dpa3ScratchPtrs atom_ptr( const Dpa3View& v, const Dpa3ScratchSizes& sc, int q, int64_t e0, int n, int64_t p0, int64_t np )
    {
      const int nd = v.nd, ed = v.ed, ad = v.ad, ax = v.ax, nca = v.nca, eca = v.eca;
      Dpa3ScratchPtrs p;
      double* x = sc.XE + ( e0 - sc.e0 ) * sc.ke;
      auto take = [&]( double*& dst, int64_t cnt ) { dst = x; x += cnt; };
      take( p.a_msg, n*nd ); take( p.d_msg, n*nd ); take( p.a_es, n*ed ); take( p.d_es, n*ed ); take( p.ec, n*eca );
      take( p.pk1, n*ed ); take( p.pj1, n*ed ); take( p.pk2, n*ad ); take( p.pj2, n*ad ); take( p.red, n*ed ); take( p.full, n*ed );
      take( p.a_e2, n*ed ); take( p.d_e2, n*ed );
      take( p.dZm, n*nd ); take( p.dZe, n*ed ); take( p.dnj, n*nd ); take( p.dZe2, n*ed ); take( p.dfull, n*ed ); take( p.dred, n*ed );
      take( p.rs1, n*ed ); take( p.cs1, n*ed ); take( p.rs2, n*ad ); take( p.cs2, n*ad ); take( p.dec, n*eca );
      x = sc.XP + ( p0 - sc.p0 ) * sc.kp;
      take( p.a_ea, np*ed ); take( p.d_ea, np*ed ); take( p.a_as, np*ad ); take( p.d_as, np*ad ); take( p.dZa1, np*ed ); take( p.dZa2, np*ad );
      x = sc.XA + int64_t( q - sc.q0 ) * sc.ka;
      take( p.a_self, nd ); take( p.d_self, nd ); take( p.a_sym, nd ); take( p.d_sym, nd ); take( p.hg_e, 3*ed ); take( p.hg_n, 3*nd );
      take( p.sym_in, ax*(ed+nd) ); take( p.base_m, nd ); take( p.base_e, ed ); take( p.msg, nd ); take( p.nc, nca ); take( p.bn1, ed ); take( p.bn2, ad );
      take( p.dn_in, nd ); take( p.dzs, nd ); take( p.dsym, ax*(ed+nd) ); take( p.dhg_e, 3*ed ); take( p.dhg_n, 3*nd ); take( p.dbase_n, nd );
      take( p.dbase_e, ed ); take( p.t1, ed ); take( p.t2, ad ); take( p.dnc, nca );
      return p;
    }

#   define D3_SYNC() ONIKA_CU_BLOCK_SYNC()
#   define D3_FOR(x, cnt) for(int64_t x = tid; x < int64_t(cnt); x += Bs)

    // ------------------------------------------------------------------ geometry

    // per central atom (thread per atom): number of selected edges and of angle edges
    struct CountFunctor
    {
      Dpa3View v;
      mlip_utils::BondsView bv;
      int* nsel;
      int* na;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int i = bv.central_atoms[q];
        const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
        const double rc2 = v.rc * v.rc;
        int nv = 0, narc = 0;
        for(int64_t b=b0;b<b1;b++)
        {
          const double* x = bv.rij + 3*b;
          const double d2 = x[0]*x[0] + x[1]*x[1] + x[2]*x[2];
          if( !( d2 < rc2 && d2 > 0.0 ) ) continue;
          ++nv;
          if( sqrt( d2 ) < v.arc ) ++narc;
        }
        const int n = nv < v.nnei ? nv : v.nnei;
        int a = n < v.asel ? n : v.asel;
        if( narc < a ) a = narc;
        nsel[q] = n;
        na[q] = a;
      }
    };

    struct GeomEdges
    {
      int* ej; int64_t* eb;
      double *d, *r, *qq, *w, *dw, *h2, *s, *u, *aw, *adw, *cosv;
    };

    // block per atom: rank of every bond, edge data of the nnei nearest, then the cosines of the angle pairs
    struct GeometryFunctor
    {
      Dpa3View v;
      mlip_utils::BondsView bv;
      const int64_t* eoff;
      const int64_t* poff;
      const int* na;
      GeomEdges g;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int i = bv.central_atoms[q], ti = bv.type[i];
        const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
        const double rc2 = v.rc * v.rc;
        const int64_t e0 = eoff[q];
        const int n = int( eoff[q+1] - e0 ), nA = na[q];
        const double* avg = v.davg + 4 * ti;
        const double* sd = v.dstd + 4 * ti;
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
          g.eb[k] = b;
          g.ej[k] = bv.j[b];
          for(int c=0;c<3;c++) g.d[3*k+c] = x[c];
          const double r = sqrt( d2 );
          g.r[k] = r;
          const double qv = r + v.prot;
          g.qq[k] = qv;
          double w, dw;
          sw_fdf( v, r, v.rs, v.rc, w, dw );
          g.w[k] = w; g.dw[k] = dw;
          for(int c=0;c<3;c++) g.h2[3*k+c] = ( w * x[c] / ( qv * qv ) - avg[1+c] ) / sd[1+c];
          g.s[k] = ( w / qv - avg[0] ) / sd[0];
          if( rank < nA )
          {
            double aw, adw;
            sw_fdf( v, r, v.ars, v.arc, aw, adw );
            g.aw[k] = aw; g.adw[k] = adw;
            for(int c=0;c<3;c++) g.u[3*k+c] = x[c] / ( r + 1e-6 );
          }
        }
        D3_SYNC();
        const int64_t p0 = poff[q];
        D3_FOR( p, int64_t(nA) * nA )
        {
          const int64_t a = e0 + p / nA, b = e0 + p % nA;
          const double* ua = g.u + 3*a; const double* ub = g.u + 3*b;
          g.cosv[p0 + p] = ( ua[0]*ub[0] + ua[1]*ub[1] + ua[2]*ub[2] ) * ( 1.0 - 1e-6 );
        }
      }
    };

    struct ZeroFunctor
    {
      double* p;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const { p[x] = 0.0; }
    };

    // node features of layer 0 for every atom (thread per value)
    struct InitNodeFunctor
    {
      Dpa3View v;
      const int* type;
      double* N0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const
      {
        const size_t a = x / v.nd; const int c = int( x % v.nd );
        const int t = type[a];
        double y = 0.0, d;
        if( t >= 0 ) act_fdf( v, v.tebd[ size_t(t) * v.nd + c ], y, d );
        N0[x] = y;
      }
    };

    // edge features of layer 0 (thread per edge value)
    struct InitEdgeFunctor
    {
      Dpa3View v;
      const double *r, *s;
      double* SE0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const
      {
        const size_t k = x / v.ed; const int c = int( x % v.ed );
        const double xin = v.use_dist ? r[k] : s[k];
        double e = bias( v, v.edge_embd, c ) + xin * wt( v, v.edge_embd, 0, c );
        if( !v.use_dist ) { double d; act_fdf( v, e, e, d ); }
        SE0[x] = e;
      }
    };

    // angle features of layer 0 (thread per pair value)
    struct InitAngleFunctor
    {
      Dpa3View v;
      const double* cosv;
      double* SA0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const
      {
        const size_t p = x / v.ad; const int c = int( x % v.ad );
        const double xin = cosv[p] * ( 1.0 / sqrt( M_PI ) );
        SA0[x] = bias( v, v.angle_embd, c ) + xin * wt( v, v.angle_embd, 0, c );
      }
    };

    // ------------------------------------------------------------------ one layer of one atom (block)

    // forward of layer l (intermediates into the scratch). out_n / out_e / out_a: outputs (nullptr: not written)
    ONIKA_HOST_DEVICE_FUNC inline void layer_forward( const Dpa3View& v, int l, const Dpa3Atoms& A, int64_t e0, int n, int nA,
                                                      const double* nvec, const double* Nl, const double* e_in, const double* a_in,
                                                      const Dpa3ScratchPtrs& P, double* out_n, double* out_e, double* out_a, int Bs, int tid )
    {
      const DPA3Layer& L = v.L[l];
      const int nd = v.nd, ed = v.ed, ad = v.ad, ax = v.ax, nca = v.nca, eca = v.eca;
      const bool last = l == v.NL - 1;
      const int64_t np = int64_t(nA) * nA;
      // node self, hg sums
      D3_FOR( c, nd )
      {
        double z = bias( v, L.node_self, int(c) );
        for(int i=0;i<nd;i++) z += nvec[i] * wt( v, L.node_self, i, int(c) );
        act_fdf( v, z, P.a_self[c], P.d_self[c] );
      }
      D3_FOR( x, 3*ed + 3*nd )
      {
        double sum = 0.0;
        if( x < 3*ed )
        {
          const int xx = int( x / ed ), c = int( x % ed );
          for(int k=0;k<n;k++) { const double sw = A.w[e0+k] * v.s_sym; sum += A.h2[3*(e0+k)+xx] * sw * e_in[size_t(k)*ed + c]; }
          P.hg_e[x] = sum;
        }
        else
        {
          const int y = int( x - 3*ed ), xx = y / nd, c = y % nd;
          for(int k=0;k<n;k++) { const double sw = A.w[e0+k] * v.s_sym; sum += A.h2[3*(e0+k)+xx] * sw * Nl[ size_t( A.ej[e0+k] ) * nd + c ]; }
          P.hg_n[y] = sum;
        }
      }
      D3_SYNC();
      // grrg
      D3_FOR( x, ax*(ed+nd) )
      {
        const double* M; int width, a, c;
        if( x < ax*ed ) { M = P.hg_e; width = ed; a = int( x / ed ); c = int( x % ed ); }
        else { const int y = int( x - ax*ed ); M = P.hg_n; width = nd; a = y / nd; c = y % nd; }
        P.sym_in[x] = ( M[a] * M[c] + M[width + a] * M[width + c] + M[2*width + a] * M[2*width + c] ) / 3.0;
      }
      D3_SYNC();
      // node sym, bases of the node-edge message and edge self update
      D3_FOR( x, nd + nd + ed )
      {
        if( x < nd )
        {
          double z = bias( v, L.node_sym, int(x) );
          for(int i=0;i<ax*(ed+nd);i++) z += P.sym_in[i] * wt( v, L.node_sym, i, int(x) );
          act_fdf( v, z, P.a_sym[x], P.d_sym[x] );
        }
        else if( x < 2*nd )
        {
          const int c = int( x - nd );
          double z = bias( v, L.node_edge, c );
          for(int i=0;i<nd;i++) z += nvec[i] * wt( v, L.node_edge, i, c );
          P.base_m[c] = z;
        }
        else
        {
          const int c = int( x - 2*nd );
          double z = bias( v, L.edge_self, c );
          for(int i=0;i<nd;i++) z += nvec[i] * wt( v, L.edge_self, i, c );
          P.base_e[c] = z;
        }
      }
      D3_SYNC();
      // per edge: message z = base + [n_j | e] W[nd:], edge self likewise
      D3_FOR( x, int64_t(n) * ( nd + ( last ? 0 : ed ) ) )
      {
        const int width = nd + ( last ? 0 : ed );
        const int k = int( x / width ), c = int( x % width );
        const double* nj = Nl + size_t( A.ej[e0+k] ) * nd;
        const double* e = e_in + size_t(k) * ed;
        if( c < nd )
        {
          double z = P.base_m[c];
          for(int i=0;i<nd;i++) z += nj[i] * wt( v, L.node_edge, nd + i, c );
          for(int i=0;i<ed;i++) z += e[i] * wt( v, L.node_edge, 2*nd + i, c );
          act_fdf( v, z, P.a_msg[size_t(k)*nd + c], P.d_msg[size_t(k)*nd + c] );
        }
        else
        {
          const int o = c - nd;
          double z = P.base_e[o];
          for(int i=0;i<nd;i++) z += nj[i] * wt( v, L.edge_self, nd + i, o );
          for(int i=0;i<ed;i++) z += e[i] * wt( v, L.edge_self, 2*nd + i, o );
          act_fdf( v, z, P.a_es[size_t(k)*ed + o], P.d_es[size_t(k)*ed + o] );
        }
      }
      D3_SYNC();
      // node output
      if( out_n != nullptr )
      {
        const double *rn0 = v.W + L.n_res[0], *rn1 = v.W + L.n_res[1], *rn2 = v.W + L.n_res[2];
        D3_FOR( c, nd )
        {
          double msg = 0.0;
          for(int k=0;k<n;k++) msg += P.a_msg[size_t(k)*nd + c] * A.w[e0+k];
          out_n[c] = nvec[c] + rn0[c] * P.a_self[c] + rn1[c] * P.a_sym[c] + rn2[c] * msg * v.s_msg;
        }
      }
      if( last ) return;
      // compressed features
      D3_FOR( x, nca + int64_t(nA) * eca )
      {
        if( x < nca )
        {
          if( v.compress == 2 ) { double z = 0.0; for(int i=0;i<nd;i++) z += nvec[i] * wt( v, L.compress_n, i, int(x) ); P.nc[x] = z; }
          else P.nc[x] = nvec[x];
        }
        else
        {
          const int y = int( x - nca ), k = y / eca, c = y % eca;
          const double* e = e_in + size_t(k) * ed;
          if( v.compress == 2 ) { double z = 0.0; for(int i=0;i<ed;i++) z += e[i] * wt( v, L.compress_e, i, c ); P.ec[size_t(k)*eca + c] = z; }
          else P.ec[size_t(k)*eca + c] = e[c];
        }
      }
      D3_SYNC();
      // angle linears: bn = b + nc W[ad:ad+nca], pk_b = ec_b W[ad+nca:], pj_a = ec_a W[ad+nca+eca:]
      D3_FOR( x, ed + ad + int64_t(nA) * 2 * ( ed + ad ) )
      {
        if( x < ed + ad )
        {
          const bool one = x < ed;
          const DPA3Lin& Lw = one ? L.edge_angle1 : L.angle_self;
          const int c = one ? int(x) : int( x - ed );
          double z = bias( v, Lw, c );
          for(int i=0;i<nca;i++) z += P.nc[i] * wt( v, Lw, ad + i, c );
          ( one ? P.bn1 : P.bn2 )[c] = z;
        }
        else
        {
          const int64_t y = x - ( ed + ad );
          const int width = 2 * ( ed + ad );
          const int k = int( y / width ), c0 = int( y % width );
          const double* ec = P.ec + size_t(k) * eca;
          // c0: [pk1 ed | pj1 ed | pk2 ad | pj2 ad]
          const DPA3Lin& Lw = c0 < 2*ed ? L.edge_angle1 : L.angle_self;
          const int nout = c0 < 2*ed ? ed : ad;
          const int cc = c0 < 2*ed ? c0 : c0 - 2*ed;
          const bool pj = cc >= nout;
          const int c = pj ? cc - nout : cc;
          const int r0 = ad + nca + ( pj ? eca : 0 );
          double z = 0.0;
          for(int i=0;i<eca;i++) z += ec[i] * wt( v, Lw, r0 + i, c );
          double* dst = c0 < 2*ed ? ( pj ? P.pj1 : P.pk1 ) : ( pj ? P.pj2 : P.pk2 );
          dst[size_t(k)*nout + c] = z;
        }
      }
      D3_SYNC();
      // z[a][b] = bn + pk_b + pj_a + a_ab W[0:ad], for both linears
      D3_FOR( x, np * ( ed + ad ) )
      {
        const int width = ed + ad;
        const int64_t p = x / width; const int cc = int( x % width );
        const int a = int( p / nA ), b = int( p % nA );
        const double* aab = a_in + size_t(p) * ad;
        if( cc < ed )
        {
          const int c = cc;
          double z = P.bn1[c] + P.pk1[size_t(b)*ed + c] + P.pj1[size_t(a)*ed + c];
          for(int i=0;i<ad;i++) z += aab[i] * wt( v, L.edge_angle1, i, c );
          act_fdf( v, z, P.a_ea[size_t(p)*ed + c], P.d_ea[size_t(p)*ed + c] );
        }
        else
        {
          const int c = cc - ed;
          double z = P.bn2[c] + P.pk2[size_t(b)*ad + c] + P.pj2[size_t(a)*ad + c];
          for(int i=0;i<ad;i++) z += aab[i] * wt( v, L.angle_self, i, c );
          act_fdf( v, z, P.a_as[size_t(p)*ad + c], P.d_as[size_t(p)*ad + c] );
        }
      }
      D3_SYNC();
      // edge-angle reduction, full input of linear2
      D3_FOR( x, int64_t(n) * ed )
      {
        const int k = int( x / ed ), c = int( x % ed );
        double f;
        if( k < nA )
        {
          double rr = 0.0;
          for(int b=0;b<nA;b++)
          {
            const double ff = A.aw[e0+k] * A.aw[e0+b] * v.s_ang;
            rr += ff * P.a_ea[ ( size_t(k) * nA + b ) * ed + c ];
          }
          P.red[x] = rr;
          f = rr;
        }
        else f = v.smooth_edge ? 0.0 : e_in[x];
        P.full[x] = f;
      }
      D3_SYNC();
      D3_FOR( x, int64_t(n) * ed )
      {
        const int k = int( x / ed ), c = int( x % ed );
        double z = bias( v, L.edge_angle2, c );
        for(int i=0;i<ed;i++) z += P.full[size_t(k)*ed + i] * wt( v, L.edge_angle2, i, c );
        act_fdf( v, z, P.a_e2[x], P.d_e2[x] );
      }
      D3_SYNC();
      // edge and angle outputs
      if( out_e != nullptr )
      {
        const double *re0 = v.W + L.e_res[0], *re1 = v.W + L.e_res[1], *ra0 = v.W + L.a_res;
        D3_FOR( x, int64_t(n) * ed ) { const int c = int( x % ed ); out_e[x] = e_in[x] + re0[c] * P.a_es[x] + re1[c] * P.a_e2[x]; }
        D3_FOR( x, np * ad ) { const int c = int( x % ad ); out_a[x] = a_in[x] + ra0[c] * P.a_as[x]; }
      }
    }

    // ------------------------------------------------------------------ kernels

    struct Dpa3LayerStore
    {
      double* N;      // [NL+1][n_nodes][nd]
      double* G;      // [NL+1][n_nodes][nd]
      double* SE;     // [NL][E][ed]
      double* SA;     // [NL][P][ad]
      size_t n_nodes;
    };

    struct ForwardFunctor
    {
      Dpa3View v;
      Dpa3Atoms A;
      Dpa3LayerStore S;
      Dpa3ScratchSizes sc;
      int l;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int q = sc.q0 + int(qq);
        const int i = A.central_atoms[q];
        const int64_t e0 = A.eoff[q], p0 = A.poff[q];
        const int n = int( A.eoff[q+1] - e0 ), nA = A.na[q];
        const int nd = v.nd, ed = v.ed, ad = v.ad;
        const Dpa3ScratchPtrs P = atom_ptr( v, sc, q, e0, n, p0, int64_t(nA) * nA );
        const double* Nl = S.N + size_t(l) * S.n_nodes * nd;
        const double* e_in = S.SE + ( size_t(l) * A.E + e0 ) * ed;
        const double* a_in = S.SA + ( size_t(l) * A.P + p0 ) * ad;
        double* out_n = S.N + ( size_t(l+1) * S.n_nodes + i ) * nd;
        const bool keep = l + 1 < v.NL;
        double* out_e = keep ? S.SE + ( size_t(l+1) * A.E + e0 ) * ed : nullptr;
        double* out_a = keep ? S.SA + ( size_t(l+1) * A.P + p0 ) * ad : nullptr;
        layer_forward( v, l, A, e0, n, nA, Nl + size_t(i) * nd, Nl, e_in, a_in, P, out_n, out_e, out_a, Bs, tid );
      }
    };

    // fitting network, block per atom (a thread per neuron): energy and dE/dn of the last layer
    struct FitFunctor
    {
      DeepmdModelView fit;
      int nd, tdim, concat;  // descriptor width, type embedding width (concatenated to the input when concat)
      const double* tebd;    // [type][tdim]
      const int* central_atoms;
      const int* type;
      const double* NNL;     // node features of the last layer
      double* GNL;           // dE/dn of the last layer
      double* energy_atom;
      double* X;             // [n_central][kx]: input [gw], x and z of each layer [2 nl wmax], three gradient vectors [3 gw]
      int kx, wmax, gw;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int i = central_atoms[q], ti = type[i];
        const int din = nd + ( concat ? tdim : 0 );
        const DPNet& net = fit.fitting[ fit.fitting_mixed_types ? 0 : ti ];
        double* in = X + size_t(q) * kx;
        double* xz = in + gw;                         // layer l: x at xz + 2 l wmax, z at xz + (2 l + 1) wmax
        double* gb[3] = { xz + 2 * size_t( net.nlayers ) * wmax, nullptr, nullptr };
        gb[1] = gb[0] + gw; gb[2] = gb[1] + gw;
        D3_FOR( c, din ) in[c] = c < nd ? NNL[ size_t(i) * nd + c ] : tebd[ size_t(ti) * tdim + ( c - nd ) ];
        D3_SYNC();
        const double* x = in;
        for(int l=0;l<net.nlayers;l++)
        {
          const DPLayer& Ly = fit.layers[ net.first_layer + l ];
          double* y = xz + 2 * size_t(l) * wmax;
          double* z = y + wmax;
          D3_FOR( o, Ly.nout )
          {
            double s = fit.weights[ Ly.b + o ];
            for(int k=0;k<Ly.nin;k++) s += x[k] * fit.weights[ Ly.w + size_t(k) * Ly.nout + o ];
            z[o] = s;
            double a = dp_activation( Ly.activation, s );
            if( Ly.idt != size_t(-1) ) a *= fit.weights[ Ly.idt + o ];
            if( Ly.resnet == 1 ) a += x[o];
            else if( Ly.resnet == 2 ) a += x[ o % Ly.nin ];
            y[o] = a;
          }
          D3_SYNC();
          x = y;
        }
        if( tid == 0 ) { energy_atom[i] = x[0] + fit.energy_bias[ti]; gb[0][0] = 1.0; }
        D3_SYNC();
        // backward: dy (output gradient of layer l) -> dz -> dx, three distinct buffers rotated
        int iy = 0, iz = 1, ix = 2;
        for(int l=net.nlayers-1;l>=0;l--)
        {
          const DPLayer& Ly = fit.layers[ net.first_layer + l ];
          const double* z = xz + ( 2 * size_t(l) + 1 ) * wmax;
          const double* dy = gb[iy];
          double* dz = gb[iz];
          double* dx = gb[ix];
          D3_FOR( o, Ly.nout )
          {
            double g = dy[o] * dp_activation_grad( Ly.activation, z[o] );
            if( Ly.idt != size_t(-1) ) g *= fit.weights[ Ly.idt + o ];
            dz[o] = g;
          }
          D3_SYNC();
          D3_FOR( k, Ly.nin )
          {
            double s = 0.0;
            for(int o=0;o<Ly.nout;o++) s += fit.weights[ Ly.w + size_t(k) * Ly.nout + o ] * dz[o];
            if( Ly.resnet == 1 ) s += dy[k];
            else if( Ly.resnet == 2 ) s += dy[k] + dy[k + Ly.nin];
            dx[k] = s;
          }
          D3_SYNC();
          const int t = iy; iy = ix; ix = t;
        }
        D3_FOR( c, nd ) GNL[ size_t(i) * nd + c ] = gb[iy][c];
      }
    };

    // reverse of layer L for one atom
    struct ReverseFunctor
    {
      Dpa3View v;
      Dpa3Atoms A;
      Dpa3LayerStore S;
      Dpa3ScratchSizes sc;
      int l;
      const double* de_up;     // dE/de of the layer outputs (edges, layer l+1 inputs), nullptr: zero
      const double* da_up;
      double* de_down;         // dE/de of the layer inputs (written for l > 0)
      double* da_down;
      double* GG;              // [E][10] geometry gradients: gh2[3] gw gr gs gu[3] gaw
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t qq ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int q = sc.q0 + int(qq);
        const int i = A.central_atoms[q];
        const int64_t e0 = A.eoff[q], p0 = A.poff[q];
        const int n = int( A.eoff[q+1] - e0 ), nA = A.na[q];
        const int64_t np = int64_t(nA) * nA;
        const int nd = v.nd, ed = v.ed, ad = v.ad, ax = v.ax, nca = v.nca, eca = v.eca;
        const DPA3Layer& L = v.L[l];
        const bool last = l == v.NL - 1;
        const Dpa3ScratchPtrs P = atom_ptr( v, sc, q, e0, n, p0, np );
        const double* Nl = S.N + size_t(l) * S.n_nodes * nd;
        const double* nvec = Nl + size_t(i) * nd;
        const double* e_in = S.SE + ( size_t(l) * A.E + e0 ) * ed;
        const double* a_in = S.SA + ( size_t(l) * A.P + p0 ) * ad;
        layer_forward( v, l, A, e0, n, nA, nvec, Nl, e_in, a_in, P, nullptr, nullptr, nullptr, Bs, tid );
        D3_SYNC();
        const double* dn = S.G + ( size_t(l+1) * S.n_nodes + i ) * nd;
        const double* de = de_up != nullptr ? de_up + e0 * ed : nullptr;
        const double* da = da_up != nullptr ? da_up + p0 * ad : nullptr;
        double* de_in = de_down + e0 * ed;      // also used as scratch for l == 0
        double* da_in = da_down + p0 * ad;
        double* gg = GG + e0 * 10;
        const double *rn0 = v.W + L.n_res[0], *rn1 = v.W + L.n_res[1], *rn2 = v.W + L.n_res[2];
        const double *re0 = v.W + L.e_res[0], *re1 = v.W + L.e_res[1], *ra0 = v.W + L.a_res;
        // residual identities, dz of node self / sym, dZe2 (edge linear2), dZm / dZe (messages)
        D3_FOR( x, int64_t(n) * ed ) de_in[x] = de != nullptr ? de[x] : 0.0;
        D3_FOR( x, np * ad ) da_in[x] = da != nullptr ? da[x] : 0.0;
        D3_FOR( c, nd ) P.dzs[c] = rn1[c] * dn[c] * P.d_sym[c];
        D3_FOR( x, int64_t(n) * nd )
        {
          const int k = int( x / nd ), c = int( x % nd );
          P.dZm[x] = rn2[c] * dn[c] * v.s_msg * A.w[e0+k] * P.d_msg[x];
        }
        D3_FOR( x, int64_t(n) * ed )
        {
          const int c = int( x % ed );
          P.dZe[x] = ( !last && de != nullptr ) ? re0[c] * de[x] * P.d_es[x] : 0.0;
          P.dZe2[x] = ( !last && de != nullptr ) ? re1[c] * de[x] * P.d_e2[x] : 0.0;
        }
        D3_SYNC();
        // dn_in (node self), dsym (sym linear), dbase_n / dbase_e (column sums of dZm / dZe), message gradients of w
        D3_FOR( x, nd + ax*(ed+nd) + nd + ed + n )
        {
          if( x < nd )
          {
            double s = 0.0;
            for(int o=0;o<nd;o++) s += wt( v, L.node_self, int(x), o ) * ( rn0[o] * dn[o] * P.d_self[o] );
            P.dn_in[x] = dn[x] + s;
          }
          else if( x < nd + ax*(ed+nd) )
          {
            const int r = int( x - nd );
            double s = 0.0;
            for(int o=0;o<nd;o++) s += wt( v, L.node_sym, r, o ) * P.dzs[o];
            P.dsym[r] = s;
          }
          else if( x < 2*nd + ax*(ed+nd) )
          {
            const int c = int( x - nd - ax*(ed+nd) );
            double s = 0.0;
            for(int k=0;k<n;k++) s += P.dZm[size_t(k)*nd + c];
            P.dbase_n[c] = s;
          }
          else if( x < 2*nd + ax*(ed+nd) + ed )
          {
            const int c = int( x - 2*nd - ax*(ed+nd) );
            double s = 0.0;
            for(int k=0;k<n;k++) s += P.dZe[size_t(k)*ed + c];
            P.dbase_e[c] = s;
          }
          else
          {
            const int k = int( x - 2*nd - ax*(ed+nd) - ed );
            double gsw = 0.0;
            for(int c=0;c<nd;c++) gsw += rn2[c] * dn[c] * v.s_msg * P.a_msg[size_t(k)*nd + c];
            gg[10*k + 3] += gsw;
          }
        }
        D3_SYNC();
        // grrg backward: dM[x][c] = sum_a<ax dG[a][c] M[x][a] / 3 + (c < ax) sum_c' dG[c][c'] M[x][c'] / 3
        D3_FOR( x, 3*ed + 3*nd )
        {
          const bool e = x < 3*ed;
          const int width = e ? ed : nd;
          const int y = e ? int(x) : int( x - 3*ed );
          const int xx = y / width, c = y % width;
          const double* M = e ? P.hg_e : P.hg_n;
          const double* dG = P.dsym + ( e ? 0 : ax*ed );
          double s = 0.0;
          for(int a=0;a<ax;a++) s += dG[size_t(a)*width + c] / 3.0 * M[xx*width + a];
          if( c < ax ) for(int cc=0;cc<width;cc++) s += dG[size_t(c)*width + cc] / 3.0 * M[xx*width + cc];
          ( e ? P.dhg_e : P.dhg_n )[y] = s;
        }
        // dn_in += Wne[0:nd] dbase_n + Wes[0:nd] dbase_e (after the sync below)
        D3_SYNC();
        D3_FOR( c, nd )
        {
          double s = 0.0;
          for(int o=0;o<nd;o++) s += wt( v, L.node_edge, int(c), o ) * P.dbase_n[o];
          for(int o=0;o<ed;o++) s += wt( v, L.edge_self, int(c), o ) * P.dbase_e[o];
          P.dn_in[c] += s;
        }
        // per edge: sym gradients (de, dnj, h2, w) and dX = dZm Wne[nd:]^T + dZe Wes[nd:]^T
        D3_FOR( x, int64_t(n) * ( nd + ed ) )
        {
          const int k = int( x / ( nd + ed ) ), c = int( x % ( nd + ed ) );
          const double* h = A.h2 + 3*(e0+k);
          const double sw = A.w[e0+k] * v.s_sym;
          double s = 0.0;
          for(int o=0;o<nd;o++) s += P.dZm[size_t(k)*nd + o] * wt( v, L.node_edge, nd + c, o );
          for(int o=0;o<ed;o++) s += P.dZe[size_t(k)*ed + o] * wt( v, L.edge_self, nd + c, o );
          if( c < nd )
          {
            double t = 0.0;
            for(int xx=0;xx<3;xx++) t += P.dhg_n[xx*nd + c] * h[xx] * sw;
            P.dnj[size_t(k)*nd + c] = t + s;
          }
          else
          {
            const int ce = c - nd;
            double t = 0.0;
            for(int xx=0;xx<3;xx++) t += P.dhg_e[xx*ed + ce] * h[xx] * sw;
            de_in[size_t(k)*ed + ce] += t + s;
          }
        }
        D3_FOR( k, n )
        {
          const double* h = A.h2 + 3*(e0+k);
          const double sw = A.w[e0+k] * v.s_sym;
          const double* e = e_in + size_t(k) * ed;
          const double* nj = Nl + size_t( A.ej[e0+k] ) * nd;
          double gsw = 0.0;
          for(int xx=0;xx<3;xx++)
          {
            double gh = 0.0;
            for(int c=0;c<ed;c++) gh += P.dhg_e[xx*ed + c] * e[c];
            for(int c=0;c<nd;c++) gh += P.dhg_n[xx*nd + c] * nj[c];
            gg[10*k + xx] += gh * sw;
            gsw += gh * h[xx];
          }
          gg[10*k + 3] += gsw * v.s_sym;
        }
        D3_SYNC();
        if( !last )
        {
          // dfull = dZe2 W2^T; dred (angle edges) or de_in (other edges, no smooth update)
          D3_FOR( x, int64_t(n) * ed )
          {
            const int k = int( x / ed ), c = int( x % ed );
            double s = 0.0;
            for(int o=0;o<ed;o++) s += P.dZe2[size_t(k)*ed + o] * wt( v, L.edge_angle2, c, o );
            if( k < nA ) P.dred[x] = s;
            else if( !v.smooth_edge ) de_in[x] += s;
          }
          D3_SYNC();
          // dZa1, dZa2 per pair
          D3_FOR( x, np * ( ed + ad ) )
          {
            const int width = ed + ad;
            const int64_t p = x / width; const int cc = int( x % width );
            const int a = int( p / nA ), b = int( p % nA );
            if( cc < ed )
            {
              const double f = A.aw[e0+a] * A.aw[e0+b] * v.s_ang;
              P.dZa1[size_t(p)*ed + cc] = P.dred[size_t(a)*ed + cc] * f * P.d_ea[size_t(p)*ed + cc];
            }
            else
            {
              const int c = cc - ed;
              P.dZa2[size_t(p)*ad + c] = ra0[c] * ( da != nullptr ? da[size_t(p)*ad + c] : 0.0 ) * P.d_as[size_t(p)*ad + c];
            }
          }
          // gaw: thread per angle edge a, sum over b of gf(a,b) aw_b + gf(b,a) aw_b
          D3_FOR( a, nA )
          {
            double s = 0.0;
            for(int b=0;b<nA;b++)
            {
              double gab = 0.0, gba = 0.0;
              for(int c=0;c<ed;c++)
              {
                gab += P.dred[size_t(a)*ed + c] * P.a_ea[ ( size_t(a) * nA + b ) * ed + c ];
                gba += P.dred[size_t(b)*ed + c] * P.a_ea[ ( size_t(b) * nA + a ) * ed + c ];
              }
              s += ( gab + gba ) * A.aw[e0+b] * v.s_ang;
            }
            gg[10*a + 9] += s;
          }
          D3_SYNC();
          // row / column sums
          D3_FOR( x, int64_t(nA) * 2 * ( ed + ad ) )
          {
            const int width = 2 * ( ed + ad );
            const int a = int( x / width ), cc = int( x % width );
            // [rs1 ed | cs1 ed | rs2 ad | cs2 ad]
            double s = 0.0;
            if( cc < 2*ed )
            {
              const bool row = cc < ed; const int c = row ? cc : cc - ed;
              for(int b=0;b<nA;b++) s += P.dZa1[ ( row ? size_t(a) * nA + b : size_t(b) * nA + a ) * ed + c ];
              ( row ? P.rs1 : P.cs1 )[size_t(a)*ed + c] = s;
            }
            else
            {
              const int y = cc - 2*ed; const bool row = y < ad; const int c = row ? y : y - ad;
              for(int b=0;b<nA;b++) s += P.dZa2[ ( row ? size_t(a) * nA + b : size_t(b) * nA + a ) * ad + c ];
              ( row ? P.rs2 : P.cs2 )[size_t(a)*ad + c] = s;
            }
          }
          D3_SYNC();
          D3_FOR( x, ed + ad )
          {
            double s = 0.0;
            if( x < ed ) { for(int a=0;a<nA;a++) s += P.rs1[size_t(a)*ed + x]; P.t1[x] = s; }
            else { const int c = int( x - ed ); for(int a=0;a<nA;a++) s += P.rs2[size_t(a)*ad + c]; P.t2[c] = s; }
          }
          D3_SYNC();
          // da_in += dZa1 W1[0:ad]^T + dZa2 Was[0:ad]^T; dnc; dec
          D3_FOR( x, np * ad + nca + int64_t(nA) * eca )
          {
            if( x < np * ad )
            {
              const int64_t p = x / ad; const int c = int( x % ad );
              double s = 0.0;
              for(int o=0;o<ed;o++) s += P.dZa1[size_t(p)*ed + o] * wt( v, L.edge_angle1, c, o );
              for(int o=0;o<ad;o++) s += P.dZa2[size_t(p)*ad + o] * wt( v, L.angle_self, c, o );
              da_in[x] += s;
            }
            else if( x < np * ad + nca )
            {
              const int c = int( x - np * ad );
              double s = 0.0;
              for(int o=0;o<ed;o++) s += wt( v, L.edge_angle1, ad + c, o ) * P.t1[o];
              for(int o=0;o<ad;o++) s += wt( v, L.angle_self, ad + c, o ) * P.t2[o];
              P.dnc[c] = s;
            }
            else
            {
              const int y = int( x - np * ad - nca ), a = y / eca, c = y % eca;
              double s = 0.0;
              for(int o=0;o<ed;o++) s += P.cs1[size_t(a)*ed + o] * wt( v, L.edge_angle1, ad + nca + c, o );
              for(int o=0;o<ed;o++) s += P.rs1[size_t(a)*ed + o] * wt( v, L.edge_angle1, ad + nca + eca + c, o );
              for(int o=0;o<ad;o++) s += P.cs2[size_t(a)*ad + o] * wt( v, L.angle_self, ad + nca + c, o );
              for(int o=0;o<ad;o++) s += P.rs2[size_t(a)*ad + o] * wt( v, L.angle_self, ad + nca + eca + c, o );
              P.dec[size_t(a)*eca + c] = s;
            }
          }
          D3_SYNC();
          // compressed features back to the node / edges
          D3_FOR( x, nd + int64_t(nA) * ed )
          {
            if( x < nd )
            {
              if( v.compress == 2 ) { double s = 0.0; for(int c=0;c<nca;c++) s += wt( v, L.compress_n, int(x), c ) * P.dnc[c]; P.dn_in[x] += s; }
              else if( x < nca ) P.dn_in[x] += P.dnc[x];
            }
            else
            {
              const int y = int( x - nd ), k = y / ed, c = y % ed;
              if( v.compress == 2 ) { double s = 0.0; for(int o=0;o<eca;o++) s += wt( v, L.compress_e, c, o ) * P.dec[size_t(k)*eca + o]; de_in[size_t(k)*ed + c] += s; }
              else if( c < eca ) de_in[size_t(k)*ed + c] += P.dec[size_t(k)*eca + c];
            }
          }
          D3_SYNC();
        }
        // node gradients into G[l] (atom and neighbours), or the initial embeddings for l == 0
        if( l > 0 )
        {
          double* Gl = S.G + size_t(l) * S.n_nodes * nd;
          D3_FOR( c, nd ) ONIKA_CU_ATOMIC_ADD( Gl[ size_t(i) * nd + c ] , P.dn_in[c] );
          D3_FOR( x, int64_t(n) * nd )
          {
            const int k = int( x / nd ), c = int( x % nd );
            ONIKA_CU_ATOMIC_ADD( Gl[ size_t( A.ej[e0+k] ) * nd + c ] , P.dnj[x] );
          }
        }
        else
        {
          // edge embedding: dE/dr or dE/ds; angle embedding: dE/du
          D3_FOR( k, n )
          {
            const double xin = v.use_dist ? A.r[e0+k] : A.s[e0+k];
            double gx = 0.0;
            for(int c=0;c<ed;c++)
            {
              double gz = de_in[size_t(k)*ed + c];
              if( !v.use_dist )
              {
                const double z = wt( v, v.edge_embd, 0, c ) * xin + bias( v, v.edge_embd, c );
                double a_, d_;
                act_fdf( v, z, a_, d_ );
                gz *= d_;
              }
              gx += gz * wt( v, v.edge_embd, 0, c );
            }
            gg[10*k + ( v.use_dist ? 4 : 5 )] += gx;
          }
          const double isp = 1.0 / sqrt( M_PI );
          D3_FOR( a, nA )
          {
            double gu[3] = { 0.0, 0.0, 0.0 };
            for(int b=0;b<nA;b++)
            {
              double gab = 0.0, gba = 0.0;
              for(int c=0;c<ad;c++)
              {
                const double wc = wt( v, v.angle_embd, 0, c );
                gab += da_in[ ( size_t(a) * nA + b ) * ad + c ] * wc;
                gba += da_in[ ( size_t(b) * nA + a ) * ad + c ] * wc;
              }
              const double gc = ( gab + gba ) * isp * ( 1.0 - 1e-6 );
              for(int xx=0;xx<3;xx++) gu[xx] += gc * A.u[3*(e0+b) + xx];
            }
            for(int xx=0;xx<3;xx++) gg[10*a + 6 + xx] += gu[xx];
          }
        }
      }
    };

    // geometry gradients -> forces and per-atom virials (block per atom, a thread per edge)
    struct ForcesFunctor
    {
      Dpa3View v;
      Dpa3Atoms A;
      const double* GG;
      double* f;
      double* virial_atom;   // [n_nodes][9]
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int i = A.central_atoms[q], ti = A.type[i];
        const int64_t e0 = A.eoff[q];
        const int n = int( A.eoff[q+1] - e0 ), nA = A.na[q];
        const double* sd = v.dstd + 4 * ti;
        double fi[3] = { 0.0, 0.0, 0.0 }, vi[9] = { 0,0,0, 0,0,0, 0,0,0 };
        D3_FOR( k, n )
        {
          const int64_t e = e0 + k;
          const double* d = A.d + 3*e;
          const double* gg = GG + 10*e;
          const double r = A.r[e], q_ = A.qq[e], w = A.w[e], dw = A.dw[e];
          double g[3] = { 0.0, 0.0, 0.0 };
          double radial = 0.0;
          for(int x=0;x<3;x++)
          {
            const double gh = gg[x] / sd[1+x];
            g[x] += gh * w / ( q_ * q_ );
            radial += gh * d[x] * ( dw / ( q_ * q_ ) - 2.0 * w / ( q_ * q_ * q_ ) );
          }
          radial += gg[3] * dw;
          radial += gg[4];
          radial += gg[5] / sd[0] * ( dw / q_ - w / ( q_ * q_ ) );
          if( k < nA )
          {
            radial += gg[9] * A.adw[e];
            const double re = r + 1e-6;
            const double* gu = gg + 6;
            const double gd = gu[0]*d[0] + gu[1]*d[1] + gu[2]*d[2];
            for(int x=0;x<3;x++) g[x] += gu[x] / re;
            radial -= gd / ( re * re );
          }
          for(int x=0;x<3;x++) g[x] += radial * d[x] / r;
          if( g[0] == 0.0 && g[1] == 0.0 && g[2] == 0.0 ) continue;
          for(int x=0;x<3;x++) fi[x] += g[x];
          for(int x=0;x<3;x++) for(int y=0;y<3;y++) vi[3*x+y] += -g[x] * d[y];
          const int j = A.ej[e];
          for(int x=0;x<3;x++) ONIKA_CU_ATOMIC_ADD( f[ 3*size_t(j) + x ] , -g[x] );
        }
        for(int x=0;x<3;x++) if( fi[x] != 0.0 ) ONIKA_CU_ATOMIC_ADD( f[ 3*size_t(i) + x ] , fi[x] );
        for(int x=0;x<9;x++) if( vi[x] != 0.0 ) ONIKA_CU_ATOMIC_ADD( virial_atom[ 9*size_t(i) + x ] , vi[x] );
      }
    };

    // outputs into the grid (thread per cell)
    template<class CellsT, bool Virial>
    struct ScatterFunctor
    {
      CellsT* cells;
      const size_t* poff;
      const double* f;
      const double* energy_atom;
      const double* virial_atom;
      double conv;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t c ) const
      {
        const size_t np = cells[c].size();
        auto* fx = cells[c][exanb::field::fx];
        auto* fy = cells[c][exanb::field::fy];
        auto* fz = cells[c][exanb::field::fz];
        auto* ep = cells[c][exanb::field::ep];
        for(size_t p=0;p<np;p++)
        {
          const size_t i = poff[c] + p;
          fx[p] += f[3*i] * conv;
          fy[p] += f[3*i+1] * conv;
          fz[p] += f[3*i+2] * conv;
          ep[p] += energy_atom[i] * conv;
          if constexpr ( Virial )
          {
            const double* v = virial_atom + 9*i;
            cells[c][exanb::field::virial][p] += exanb::Mat3d{ v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8] } * conv;
          }
        }
      }
    };

#   undef D3_FOR
#   undef D3_SYNC

    // ------------------------------------------------------------------ buffers and driver

    struct Dpa3Buffers
    {
      Dpa3DeviceModel model;
      const DPA3Model* built_for = nullptr;   // model the device copy was built from
      mlip_utils::FlatBonds flat;
      CudaMMVector<int> nsel, na;
      CudaMMVector<int64_t> eoff, poff;
      CudaMMVector<int> ej;
      CudaMMVector<int64_t> eb;
      CudaMMVector<double> d, r, qq, w, dw, h2, s, u, aw, adw, cosv;
      CudaMMVector<double> N, G, SE, SA, dSE[2], dSA[2], GG, f, energy_atom, virial_atom, XE, XP, XA, FX;
    };

    template<class T> inline void grow( CudaMMVector<T>& v, size_t n ) { if( v.size() < n ) v.resize( n ); }

    // chunks of consecutive central atoms whose scratch fits max_doubles
    inline void make_chunks( const int64_t* eoff, const int64_t* poff, int n_central, int ke, int kp, int ka, double max_doubles,
                             std::vector<int>& cuts )
    {
      cuts.clear(); cuts.push_back( 0 );
      double acc = 0.0;
      for(int q=0;q<n_central;q++)
      {
        const double c = double( eoff[q+1] - eoff[q] ) * ke + double( poff[q+1] - poff[q] ) * kp + ka;
        if( acc > 0.0 && acc + c > max_doubles ) { cuts.push_back( q ); acc = 0.0; }
        acc += c;
      }
      cuts.push_back( n_central );
    }

    // DPA3 on the GPU. Returns false (nothing computed) when the stored edge / angle features would exceed store_gb.
    template<class GridT, class LaunchT>
    inline bool dpa3_gpu_compute( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                  const DPA3Model& m, const DeepmdModelView& fit, const std::vector<int>& species_type,
                                  const exanb::GhostCommunicationScheme* scheme, MPI_Comm comm, Dpa3Buffers& B, double store_gb,
                                  double scratch_gb, const LaunchT& pec )
    {
      using namespace exanb;
      static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;
      static constexpr double conv_energy = EXASTAMP_CONST_QUANTITY( 1. * eV );
      if( B.built_for != &m ) { B.model.build( m ); B.built_for = &m; }
      const Dpa3View& v = B.model.v;
      const int nd = v.nd, ed = v.ed, ad = v.ad, NL = v.NL;

      mlip_utils::BondsView bv;
      mlip_utils::OutputsView out;
      mlip_utils::gather_bonds_gpu( grid, chunk_neighbors, domain, species_type, m.nt, m.rc, false, B.flat, bv, out, pec );
      const int n_central = bv.n_central;
      const size_t n_nodes = bv.n_nodes;
      const size_t* cpoff = grid.cell_particle_offset_data();

      // ---- edge / angle counts, offsets
      grow( B.nsel, n_central ); grow( B.na, n_central );
      pec.flat( n_central, CountFunctor{ v, bv, B.nsel.data(), B.na.data() }, "dpa3_count" );
      grow( B.eoff, size_t(n_central) + 1 ); grow( B.poff, size_t(n_central) + 1 );
      B.eoff[0] = 0; B.poff[0] = 0;
      for(int q=0;q<n_central;q++) { B.eoff[q+1] = B.eoff[q] + B.nsel[q]; B.poff[q+1] = B.poff[q] + int64_t( B.na[q] ) * B.na[q]; }
      const int64_t E = B.eoff[n_central], P = B.poff[n_central];
      const double store_bytes = 8.0 * double( E * ed + P * ad ) * NL;
      if( store_bytes > store_gb * 1e9 ) return false;

      // ---- geometry
      grow( B.ej, E ); grow( B.eb, E );
      for(auto* x : { &B.d, &B.h2, &B.u }) grow( *x, 3 * size_t(E) );
      for(auto* x : { &B.r, &B.qq, &B.w, &B.dw, &B.s, &B.aw, &B.adw }) grow( *x, size_t(E) );
      grow( B.cosv, size_t(P) );
      GeomEdges ge{ B.ej.data(), B.eb.data(), B.d.data(), B.r.data(), B.qq.data(), B.w.data(), B.dw.data(), B.h2.data(), B.s.data(),
                    B.u.data(), B.aw.data(), B.adw.data(), B.cosv.data() };
      pec.block( n_central, GeometryFunctor{ v, bv, B.eoff.data(), B.poff.data(), B.na.data(), ge }, "dpa3_geometry" );
      const Dpa3Atoms A{ bv.central_atoms, bv.type, B.eoff.data(), B.poff.data(), B.na.data(), B.ej.data(), B.eb.data(),
                       B.d.data(), B.r.data(), B.qq.data(), B.w.data(), B.dw.data(), B.h2.data(), B.s.data(), B.u.data(),
                       B.aw.data(), B.adw.data(), B.cosv.data(), E, P };

      // ---- node features, initial edge / angle features (store: every layer input)
      const size_t nrow = n_nodes * nd;
      grow( B.N, nrow * ( NL + 1 ) ); grow( B.G, nrow * ( NL + 1 ) );
      grow( B.SE, size_t(E) * ed * NL ); grow( B.SA, size_t(P) * ad * NL );
      pec.flat( nrow * ( NL + 1 ), ZeroFunctor{ B.N.data() }, "dpa3_zero" );
      pec.flat( nrow, InitNodeFunctor{ v, bv.type, B.N.data() }, "dpa3_init_node" );
      pec.flat( size_t(E) * ed, InitEdgeFunctor{ v, B.r.data(), B.s.data(), B.SE.data() }, "dpa3_init_edge" );
      pec.flat( size_t(P) * ad, InitAngleFunctor{ v, B.cosv.data(), B.SA.data() }, "dpa3_init_angle" );
      const Dpa3LayerStore S{ B.N.data(), B.G.data(), B.SE.data(), B.SA.data(), n_nodes };

      auto exchange = [&]( double* buf, bool to_ghost )
      {
        if( scheme == nullptr ) fatal_error() << "DPA3: no ghost communication scheme (a ghost update must run before deepmd_force)" << std::endl;
        GhostFlatBuffer fb;
        fb.m_data = buf; fb.m_row_size = nd; fb.m_row_stride = nd; fb.m_nrows = n_nodes;
        fb.m_type = GhostFlatBuffer::ValueType::Double;
        if( to_ghost ) flat_buffer_ghost_exchange<true>( comm, *scheme, cpoff, fb, 313 );
        else flat_buffer_ghost_exchange<false>( comm, *scheme, cpoff, fb, 314 );
      };

      // ---- per-atom scratch, by chunks of atoms
      Dpa3ScratchSizes sc;
      scratch_sizes( v, sc.ke, sc.kp, sc.ka );
      std::vector<int> cuts;
      make_chunks( B.eoff.data(), B.poff.data(), n_central, sc.ke, sc.kp, sc.ka, scratch_gb * 1e9 / 8.0, cuts );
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
        for(size_t c=0;c+1<cuts.size();c++) { const size_t nq = set_chunk( c ); pec.block( nq, ForwardFunctor{ v, A, S, sc, l }, "dpa3_forward" ); }
        exchange( B.N.data() + size_t(l+1) * nrow, true );
      }

      // ---- fitting network
      grow( B.f, 3 * n_nodes ); grow( B.energy_atom, n_nodes ); grow( B.virial_atom, 9 * n_nodes );
      pec.flat( n_nodes, ZeroFunctor{ B.energy_atom.data() }, "dpa3_zero" );
      pec.flat( nrow * ( NL + 1 ), ZeroFunctor{ B.G.data() }, "dpa3_zero" );
      {
        int wmax = 1, nlmax = 1;
        const int nfit = fit.fitting_mixed_types ? 1 : m.nt;
        for(int t=0;t<nfit;t++)
        {
          const DPNet& net = fit.fitting[t];
          nlmax = std::max( nlmax, net.nlayers );
          for(int l=0;l<net.nlayers;l++) wmax = std::max( wmax, fit.layers[ net.first_layer + l ].nout );
        }
        const int din = nd + ( v.concat ? nd : 0 );
        const int gw = std::max( wmax, din );
        const int kx = gw + 2 * nlmax * wmax + 3 * gw;
        grow( B.FX, size_t(n_central) * kx );
        pec.block( n_central, FitFunctor{ fit, nd, nd, v.concat, v.tebd, bv.central_atoms, bv.type, B.N.data() + size_t(NL) * nrow, B.G.data() + size_t(NL) * nrow,
                                     B.energy_atom.data(), B.FX.data(), kx, wmax, gw }, "dpa3_fit" );
      }

      // ---- reverse layers: edge / angle gradients ping-pong between dSE[0] and dSE[1]
      grow( B.GG, size_t(E) * 10 + 1 );
      pec.flat( size_t(E) * 10, ZeroFunctor{ B.GG.data() }, "dpa3_zero" );
      for(int k=0;k<2;k++) { grow( B.dSE[k], size_t(E) * ed + 1 ); grow( B.dSA[k], size_t(P) * ad + 1 ); }
      for(int L=NL-1;L>=0;L--)
      {
        ReverseFunctor rf{ v, A, S, sc, L,
                           L < NL - 1 ? B.dSE[(L+1)&1].data() : nullptr, L < NL - 1 ? B.dSA[(L+1)&1].data() : nullptr,
                           B.dSE[L&1].data(), B.dSA[L&1].data(), B.GG.data() };
        for(size_t c=0;c+1<cuts.size();c++) { const size_t nq = set_chunk( c ); rf.sc = sc; pec.block( nq, rf, "dpa3_reverse" ); }
        if( L > 0 ) exchange( B.G.data() + size_t(L) * nrow, false );
      }

      // ---- forces, virials, into the grid
      pec.flat( 3 * n_nodes, ZeroFunctor{ B.f.data() }, "dpa3_zero" );
      pec.flat( 9 * n_nodes, ZeroFunctor{ B.virial_atom.data() }, "dpa3_zero" );
      pec.block( n_central, ForcesFunctor{ v, A, B.GG.data(), B.f.data(), B.virial_atom.data() }, "dpa3_forces" );
      pec.flat( grid.number_of_cells(), ScatterFunctor<typename GridT::CellParticles, has_virial_field>{ grid.kernel_cells( pec.gpu() ), cpoff, B.f.data(),
                B.energy_atom.data(), B.virial_atom.data(), conv_energy }, "dpa3_scatter" );
      return true;
    }
  }
}

namespace onika
{
  namespace parallel
  {
    template<> struct ParallelForFunctorTraits< exaStamp::dpa3_gpu::ZeroFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa3_gpu::CountFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa3_gpu::GeometryFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa3_gpu::InitNodeFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa3_gpu::InitEdgeFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::dpa3_gpu::InitAngleFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa3_gpu::ForwardFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa3_gpu::FitFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa3_gpu::ReverseFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::dpa3_gpu::ForcesFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<class C, bool V> struct ParallelForFunctorTraits< exaStamp::dpa3_gpu::ScatterFunctor<C,V> > { static inline constexpr bool CudaCompatible = true; };
  }
}

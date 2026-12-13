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

// MACE (mace_model.h) on the GPU: mace_compute of mace_driver.h as onika kernels on the flat bonds of mlips/utils, the
// same formulas and, per value, the same summation order where no block reduction is involved.
//   setup    : bond lengths and harmonics (thread per bond), receivers, sender CSR (counts, scan, fill, sorted segments)
//   forward  : one kernel per op; node ops a block per atom (threads over channels), radial a block per tile of bonds,
//              node values read at the senders copied to the ghosts by the host exchange (unified memory) after their
//              producer
//   backward : one kernel per op from the top, ghost gradients folded into their owners before the producer's backward;
//              sender-side gradients gathered per sender through the sender CSR (no atomics on features)
//   forces   : dE/d(edge vector) per bond, forces per receiver and per sender, per-atom virials on the receivers
// Models with edge_mlp or harmonics beyond l = 4 run on the host (mace_gpu_supported).

#include <exaStamp/mlip_mace/mace_model.h>
#include <exaStamp/mlip_mace/mace_sh.h>
#include <exaStamp/mlip_mace/mace_spline.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include <exaStamp/mlip_utils/mlip_onika_launch.h>

#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/parallel_for.h>
#include <onika/parallel/block_parallel_for.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace exaStamp
{
  namespace mace_gpu
  {
    using onika::memory::CudaMMVector;
    using namespace mlip_mace;

    static constexpr int kTB = 16;          // bonds per radial tile
    static constexpr int kMaxY = 25;        // harmonics of l <= 4
    static constexpr int kBs = ONIKA_CU_MAX_THREADS_PER_BLOCK;
    static constexpr int kMaxLayers = 16;  // layers of a radial group

    // ------------------------------------------------------------------ flattened model (offsets into D / I)

    struct DevLayer { int nin = 0, nout = 0, act = -1; double cst = 1.0, ln_eps = 0.0; int64_t w = -1, wt = -1, b = -1, lng = -1, lnb = -1; };
    struct DevRadialGroup { int col = 0, ncol = 0, tanh_sq = 0, pair = 0, src_w = 0, tgt_w = 0; int64_t src = -1, tgt = -1; int l0 = 0, nl = 0; };
    struct DevRadialBasis
    {
      int basis = 0, nbasis = 0, cut_p = 6, transform = 0, apply_cutoff = 1;
      double prefactor = 1.0, gcoeff = 0.0, cut_rmax = 0.0, tq = 0, tp = 0, ta = 0, talpha = 0;
      int64_t bw = -1, radii = -1;
    };
    struct DevLinearPath { int mi = 0, mo = 0, d = 0, in_off = 0, out_off = 0; int64_t w = -1, wt = -1; };   // w [n_w][mi][mo], wt [n_w][mo][mi]
    struct DevBias { int mul = 0, out_off = 0; int64_t b = -1; };
    struct DevConvInstruction { int C = 0, in_off = 0, out_off = 0, sh_off = 0, w_off = 0, nnz = 0; int64_t cg = -1, val = -1; };   // cg: I [nnz][3] mo m1 m2
    struct DevSymBlock { int L = 0, corr = 0, n_mono = 0, K = 0, out_off = 0, nu = 0; int64_t mono = -1, uM = -1, umono = -1, uK = -1, uval = -1, w = -1; };
    struct DevGate { int in_off = 0, out_off = 0, mul = 0, d = 0, go = 0; };

    struct DevOp
    {
      int kind = -1, out = -1, nin = 0;
      int in[8] = { -1, -1, -1, -1, -1, -1, -1, -1 };
      int wout = 0, win = 0, local = 0;
      // embed
      int64_t table = -1;
      // linear
      int p0 = 0, np = 0, b0 = 0, nb = 0, elem = 0;
      // radial
      DevRadialBasis rb; int g0 = 0, ng = 0;
      // conv
      int i0 = 0, ni = 0;
      // symcon
      int s0 = 0, ns = 0, agnostic = 0, C = 0;
      // act, gate
      int fn = 0; double cst = 1.0;
      int n_scalars = 0, act_s = 0, act_g = 0, sc_off = 0, gt0 = 0, ngt = 0; double cst_s = 1.0, cst_g = 1.0;
      // edge_sum, node_div
      int col = 0; double a = 1.0, b = 0.0;
      // zbl
      double zc[4] = { 0, 0, 0, 0 }; int64_t zradii = -1, zZ = -1; double a_exp = 0.23, a_pref = 0.8854; int zp = 6;
      // energy
      int64_t e0 = -1; double scale = 1.0, shift = 0.0; int n_scaled = 0;
    };

    struct DevView
    {
      const double* D = nullptr;
      const int* I = nullptr;
      const DevLayer* layers = nullptr;
      const DevRadialGroup* groups = nullptr;
      const DevLinearPath* paths = nullptr;
      const DevBias* biases = nullptr;
      const DevConvInstruction* ins = nullptr;
      const DevSymBlock* syms = nullptr;
      const DevGate* gates = nullptr;
      int lmax = 0, nY = 0;
    };

    // why the model cannot run on the device (empty: it can)
    static inline std::string mace_gpu_unsupported( const MaceProgram& P )
    {
      if( P.sh_lmax > 4 ) return "harmonics beyond l = 4";
      for(const auto& op : P.ops)
      {
        if( op.kind == MACE_EDGE_MLP ) return "edge_mlp op";
        if( op.kind == MACE_RADIAL ) for(const auto& G : op.groups) if( G.layers.size() > size_t(kMaxLayers) ) return "radial MLP deeper than 16 layers";
      }
      return std::string();
    }

    struct DevModel
    {
      CudaMMVector<double> D;
      CudaMMVector<int> I;
      CudaMMVector<DevLayer> layers;
      CudaMMVector<DevRadialGroup> groups;
      CudaMMVector<DevLinearPath> paths;
      CudaMMVector<DevBias> biases;
      CudaMMVector<DevConvInstruction> ins;
      CudaMMVector<DevSymBlock> syms;
      CudaMMVector<DevGate> gates;
      std::vector<DevOp> ops;
      DevView v;
      size_t radial_scratch = 0;    // doubles per radial tile (largest radial op)
      // radial outputs whose gradient overwrites the values in place: every column is read in the backward pass by one
      // conv instruction only (which reads it before writing its gradient), or by edge_sum ops in the forward pass only
      std::vector<int> grad_in_place;                     // per value: 1 if so
      std::vector< CudaMMVector<int> > zero_cols;         // per value: columns not owned by a conv, zeroed before the backward
      // bond chunking: a radial output can be recomputed by chunks for each of its consumers (conv, edge_sum) when it is
      // in place and every radial group feeds one consumer at most. Per op: groups to compute, gradient columns to zero
      std::vector<int> chunkable;                                  // per value
      std::vector< CudaMMVector<int> > chunk_groups, chunk_zero;   // per op (consumers of a chunkable value)

      void plan_in_place( const MaceProgram& P )
      {
        const size_t nv = P.values.size();
        grad_in_place.assign( nv, 0 );
        zero_cols.clear(); zero_cols.resize( nv );
        for(const auto& rop : P.ops)
        {
          if( rop.kind != MACE_RADIAL ) continue;
          const int rv = rop.out, w = P.values[rv].width;
          std::vector<int> owner( w, 0 );
          bool ok = true;
          for(const auto& op : P.ops)
          {
            for(size_t k=0;k<op.in.size();k++)
            {
              if( op.in[k] != rv ) continue;
              if( op.kind == MACE_CONV && k == 2 )
              {
                for(const auto& I : op.ins)
                  for(int c=0;c<op.ir_in.mul[I.in_block];c++)
                  {
                    const int col = I.w_off + c;
                    if( col < 0 || col >= w || owner[col] != 0 ) ok = false; else owner[col] = 1;
                  }
              }
              else if( op.kind != MACE_EDGE_SUM || k != 0 ) ok = false;
            }
          }
          for(const auto& op : P.ops) if( op.kind == MACE_EDGE_SUM && op.in[0] == rv && ( op.col < 0 || op.col >= w || owner[op.col] == 1 ) ) ok = false;
          if( !ok ) continue;
          grad_in_place[rv] = 1;
          std::vector<int> zc;
          for(int c=0;c<w;c++) if( owner[c] == 0 ) zc.push_back( c );
          zero_cols[rv].assign( zc.begin(), zc.end() );
        }
      }

      void plan_chunks( const MaceProgram& P )
      {
        const MaceChunkPlan C = mace_chunk_plan( P );
        chunkable = C.chunkable;
        for(size_t k=0;k<chunkable.size();k++) if( !grad_in_place[k] ) chunkable[k] = 0;
        chunk_groups.clear(); chunk_groups.resize( P.ops.size() );
        chunk_zero.clear(); chunk_zero.resize( P.ops.size() );
        for(size_t o=0;o<P.ops.size();o++)
        {
          chunk_groups[o].assign( C.groups[o].begin(), C.groups[o].end() );
          chunk_zero[o].assign( C.zero[o].begin(), C.zero[o].end() );
        }
      }

      void build( const MaceProgram& P )
      {
        std::vector<double> d; std::vector<int> ii;
        std::vector<DevLayer> vl; std::vector<DevRadialGroup> vg; std::vector<DevLinearPath> vp; std::vector<DevBias> vb; std::vector<DevConvInstruction> vi; std::vector<DevSymBlock> vs; std::vector<DevGate> vgt;
        auto putd = [&](const std::vector<double>& x) -> int64_t { const int64_t o = int64_t( d.size() ); d.insert( d.end(), x.begin(), x.end() ); return x.empty() ? -1 : o; };
        auto puti = [&](const std::vector<int>& x) -> int64_t { const int64_t o = int64_t( ii.size() ); ii.insert( ii.end(), x.begin(), x.end() ); return o; };
        auto dense = [&](const MaceDense& L) -> DevLayer
        {
          DevLayer o; o.nin = L.nin; o.nout = L.nout; o.act = L.act; o.cst = L.cst; o.ln_eps = L.ln_eps;
          o.w = putd( L.w ); o.wt = putd( L.wt ); o.b = putd( L.b ); o.lng = putd( L.lng ); o.lnb = putd( L.lnb );
          return o;
        };
        radial_scratch = 0;
        ops.clear();
        for(const auto& op : P.ops)
        {
          DevOp o;
          o.kind = op.kind; o.out = op.out; o.nin = int( op.in.size() );
          for(int k=0;k<o.nin && k<8;k++) o.in[k] = op.in[k];
          o.wout = P.values[op.out].width; o.win = op.in.empty() ? 0 : P.values[op.in[0]].width; o.local = P.values[op.out].local;
          switch( op.kind )
          {
            case MACE_EMBED: o.table = putd( op.table ); break;
            case MACE_LINEAR: case MACE_ELEM_LINEAR:
            {
              o.elem = op.kind == MACE_ELEM_LINEAR;
              o.p0 = int( vp.size() ); o.np = int( op.path_in.size() );
              for(size_t p=0;p<op.path_in.size();p++)
              {
                const int bi = op.path_in[p], bo = op.path_out[p];
                DevLinearPath q; q.mi = op.ir_in.mul[bi]; q.mo = op.ir_out.mul[bo]; q.d = 2 * op.ir_in.l[bi] + 1; q.in_off = op.ir_in.off[bi]; q.out_off = op.ir_out.off[bo];
                q.w = putd( op.pw[p] );
                std::vector<double> t( op.pw[p].size() );
                const size_t nw = op.pw[p].size() / ( size_t(q.mi) * q.mo );
                for(size_t e=0;e<nw;e++) for(int a=0;a<q.mi;a++) for(int c=0;c<q.mo;c++) t[ e * q.mi * q.mo + size_t(c) * q.mi + a ] = op.pw[p][ e * q.mi * q.mo + size_t(a) * q.mo + c ];
                q.wt = putd( t );
                vp.push_back( q );
              }
              o.b0 = int( vb.size() ); o.nb = int( op.bias_block.size() );
              for(size_t k=0;k<op.bias_block.size();k++) { DevBias q; q.mul = op.ir_out.mul[op.bias_block[k]]; q.out_off = op.ir_out.off[op.bias_block[k]]; q.b = putd( op.bias[k] ); vb.push_back( q ); }
            } break;
            case MACE_RADIAL:
            {
              const auto& rb = op.rb;
              o.rb.basis = rb.basis; o.rb.nbasis = rb.nbasis; o.rb.cut_p = rb.cut_p; o.rb.transform = rb.transform; o.rb.apply_cutoff = rb.apply_cutoff;
              o.rb.prefactor = rb.prefactor; o.rb.gcoeff = rb.gcoeff; o.rb.cut_rmax = rb.cut_rmax; o.rb.tq = rb.tq; o.rb.tp = rb.tp; o.rb.ta = rb.ta; o.rb.talpha = rb.talpha;
              o.rb.bw = putd( rb.bw ); o.rb.radii = putd( rb.radii );
              o.g0 = int( vg.size() ); o.ng = int( op.groups.size() );
              size_t sc = size_t(kTB) * ( 2 * rb.nbasis + 3 );
              for(const auto& G : op.groups)
              {
                DevRadialGroup g; g.col = G.col; g.ncol = G.ncol; g.tanh_sq = G.tanh_sq; g.pair = G.pair; g.src_w = G.src_w; g.tgt_w = G.tgt_w;
                g.src = putd( G.src ); g.tgt = putd( G.tgt ); g.l0 = int( vl.size() ); g.nl = int( G.layers.size() );
                for(const auto& L : G.layers) vl.push_back( dense( L ) );
                vg.push_back( g );
                // per group: layer inputs, pre-activations and normalized values of the hidden layers, inverse deviations
                size_t s = 0; int wi = rb.nbasis + ( G.pair ? G.src_w + G.tgt_w : 0 );
                for(size_t l=0;l<G.layers.size();l++)
                {
                  const auto& L = G.layers[l];
                  const bool last = l + 1 == G.layers.size();
                  s += size_t(kTB) * wi;
                  if( !last || L.act >= 0 || !L.lng.empty() ) s += size_t(kTB) * ( 2 * L.nout + 1 );
                  wi = L.nout;
                }
                sc = std::max( sc, size_t(kTB) * ( 2 * rb.nbasis + 3 ) + s + size_t(kTB) * wi );   // + hidden output of the last hidden layer
              }
              radial_scratch = std::max( radial_scratch, sc );
            } break;
            case MACE_ZBL:
              for(int k=0;k<4;k++) o.zc[k] = op.zc[k];
              o.zradii = putd( op.zradii ); o.zZ = putd( op.zZ ); o.a_exp = op.a_exp; o.a_pref = op.a_pref; o.zp = op.zp;
              break;
            case MACE_CONV:
              o.i0 = int( vi.size() ); o.ni = int( op.ins.size() );
              for(const auto& I : op.ins)
              {
                DevConvInstruction q; q.C = op.ir_in.mul[I.in_block]; q.in_off = op.ir_in.off[I.in_block]; q.out_off = op.ir_out.off[I.out_block];
                q.sh_off = I.sh_off; q.w_off = I.w_off; q.nnz = int( I.val.size() );
                std::vector<int> cg( 3 * I.val.size() );
                for(size_t k=0;k<I.val.size();k++) { cg[3*k] = I.mo[k]; cg[3*k+1] = I.m1[k]; cg[3*k+2] = I.m2[k]; }
                q.cg = puti( cg ); q.val = putd( I.val );
                vi.push_back( q );
              }
              break;
            case MACE_EDGE_SUM: o.col = op.col; break;
            case MACE_NODE_DIV: o.a = op.a; o.b = op.b; break;
            case MACE_ACT: o.fn = op.fn; o.cst = op.cst; break;
            case MACE_GATE:
              o.n_scalars = op.n_scalars; o.act_s = op.act_s; o.act_g = op.act_g; o.cst_s = op.cst_s; o.cst_g = op.cst_g; o.sc_off = op.ir_out.off[0];
              o.gt0 = int( vgt.size() ); o.ngt = int( op.gated.size() / 3 );
              for(size_t g=0;g<op.gated.size()/3;g++)
              {
                const int bi = op.gated[3*g], bo = op.gated[3*g+1];
                DevGate q; q.in_off = op.ir_in.off[bi]; q.out_off = op.ir_out.off[bo]; q.mul = op.ir_in.mul[bi]; q.d = 2 * op.ir_in.l[bi] + 1; q.go = op.gated[3*g+2];
                vgt.push_back( q );
              }
              break;
            case MACE_SYMCON:
              o.s0 = int( vs.size() ); o.ns = int( op.sym.size() ); o.agnostic = op.agnostic; o.C = op.C;
              for(size_t b=0;b<op.sym.size();b++)
              {
                const auto& B = op.sym[b];
                DevSymBlock q; q.L = B.L; q.corr = B.corr; q.n_mono = B.n_mono; q.K = B.K; q.out_off = op.ir_out.off[b]; q.nu = int( B.uval.size() );
                q.mono = puti( B.mono ); q.uM = puti( B.u_M ); q.umono = puti( B.u_mono ); q.uK = puti( B.u_K ); q.uval = putd( B.uval ); q.w = putd( B.w );
                vs.push_back( q );
              }
              break;
            case MACE_ENERGY: o.e0 = putd( op.e0 ); o.scale = op.scale; o.shift = op.shift; o.n_scaled = op.n_scaled; break;
            default: break;
          }
          ops.push_back( o );
        }
        if( d.empty() ) d.push_back( 0.0 );
        if( ii.empty() ) ii.push_back( 0 );
        D.assign( d.begin(), d.end() ); I.assign( ii.begin(), ii.end() );
        auto keep = [](auto& dst, const auto& src) { using T = typename std::decay_t<decltype(src)>::value_type; dst.assign( src.begin(), src.end() ); if( dst.empty() ) dst.resize( 1, T{} ); };
        keep( layers, vl ); keep( groups, vg ); keep( paths, vp ); keep( biases, vb ); keep( ins, vi ); keep( syms, vs ); keep( gates, vgt );
        plan_in_place( P );
        plan_chunks( P );
        v.D = D.data(); v.I = I.data(); v.layers = layers.data(); v.groups = groups.data(); v.paths = paths.data(); v.biases = biases.data();
        v.ins = ins.data(); v.syms = syms.data(); v.gates = gates.data();
        v.lmax = P.sh_lmax; v.nY = P.nY();
      }
    };

    // ------------------------------------------------------------------ scalar functions (device)

    ONIKA_HOST_DEVICE_FUNC inline double d_act(int fn, double x)
    {
      switch( fn )
      {
        case MACE_ACT_SILU: return x / ( 1.0 + exp(-x) );
        case MACE_ACT_TANH: return tanh(x);
        case MACE_ACT_ABS: return fabs(x);
        case MACE_ACT_SIGMOID: return 1.0 / ( 1.0 + exp(-x) );
        default: return x;
      }
    }
    ONIKA_HOST_DEVICE_FUNC inline double d_dact(int fn, double x)
    {
      switch( fn )
      {
        case MACE_ACT_SILU: { const double s = 1.0 / ( 1.0 + exp(-x) ); return s * ( 1.0 + x * ( 1.0 - s ) ); }
        case MACE_ACT_TANH: { const double t = tanh(x); return 1.0 - t * t; }
        case MACE_ACT_ABS: return x > 0 ? 1.0 : ( x < 0 ? -1.0 : 0.0 );
        case MACE_ACT_SIGMOID: { const double s = 1.0 / ( 1.0 + exp(-x) ); return s * ( 1.0 - s ); }
        default: return 1.0;
      }
    }
    ONIKA_HOST_DEVICE_FUNC inline void d_cutoff(double r, double rmax, int p, double& f, double& df)
    {
      if( r >= rmax ) { f = 0.0; df = 0.0; return; }
      const double u = r / rmax;
      const double up = pow( u, double(p) );
      const double c1 = 0.5 * ( p + 1.0 ) * ( p + 2.0 ), c2 = p * ( p + 2.0 ), c3 = 0.5 * p * ( p + 1.0 );
      f = 1.0 - c1 * up + c2 * up * u - c3 * up * u * u;
      df = 0.5 * p * ( p + 1.0 ) * ( p + 2.0 ) * ( - up / u + 2.0 * up - up * u ) / rmax;
    }
    // mace_radial_basis of mace_driver.h
    ONIKA_HOST_DEVICE_FUNC inline void d_basis(const DevRadialBasis& rb, const double* D, double r, int ts, int tr, double* b, double* db, double& cut, double& dcut)
    {
      d_cutoff( r, rb.cut_rmax, rb.cut_p, cut, dcut );
      double x = r, dx = 1.0;
      if( rb.transform == 1 )
      {
        const double r0 = 0.5 * ( D[rb.radii+ts] + D[rb.radii+tr] );
        const double u = r / r0;
        const double uq = pow( u, rb.tq ), uqp = pow( u, rb.tq - rb.tp );
        const double den = 1.0 + uqp;
        const double g = rb.ta * uq / den;
        const double dg = rb.ta * ( rb.tq * uq / u * den - uq * ( rb.tq - rb.tp ) * uqp / u ) / ( den * den );
        x = 1.0 / ( 1.0 + g );
        dx = - dg / ( ( 1.0 + g ) * ( 1.0 + g ) ) / r0;
      }
      else if( rb.transform == 2 )
      {
        const double r0 = D[rb.radii+ts] + D[rb.radii+tr];
        const double p0 = 0.75 * r0, p1 = ( 4.0 / 3.0 ) * r0, m = 0.5 * ( p0 + p1 );
        const double al = rb.talpha / ( p1 - p0 );
        const double t = tanh( al * ( r - m ) );
        x = p0 + ( r - p0 ) * 0.5 * ( 1.0 + t );
        dx = 0.5 * ( 1.0 + t ) + ( r - p0 ) * 0.5 * al * ( 1.0 - t * t );
      }
      const int n = rb.nbasis;
      if( rb.basis == 0 )
      {
        for(int k=0;k<n;k++)
        {
          const double w = D[rb.bw+k], s = sin( w * x ), c = cos( w * x );
          b[k] = rb.prefactor * s / x;
          if( db ) db[k] = rb.prefactor * ( w * c * x - s ) / ( x * x ) * dx;
        }
      }
      else if( rb.basis == 1 )
      {
        for(int k=0;k<n;k++)
        {
          const double dd = x - D[rb.bw+k], e = exp( rb.gcoeff * dd * dd );
          b[k] = e;
          if( db ) db[k] = 2.0 * rb.gcoeff * dd * e * dx;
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
    // mace_zbl_edge of mace_driver.h
    ONIKA_HOST_DEVICE_FUNC inline double d_zbl(const DevOp& op, const double* D, double r, int ts, int tr, double& dv)
    {
      const double Zu = D[op.zZ+ts], Zv = D[op.zZ+tr];
      const double aa = op.a_pref * 0.529 / ( pow( Zu, op.a_exp ) + pow( Zv, op.a_exp ) );
      const double ra = r / aa;
      const double bk[4] = { 3.2, 0.9423, 0.4028, 0.2016 };
      double phi = 0.0, dphi = 0.0;
      for(int k=0;k<4;k++) { const double e = op.zc[k] * exp( - bk[k] * ra ); phi += e; dphi -= bk[k] * e / aa; }
      const double pre = 14.3996 * Zu * Zv;
      const double v = pre / r * phi, dvr = pre * ( dphi / r - phi / ( r * r ) );
      double cut, dcut;
      d_cutoff( r, D[op.zradii+ts] + D[op.zradii+tr], op.zp, cut, dcut );
      dv = 0.5 * ( dvr * cut + v * dcut );
      return 0.5 * v * cut;
    }

#   define MG_TID  const int Bs = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX
#   define MG_SYNC() ONIKA_CU_BLOCK_SYNC()

    // graph of one call (device addressable)
    struct DevGraph
    {
      int n_nodes = 0, n_central = 0;
      const int* type = nullptr;
      const int* central_atoms = nullptr;
      const int64_t* offset = nullptr;
      const int* nbh = nullptr;
      const double* rij = nullptr;
      const int* rcv = nullptr;
      const int64_t* soff = nullptr;
      const int64_t* sbond = nullptr;
    };

    // ------------------------------------------------------------------ setup kernels

    struct ZeroFunctor { double* p; ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const { p[x] = 0.0; } };
    struct ZeroIntFunctor { int* p; ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const { p[x] = 0; } };

    // bond length and harmonics of the edge vector -r_ij
    struct EdgeGeometryFunctor
    {
      DevView v; const double* rij; double* r; double* Y;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t e ) const
      {
        const double* d = rij + 3 * e;
        const double rr = sqrt( d[0]*d[0] + d[1]*d[1] + d[2]*d[2] );
        r[e] = rr;
        sph::eval<double>( v.lmax, -d[0] / rr, -d[1] / rr, -d[2] / rr, Y + e * v.nY );
      }
    };

    // receivers of the bonds, sender counts
    struct ReceiverCountFunctor
    {
      const int* central_atoms; const int64_t* offset; const int* nbh; int* rcv; int* scnt;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int i = central_atoms[q];
        for(int64_t e=offset[i];e<offset[i+1];e++) { rcv[e] = i; ONIKA_CU_ATOMIC_ADD( scnt[ nbh[e] ], 1 ); }
      }
    };
    struct CentralMarkFunctor { const int* central_atoms; int* qcnt; ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const { qcnt[ central_atoms[q] ] = 1; } };
    struct ReceiverMapFunctor { const int* central_atoms; const int64_t* qoff; int* qmap; ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const { const int i = central_atoms[q]; qmap[ qoff[i] ] = i; } };   // central nodes in node order
    struct CountToOffsetFunctor { const int* scnt; int64_t* soff; ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t j ) const { soff[j+1] = scnt[j]; if( j == 0 ) soff[0] = 0; } };
    struct SenderFillFunctor
    {
      const int* nbh; const int64_t* soff; int* cur; int64_t* sbond;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t e ) const
      {
        const int j = nbh[e];
        const int k = ONIKA_CU_ATOMIC_ADD( cur[j], 1 );
        sbond[ soff[j] + k ] = int64_t(e);
      }
    };
    // bonds of each sender in ascending order (the host order of mace_driver.h)
    struct SenderSortFunctor
    {
      const int64_t* soff; int64_t* sbond;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t j ) const
      {
        const int64_t a = soff[j], b = soff[j+1];
        for(int64_t k=a+1;k<b;k++) { const int64_t x = sbond[k]; int64_t m = k - 1; while( m >= a && sbond[m] > x ) { sbond[m+1] = sbond[m]; --m; } sbond[m+1] = x; }
      }
    };

    // ------------------------------------------------------------------ forward kernels

    // rows of a node op: every model atom (local value: flat index, atoms outside the model skipped) or the central atoms
    ONIKA_HOST_DEVICE_FUNC inline int row_of(const DevGraph& g, bool local, size_t q) { return local ? ( g.type[q] >= 0 ? int(q) : -1 ) : g.central_atoms[q]; }

    struct EmbeddingFunctor
    {
      DevView v; DevOp op; DevGraph g; double* y;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const
      {
        const size_t q = x / op.wout; const int k = int( x % op.wout );
        const int i = row_of( g, op.local, q ); if( i < 0 ) return;
        y[ size_t(i) * op.wout + k ] = v.D[ op.table + size_t( g.type[i] ) * op.wout + k ];
      }
    };

    struct LinearFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* x; double* y;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        MG_TID;
        const int i = row_of( g, op.local, q ); if( i < 0 ) return;
        const int e = op.elem ? g.type[i] : 0;
        const double* xi = x + size_t(i) * op.win;
        double* yi = y + size_t(i) * op.wout;
        for(int k=tid;k<op.wout;k+=Bs) yi[k] = 0.0;
        MG_SYNC();
        for(int p=0;p<op.np;p++)
        {
          const DevLinearPath P = v.paths[op.p0+p];
          const double* W = v.D + P.w + size_t(e) * P.mi * P.mo;
          for(int idx=tid;idx<P.d*P.mo;idx+=Bs)
          {
            const int m = idx / P.mo, c = idx % P.mo;
            const double* xm = xi + P.in_off + m * P.mi;
            double s = 0.0;
            for(int a=0;a<P.mi;a++) s += xm[a] * W[ size_t(a) * P.mo + c ];
            yi[ P.out_off + idx ] += s;
          }
        }
        for(int k=0;k<op.nb;k++)
        {
          const DevBias B = v.biases[op.b0+k];
          for(int c=tid;c<B.mul;c+=Bs) yi[ B.out_off + c ] += v.D[ B.b + c ];
        }
      }
    };

    // radial MLP on a tile of kTB bonds (mace_radial_tile of mace_driver.h): threads over the outputs of each layer,
    // the weight of one output read once for all bonds of the tile. Forward (gR null): R written. Backward: gr += dE/dr,
    // gR overwritten by the gradient of the last linear outputs.
    struct RadialMlpFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* r; double* R; double* gR; double* gr; double* scratch; size_t ks;
      size_t ebeg, eend, t0, rb;            // bonds [ebeg,eend) by tiles from ebeg; R and gR rows are e - rb
      const int* gsel; int ngsel;           // groups computed (all when gsel is null)
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t tq ) const
      {
        MG_TID;
        const size_t t = t0 + tq;
        const size_t e0 = ebeg + t * kTB;
        const int B = int( ( eend - e0 ) < size_t(kTB) ? ( eend - e0 ) : size_t(kTB) );
        const size_t r0 = e0 - rb;          // R / gR row of the tile's first bond
        const bool bwd = gR != nullptr;
        const int nb = op.rb.nbasis;
        const size_t ldR = size_t( op.wout );
        double* bs = scratch + tq * ks; double* dbs = bs + kTB * nb; double* cut = dbs + kTB * nb; double* dcut = cut + kTB; double* grr = dcut + kTB;
        double* ws = grr + kTB;
        ONIKA_CU_BLOCK_SHARED double red[kTB][kBs];
        for(int b=tid;b<B;b+=Bs)
        {
          const size_t e = e0 + b;
          const int ts = g.type[ g.nbh[e] ], tr = g.type[ g.rcv[e] ];
          d_basis( op.rb, v.D, r[e], ts, tr, bs + b * nb, bwd ? dbs + b * nb : nullptr, cut[b], dcut[b] );
          if( op.rb.apply_cutoff )
            for(int k=0;k<nb;k++) { if( bwd ) dbs[ b * nb + k ] = dbs[ b * nb + k ] * cut[b] + bs[ b * nb + k ] * dcut[b]; bs[ b * nb + k ] *= cut[b]; }
          grr[b] = 0.0;
        }
        MG_SYNC();
        const int ngr = gsel ? ngsel : op.ng;
        for(int gq=0;gq<ngr;gq++)
        {
          const int gi = gsel ? gsel[gq] : gq;
          const DevRadialGroup G = v.groups[op.g0+gi];
          const int nl = G.nl;
          const DevLayer LL = v.layers[G.l0+nl-1];
          const bool post_last = LL.act >= 0 || LL.lng >= 0 || G.tanh_sq || !op.rb.apply_cutoff;
          const int w0 = nb + ( G.pair ? G.src_w + G.tgt_w : 0 );
          // workspace: X[l] (input of layer l), then pre / nh / is of layer l when kept
          double* X0 = ws;
          for(int idx=tid;idx<B*w0;idx+=Bs)
          {
            const int b = idx / w0, k = idx % w0;
            const size_t e = e0 + b;
            double val;
            if( k < nb ) val = bs[ b * nb + k ];
            else if( k < nb + G.src_w ) val = v.D[ G.src + size_t( g.type[ g.nbh[e] ] ) * G.src_w + ( k - nb ) ];
            else val = v.D[ G.tgt + size_t( g.type[ g.rcv[e] ] ) * G.tgt_w + ( k - nb - G.src_w ) ];
            X0[idx] = val;
          }
          MG_SYNC();
          // forward through the hidden layers (and the last one into R in the forward pass)
          double* Xl = X0;
          double* p = X0 + kTB * w0;
          double* Xs[kMaxLayers]; double* Ps[kMaxLayers]; double* Ns[kMaxLayers]; double* Is[kMaxLayers];
          for(int l=0;l<kMaxLayers;l++) { Xs[l] = nullptr; Ps[l] = nullptr; Ns[l] = nullptr; Is[l] = nullptr; }
          for(int l=0;l<nl;l++)
          {
            const DevLayer L = v.layers[G.l0+l];
            const bool last = l == nl - 1;
            Xs[l] = Xl;
            if( last && !bwd )
            {
              // last layer straight into R, post-processing per output
              for(int o=tid;o<L.nout;o+=Bs)
              {
                double acc[kTB];
                for(int b=0;b<kTB;b++) acc[b] = L.b >= 0 ? v.D[L.b+o] : 0.0;
                for(int ii=0;ii<L.nin;ii++) { const double w = v.D[ L.w + size_t(ii) * L.nout + o ]; for(int b=0;b<B;b++) acc[b] += Xl[ b * L.nin + ii ] * w; }
                for(int b=0;b<B;b++)
                {
                  double val = acc[b];
                  if( L.lng < 0 && L.act >= 0 ) val = L.cst * d_act( L.act, val );
                  R[ ( r0 + b ) * ldR + G.col + o ] = val;
                }
              }
              MG_SYNC();
              if( L.lng >= 0 )
              {
                // layer norm of the last layer (rare): per bond, then the activation
                for(int b=tid;b<B;b+=Bs)
                {
                  double* y = R + ( r0 + b ) * ldR + G.col;
                  double mean = 0.0, var = 0.0;
                  for(int o=0;o<L.nout;o++) mean += y[o];
                  mean /= L.nout;
                  for(int o=0;o<L.nout;o++) var += ( y[o] - mean ) * ( y[o] - mean );
                  var /= L.nout;
                  const double s = 1.0 / sqrt( var + L.ln_eps );
                  for(int o=0;o<L.nout;o++) { double val = ( y[o] - mean ) * s * v.D[L.lng+o] + v.D[L.lnb+o]; if( L.act >= 0 ) val = L.cst * d_act( L.act, val ); y[o] = val; }
                }
                MG_SYNC();
              }
              if( G.tanh_sq || !op.rb.apply_cutoff )
              {
                for(int idx=tid;idx<B*L.nout;idx+=Bs)
                {
                  const int b = idx / L.nout, o = idx % L.nout;
                  double& y = R[ ( r0 + b ) * ldR + G.col + o ];
                  double val = y;
                  if( G.tanh_sq ) val = tanh( val * val );
                  if( !op.rb.apply_cutoff ) val *= cut[b];
                  y = val;
                }
                MG_SYNC();
              }
              break;
            }
            if( last && !post_last ) break;    // backward: the last layer is linear, its outputs are not needed
            const bool keep = !last || L.act >= 0 || L.lng >= 0;
            double* Y = p; p += kTB * L.nout;   // output = input of the next layer
            if( keep ) { Ps[l] = p; p += kTB * L.nout; Ns[l] = p; p += kTB * L.nout; Is[l] = p; p += kTB; }
            for(int o=tid;o<L.nout;o+=Bs)
            {
              double acc[kTB];
              for(int b=0;b<kTB;b++) acc[b] = L.b >= 0 ? v.D[L.b+o] : 0.0;
              for(int ii=0;ii<L.nin;ii++) { const double w = v.D[ L.w + size_t(ii) * L.nout + o ]; for(int b=0;b<B;b++) acc[b] += Xl[ b * L.nin + ii ] * w; }
              for(int b=0;b<B;b++) Y[ b * L.nout + o ] = acc[b];
            }
            MG_SYNC();
            if( L.lng >= 0 )
            {
              for(int b=tid;b<B;b+=Bs)
              {
                double* y = Y + b * L.nout;
                double mean = 0.0, var = 0.0;
                for(int o=0;o<L.nout;o++) mean += y[o];
                mean /= L.nout;
                for(int o=0;o<L.nout;o++) var += ( y[o] - mean ) * ( y[o] - mean );
                var /= L.nout;
                const double s = 1.0 / sqrt( var + L.ln_eps );
                if( keep ) Is[l][b] = s;
                for(int o=0;o<L.nout;o++) { const double nv = ( y[o] - mean ) * s; if( keep ) Ns[l][ b * L.nout + o ] = nv; y[o] = nv * v.D[L.lng+o] + v.D[L.lnb+o]; }
              }
              MG_SYNC();
            }
            if( L.act >= 0 )
            {
              for(int idx=tid;idx<B*L.nout;idx+=Bs) { if( keep ) Ps[l][idx] = Y[idx]; Y[idx] = L.cst * d_act( L.act, Y[idx] ); }
              MG_SYNC();
            }
            Xl = Y;
          }
          if( !bwd ) continue;

          // gradient of the last layer outputs, in place in gR; a cutoff applied after the MLP adds to dE/dr
          if( post_last )
          {
            for(int b=0;b<B;b++)
            {
              double part = 0.0;
              for(int o=tid;o<LL.nout;o+=Bs)
              {
                double& gg = gR[ ( r0 + b ) * ldR + G.col + o ];
                double z = Xl[ b * LL.nout + o ], dv = 1.0;
                if( G.tanh_sq ) { const double tt = tanh( z * z ); dv = ( 1.0 - tt * tt ) * 2.0 * z; z = tt; }
                if( !op.rb.apply_cutoff ) { part += gg * z; dv *= cut[b]; }
                gg *= dv;
              }
              red[b][tid] = part;
            }
            MG_SYNC();
            if( !op.rb.apply_cutoff ) for(int b=tid;b<B;b+=Bs) { double sum = 0.0; for(int k=0;k<Bs;k++) sum += red[b][k]; grr[b] += sum * dcut[b]; }
            MG_SYNC();
          }
          // back through the layers; the gradient of layer l's input overwrites X[l], which is no longer read
          for(int l=nl-1;l>=0;l--)
          {
            const DevLayer L = v.layers[G.l0+l];
            const bool last = l == nl - 1;
            const bool keep = !last || L.act >= 0 || L.lng >= 0;
            double* gsrc = last ? gR + r0 * ldR + G.col : Xs[l+1];
            const size_t lds = last ? ldR : size_t( L.nout );
            if( keep )
            {
              for(int b=tid;b<B;b+=Bs)
              {
                double* gg = gsrc + b * lds;
                if( L.act >= 0 ) for(int o=0;o<L.nout;o++) gg[o] *= L.cst * d_dact( L.act, Ps[l][ b * L.nout + o ] );
                if( L.lng >= 0 )
                {
                  const double* nv = Ns[l] + b * L.nout;
                  double m1 = 0.0, m2 = 0.0;
                  for(int o=0;o<L.nout;o++) { gg[o] *= v.D[L.lng+o]; m1 += gg[o]; m2 += gg[o] * nv[o]; }
                  m1 /= L.nout; m2 /= L.nout;
                  for(int o=0;o<L.nout;o++) gg[o] = Is[l][b] * ( gg[o] - m1 - nv[o] * m2 );
                }
              }
              MG_SYNC();
            }
            const int nin = l == 0 ? nb : L.nin;   // only the basis part of the first input depends on r
            const int ldx = l == 0 ? w0 : L.nin;
            double* gx = Xs[l];
            for(int ii=tid;ii<nin;ii+=Bs)
            {
              double acc[kTB];
              for(int b=0;b<kTB;b++) acc[b] = 0.0;
              for(int o=0;o<L.nout;o++)
              {
                const double w = v.D[ L.wt + size_t(o) * L.nin + ii ];
                for(int b=0;b<B;b++) acc[b] += gsrc[ b * lds + o ] * w;
              }
              for(int b=0;b<B;b++) gx[ b * ldx + ii ] = acc[b];
            }
            MG_SYNC();
          }
          for(int b=tid;b<B;b+=Bs)
          {
            double sum = 0.0;
            for(int k=0;k<nb;k++) sum += Xs[0][ b * w0 + k ] * dbs[ b * nb + k ];
            grr[b] += sum;
          }
          MG_SYNC();
        }
        if( bwd ) for(int b=tid;b<B;b+=Bs) gr[ e0 + b ] += grr[b];
      }
    };

    // radial tables (mace_spline.h) on the device
    struct DevSpline
    {
      const double* coef = nullptr; const int* tab_of = nullptr;
      const int64_t* seg_start = nullptr; const int* seg_n = nullptr; const double* seg_inv_h = nullptr;   // [kSeg(+1)]
      int n_el = 0, ncol = 0;
      double seg_len = 0.0, inv_seg_len = 0.0;
      int64_t n_int = 0;
    };

    // splined radial op on bonds eb + q: thread per column. Forward: R rows e - rb. Backward: gr[e] += sum_c gR dR/dr
    struct RadialSplineFunctor
    {
      DevView v; DevOp op; DevGraph g; DevSpline s; const double* r; double* R; const double* gR; double* gr; size_t eb, rb; const int* gsel; int ngsel;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        MG_TID;
        ONIKA_CU_BLOCK_SHARED double red[kBs];
        const size_t e = eb + q;
        const int tab = s.tab_of[ g.type[ g.nbh[e] ] * s.n_el + g.type[ g.rcv[e] ] ];
        int sg = int( r[e] * s.inv_seg_len );
        if( sg < 0 ) sg = 0;
        if( sg >= MaceSplineTable::kSeg ) sg = MaceSplineTable::kSeg - 1;
        const double ih = s.seg_inv_h[sg];
        const double u = ( r[e] - sg * s.seg_len ) * ih;
        int64_t i = int64_t( u );
        if( i < 0 ) i = 0;
        if( i >= s.seg_n[sg] ) i = s.seg_n[sg] - 1;
        const double t = u - double(i);
        const size_t nc = size_t( s.ncol );
        const double* A = s.coef + ( size_t(tab) * s.n_int + s.seg_start[sg] + i ) * 4 * nc;
        const double* B = A + nc; const double* C = B + nc; const double* D = C + nc;
        const size_t ldR = size_t( op.wout );
        const int ngr = gsel ? ngsel : op.ng;
        double part = 0.0;
        for(int gq=0;gq<ngr;gq++)
        {
          const DevRadialGroup G = v.groups[ op.g0 + ( gsel ? gsel[gq] : gq ) ];
          for(int c=G.col+tid;c<G.col+G.ncol;c+=Bs)
          {
            if( R ) R[ ( e - rb ) * ldR + c ] = A[c] + t * ( B[c] + t * ( C[c] + t * D[c] ) );
            else part += gR[ ( e - rb ) * ldR + c ] * ( B[c] + t * ( 2.0 * C[c] + 3.0 * t * D[c] ) );
          }
        }
        if( R ) return;
        red[tid] = part;
        MG_SYNC();
        if( tid == 0 ) { double sum = 0.0; for(int k=0;k<Bs;k++) sum += red[k]; gr[e] += sum * ih; }
      }
    };

    struct ZblFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* r; double* y; const double* gy; double* gr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int i = g.central_atoms[q];
        double sum = 0.0, dv;
        for(int64_t e=g.offset[i];e<g.offset[i+1];e++)
        {
          const double z = d_zbl( op, v.D, r[e], g.type[ g.nbh[e] ], g.type[i], dv );
          if( gy ) gr[e] += gy[i] * dv; else sum += z;
        }
        if( !gy ) y[i] = sum;
      }
    };

    // conv at a receiver: threads over the channels of each instruction
    // receiver kernels over a range of a node-ordered receiver map (all receivers in central_atoms order when qmap is null); edge
    // rows of the radial values are e - rb (bond chunks)
#   define MG_RANGE_FIELDS const int* qmap = nullptr; size_t q0 = 0; size_t rb = 0;
#   define MG_RECEIVER ( qmap ? qmap[ q0 + q ] : g.central_atoms[q] )

    struct ConvolutionFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* x; const double* Y; const double* Rw; int wr; double* y; MG_RANGE_FIELDS
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        MG_TID;
        const int i = MG_RECEIVER;
        double* yi = y + size_t(i) * op.wout;
        for(int k=tid;k<op.wout;k+=Bs) yi[k] = 0.0;
        MG_SYNC();
        for(int64_t e=g.offset[i];e<g.offset[i+1];e++)
        {
          const double* xs = x + size_t( g.nbh[e] ) * op.win;
          const double* ye = Y + e * v.nY;
          const double* re = Rw + ( e - rb ) * wr;
          for(int n=0;n<op.ni;n++)
          {
            const DevConvInstruction I = v.ins[op.i0+n];
            const int* cg = v.I + I.cg;
            const double* val = v.D + I.val;
            for(int c=tid;c<I.C;c+=Bs)
            {
              const double xw = re[ I.w_off + c ];
              for(int k=0;k<I.nnz;k++)
              {
                const double cy = val[k] * ye[ I.sh_off + cg[3*k+2] ];
                yi[ I.out_off + cg[3*k] * I.C + c ] += cy * xs[ I.in_off + cg[3*k+1] * I.C + c ] * xw;
              }
            }
          }
        }
      }
    };

    struct EdgeSumFunctor
    {
      DevOp op; DevGraph g; const double* x; double* y; const double* gy; double* gx; MG_RANGE_FIELDS
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int i = MG_RECEIVER;
        if( gy ) { for(int64_t e=g.offset[i];e<g.offset[i+1];e++) gx[ ( e - rb ) * op.win + op.col ] += gy[i]; return; }
        double sum = 0.0;
        for(int64_t e=g.offset[i];e<g.offset[i+1];e++) sum += x[ ( e - rb ) * op.win + op.col ];
        y[i] = sum;
      }
    };

    // element-wise node ops (node_div, add, act), forward: thread per value of the op's rows
    struct ElementwiseFunctor
    {
      DevOp op; DevGraph g; const double* x; const double* x2; double* y;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t xx ) const
      {
        const size_t q = xx / op.wout; const int k = int( xx % op.wout );
        const int i = row_of( g, op.local, q ); if( i < 0 ) return;
        const size_t a = size_t(i) * op.wout + k;
        switch( op.kind )
        {
          case MACE_NODE_DIV: y[a] = x[ size_t(i) * op.win + k ] / ( op.a * x2[i] + op.b ); break;
          case MACE_ADD: y[a] = x[a] + x2[a]; break;
          case MACE_ACT: y[a] = op.cst * d_act( op.fn, x[a] ); break;
          default: break;
        }
      }
    };

    struct GateFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* x; double* y; const double* gy; double* gx;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        MG_TID;
        const int i = gy ? g.central_atoms[q] : row_of( g, op.local, q ); if( i < 0 ) return;
        const double* xi = x + size_t(i) * op.win;
        const int ns = op.n_scalars;
        if( !gy )
        {
          double* yi = y + size_t(i) * op.wout;
          for(int c=tid;c<ns;c+=Bs) yi[ op.sc_off + c ] = op.cst_s * d_act( op.act_s, xi[c] );
          for(int k=0;k<op.ngt;k++)
          {
            const DevGate G = v.gates[op.gt0+k];
            for(int c=tid;c<G.mul;c+=Bs)
            {
              const double gt = op.cst_g * d_act( op.act_g, xi[ ns + G.go + c ] );
              for(int m=0;m<G.d;m++) yi[ G.out_off + m * G.mul + c ] = xi[ G.in_off + m * G.mul + c ] * gt;
            }
          }
          return;
        }
        const double* gi = gy + size_t(i) * op.wout;
        double* gxi = gx + size_t(i) * op.win;
        for(int c=tid;c<ns;c+=Bs) gxi[c] += gi[ op.sc_off + c ] * op.cst_s * d_dact( op.act_s, xi[c] );
        for(int k=0;k<op.ngt;k++)
        {
          const DevGate G = v.gates[op.gt0+k];
          for(int c=tid;c<G.mul;c+=Bs)
          {
            const double sg = xi[ ns + G.go + c ];
            const double gt = op.cst_g * d_act( op.act_g, sg );
            double acc = 0.0;
            for(int m=0;m<G.d;m++)
            {
              const double gm = gi[ G.out_off + m * G.mul + c ];
              gxi[ G.in_off + m * G.mul + c ] += gm * gt;
              acc += gm * xi[ G.in_off + m * G.mul + c ];
            }
            gxi[ ns + G.go + c ] += acc * op.cst_g * d_dact( op.act_g, sg );
          }
        }
      }
    };

    // symmetric contraction: thread per channel, monomials recomputed per U entry
    struct SymmetricContractionFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* x; double* y; const double* gy; double* gx;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        MG_TID;
        const int i = gy ? g.central_atoms[q] : row_of( g, op.local, q ); if( i < 0 ) return;
        const int C = op.C;
        const int el = op.agnostic ? 0 : g.type[i];
        const double* xi = x + size_t(i) * op.win;
        for(int b=0;b<op.ns;b++)
        {
          const DevSymBlock S = v.syms[op.s0+b];
          const int* mono = v.I + S.mono; const int* uM = v.I + S.uM; const int* um = v.I + S.umono; const int* uK = v.I + S.uK;
          const double* uval = v.D + S.uval;
          const double* wb = v.D + S.w + size_t(el) * S.K * C;
          for(int c=tid;c<C;c+=Bs)
          {
            if( !gy )
            {
              double* yb = y + size_t(i) * op.wout + S.out_off;
              for(int k=0;k<2*S.L+1;k++) yb[ k * C + c ] = 0.0;
              for(int u=0;u<S.nu;u++)
              {
                const int* cp = mono + size_t( um[u] ) * S.corr;
                double m = 1.0;
                for(int d=0;d<S.corr;d++) if( cp[d] >= 0 ) m *= xi[ size_t( cp[d] ) * C + c ];
                yb[ uM[u] * C + c ] += uval[u] * wb[ size_t( uK[u] ) * C + c ] * m;
              }
            }
            else
            {
              const double* gb = gy + size_t(i) * op.wout + S.out_off;
              double* gxi = gx + size_t(i) * op.win;
              for(int u=0;u<S.nu;u++)
              {
                const int* cp = mono + size_t( um[u] ) * S.corr;
                const double gmo = uval[u] * wb[ size_t( uK[u] ) * C + c ] * gb[ uM[u] * C + c ];
                for(int d=0;d<S.corr;d++)
                {
                  if( cp[d] < 0 ) continue;
                  double pr = gmo;
                  for(int d2=0;d2<S.corr;d2++) if( d2 != d && cp[d2] >= 0 ) pr *= xi[ size_t( cp[d2] ) * C + c ];
                  gxi[ size_t( cp[d] ) * C + c ] += pr;
                }
              }
            }
          }
        }
      }
    };

    struct EnergyReadoutFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* const* xin; double* y; double* energy_atom;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int i = g.central_atoms[q];
        double tot = 0.0, uns = 0.0;
        for(int k=0;k<op.nin;k++) { const double val = xin[k][i]; if( k < op.n_scaled ) tot += val; else uns += val; }
        const double ei = v.D[ op.e0 + g.type[i] ] + op.scale * tot + op.shift + uns;
        y[i] = ei;
        energy_atom[i] += ei;
      }
    };

    // ------------------------------------------------------------------ backward kernels

    struct GradientSeedFunctor
    {
      DevGraph g; double* gx; double s;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const { gx[ g.central_atoms[q] ] += s; }
    };

    struct LinearBackwardFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* gy; double* gx;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        MG_TID;
        const int i = g.central_atoms[q];
        const int e = op.elem ? g.type[i] : 0;
        const double* gi = gy + size_t(i) * op.wout;
        double* gxi = gx + size_t(i) * op.win;
        for(int p=0;p<op.np;p++)
        {
          const DevLinearPath P = v.paths[op.p0+p];
          const double* WT = v.D + P.wt + size_t(e) * P.mi * P.mo;
          for(int idx=tid;idx<P.d*P.mi;idx+=Bs)
          {
            const int m = idx / P.mi, a = idx % P.mi;
            const double* gm = gi + P.out_off + m * P.mo;
            double sum = 0.0;
            for(int c=0;c<P.mo;c++) sum += gm[c] * WT[ size_t(c) * P.mi + a ];
            gxi[ P.in_off + idx ] += sum;
          }
        }
      }
    };

    // conv backward at a receiver: gradients of the edge weights (thread per channel) and of the harmonics (block sums)
    struct ConvEdgeBackwardFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* x; const double* Y; const double* Rw; int wr; const double* gy; double* gY; double* gR; bool in_place; MG_RANGE_FIELDS
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        MG_TID;
        ONIKA_CU_BLOCK_SHARED double red[kMaxY][kBs];
        const int i = MG_RECEIVER;
        const double* gi = gy + size_t(i) * op.wout;
        for(int64_t e=g.offset[i];e<g.offset[i+1];e++)
        {
          const double* xs = x + size_t( g.nbh[e] ) * op.win;
          const double* ye = Y + e * v.nY;
          const double* re = Rw + ( e - rb ) * wr;
          double py[kMaxY];
          for(int k=0;k<v.nY;k++) py[k] = 0.0;
          for(int n=0;n<op.ni;n++)
          {
            const DevConvInstruction I = v.ins[op.i0+n];
            const int* cg = v.I + I.cg;
            const double* val = v.D + I.val;
            for(int c=tid;c<I.C;c+=Bs)
            {
              const double we = re[ I.w_off + c ];
              // in place: gR is Rw, this thread's own column, read above (we) before being overwritten
              double acc = ( gR && !in_place ) ? gR[ ( e - rb ) * wr + I.w_off + c ] : 0.0;
              for(int k=0;k<I.nnz;k++)
              {
                const double t = xs[ I.in_off + cg[3*k+1] * I.C + c ] * gi[ I.out_off + cg[3*k] * I.C + c ];
                const int m2 = I.sh_off + cg[3*k+2];
                py[m2] += val[k] * t * we;
                acc += val[k] * ye[m2] * t;
              }
              if( gR ) gR[ ( e - rb ) * wr + I.w_off + c ] = acc;
            }
          }
          for(int k=0;k<v.nY;k++) red[k][tid] = py[k];
          MG_SYNC();
          for(int k=tid;k<v.nY;k+=Bs) { double sum = 0.0; for(int t=0;t<Bs;t++) sum += red[k][t]; gY[ e * v.nY + k ] += sum; }
          MG_SYNC();
        }
      }
    };

    // conv backward at a sender (ghosts included): gradient of its features, gathered over its bonds
    struct ConvSenderBackwardFunctor
    {
      DevView v; DevOp op; DevGraph g; const double* Y; const double* Rw; int wr; const double* gy; double* gx;
      int64_t eb = 0, ee = INT64_MAX; size_t rb = 0;   // bonds [eb,ee) only (chunk), radial rows e - rb
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t jj ) const
      {
        MG_TID;
        const int j = int( jj );
        int64_t k0 = g.soff[j];
        const int64_t k1 = g.soff[j+1];
        if( k0 == k1 || g.sbond[k1-1] < eb || g.sbond[k0] >= ee ) return;
        if( g.sbond[k0] < eb ) { int64_t lo = k0, hi = k1; while( lo < hi ) { const int64_t m = ( lo + hi ) / 2; if( g.sbond[m] < eb ) lo = m + 1; else hi = m; } k0 = lo; }   // bonds of j ascending
        double* gxj = gx + size_t(j) * op.win;
        for(int64_t k=k0;k<k1 && g.sbond[k]<ee;k++)
        {
          const int64_t e = g.sbond[k];
          const double* gi = gy + size_t( g.rcv[e] ) * op.wout;
          const double* ye = Y + e * v.nY;
          const double* re = Rw + ( e - rb ) * wr;
          for(int n=0;n<op.ni;n++)
          {
            const DevConvInstruction I = v.ins[op.i0+n];
            const int* cg = v.I + I.cg;
            const double* val = v.D + I.val;
            for(int c=tid;c<I.C;c+=Bs)
            {
              const double we = re[ I.w_off + c ];
              for(int q=0;q<I.nnz;q++)
              {
                const double cy = val[q] * ye[ I.sh_off + cg[3*q+2] ];
                gxj[ I.in_off + cg[3*q+1] * I.C + c ] += cy * we * gi[ I.out_off + cg[3*q] * I.C + c ];
              }
            }
          }
        }
      }
    };

    struct ZeroColumnsFunctor
    {
      double* p; const int* cols; int ncols; int w;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const { p[ ( x / ncols ) * w + cols[ x % ncols ] ] = 0.0; }
    };

    struct NodeDivBackwardFunctor
    {
      DevOp op; DevGraph g; const double* x; const double* rho; const double* gy; double* gx; double* grho;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        MG_TID;
        ONIKA_CU_BLOCK_SHARED double red[kBs];
        const int i = g.central_atoms[q];
        const double d = op.a * rho[i] + op.b;
        double part = 0.0;
        for(int k=tid;k<op.wout;k+=Bs)
        {
          const double gg = gy[ size_t(i) * op.wout + k ];
          if( gx ) gx[ size_t(i) * op.win + k ] += gg / d;
          part += gg * x[ size_t(i) * op.win + k ];
        }
        red[tid] = part;
        MG_SYNC();
        if( tid == 0 && grho ) { double sum = 0.0; for(int t=0;t<Bs;t++) sum += red[t]; grho[i] -= sum * op.a / ( d * d ); }
      }
    };

    struct ElementwiseBackwardFunctor
    {
      DevOp op; DevGraph g; const double* x; const double* gy; double* gx; double* gx2;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t xx ) const
      {
        const size_t q = xx / op.wout; const int k = int( xx % op.wout );
        const size_t a = size_t( g.central_atoms[q] ) * op.wout + k;
        const double gg = gy[a];
        if( op.kind == MACE_ADD ) { if( gx ) gx[a] += gg; if( gx2 ) gx2[a] += gg; }
        else if( op.kind == MACE_ACT ) gx[a] += gg * op.cst * d_dact( op.fn, x[a] );
      }
    };

    // ------------------------------------------------------------------ forces

    struct EdgeForceVectorFunctor
    {
      DevView v; const double* rij; const double* gY; const double* gr; double* gvec;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t e ) const
      {
        const double* d = rij + 3 * e;
        const double r = sqrt( d[0]*d[0] + d[1]*d[1] + d[2]*d[2] );
        const double vv[3] = { -d[0], -d[1], -d[2] };
        double Yb[ ( kMaceMaxL + 1 ) * ( kMaceMaxL + 1 ) ], Gd[ 3 * ( kMaceMaxL + 1 ) * ( kMaceMaxL + 1 ) ];
        sph::eval_grad<double>( v.lmax, vv[0] / r, vv[1] / r, vv[2] / r, 1.0 / r, Yb, Gd );
        double gg[3] = { 0, 0, 0 };
        for(int k=0;k<v.nY;k++) { const double w = gY[ e * v.nY + k ]; gg[0] += w * Gd[3*k]; gg[1] += w * Gd[3*k+1]; gg[2] += w * Gd[3*k+2]; }
        for(int c=0;c<3;c++) gvec[ 3 * e + c ] = gg[c] + gr[e] * vv[c] / r;
      }
    };

    struct ReceiverForceFunctor
    {
      DevGraph g; const double* gv; double* f; double* virial_atom;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t q ) const
      {
        const int i = g.central_atoms[q];
        double ff[3] = { 0, 0, 0 }, vir[6] = { 0, 0, 0, 0, 0, 0 };
        for(int64_t e=g.offset[i];e<g.offset[i+1];e++)
        {
          const double* gg = gv + 3 * e;
          const double* d = g.rij + 3 * e;
          for(int c=0;c<3;c++) ff[c] -= gg[c];
          vir[0] += d[0] * gg[0]; vir[1] += d[1] * gg[1]; vir[2] += d[2] * gg[2];
          vir[3] += 0.5 * ( d[0] * gg[1] + d[1] * gg[0] );
          vir[4] += 0.5 * ( d[0] * gg[2] + d[2] * gg[0] );
          vir[5] += 0.5 * ( d[1] * gg[2] + d[2] * gg[1] );
        }
        for(int c=0;c<3;c++) f[ 3 * size_t(i) + c ] += ff[c];
        if( virial_atom ) for(int c=0;c<6;c++) virial_atom[ 6 * size_t(i) + c ] += vir[c];
      }
    };

    struct SenderForceFunctor
    {
      DevGraph g; const double* gv; double* f;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t jj ) const
      {
        const int j = int( jj );
        if( g.soff[j] == g.soff[j+1] ) return;
        double ff[3] = { 0, 0, 0 };
        for(int64_t k=g.soff[j];k<g.soff[j+1];k++) { const double* gg = gv + 3 * g.sbond[k]; for(int c=0;c<3;c++) ff[c] += gg[c]; }
        for(int c=0;c<3;c++) f[ 3 * size_t(j) + c ] += ff[c];
      }
    };

    // ------------------------------------------------------------------ driver

    struct MaceGpuBuffers
    {
      const MaceProgram* built_for = nullptr;
      DevModel model;
      std::vector< CudaMMVector<double> > val, grad;
      CudaMMVector<int> rcv, scnt, cur, qcnt, qmap;
      CudaMMVector<int64_t> soff, sbond, part, qoff;
      CudaMMVector<double> gvec, scratch, rbuf;
      CudaMMVector<const double*> ein;
      double radial_scratch_gb = 0.5;   // radial tiles launched by chunks within this scratch
      double edge_memory_gb = 8.0;      // radial values above this are recomputed by bond chunks for each consumer
      const MaceSpline* spline = nullptr;               // radial tables (radial ops without one: exact MLP)
      const MaceSpline* spline_built_for = nullptr;
      std::vector<CudaMMVector<double>> scoef;          // device copies of the tables, per table
      std::vector<CudaMMVector<int>> stab, sn;
      std::vector<CudaMMVector<int64_t>> sstart;
      std::vector<CudaMMVector<double>> sih;
      std::vector<DevSpline> sview;                       // per op (ncol 0: none)
      size_t last_chunks = 0;           // number of bond chunks of the last call (1: none)
    };

    template<class T> static inline void grow( CudaMMVector<T>& v, size_t n ) { if( v.size() < n ) v.resize( n ); }

    // mace_compute of mace_driver.h with onika kernels; bv / out from gather_bonds_gpu (or gather_bonds: unified memory)
    template<class LaunchT>
    static inline void mace_compute_gpu( const MaceProgram& P, const mlip_utils::BondsView& bv, const mlip_utils::OutputsView& out,
                                         const std::function<void(double*, size_t, bool)>& exchange, MaceGpuBuffers& B, const LaunchT& L )
    {
      if( B.built_for != &P ) { B.model.build( P ); B.built_for = &P; }
      const DevView& v = B.model.v;
      const int N = bv.n_nodes, n_central = bv.n_central;
      const size_t nbonds = N > 0 ? size_t( bv.offset[N] ) : 0;

      // receivers, sender CSR (bonds of each sender in ascending order)
      grow( B.rcv, std::max( nbonds, size_t(1) ) ); grow( B.scnt, size_t(N) + 1 ); grow( B.cur, size_t(N) + 1 );
      grow( B.soff, size_t(N) + 1 ); grow( B.sbond, std::max( nbonds, size_t(1) ) );
      L.flat( size_t(N), ZeroIntFunctor{ B.scnt.data() }, "mace_zero" );
      L.flat( size_t(N), ZeroIntFunctor{ B.cur.data() }, "mace_zero" );
      L.flat( size_t(n_central), ReceiverCountFunctor{ bv.central_atoms, bv.offset, bv.j, B.rcv.data(), B.scnt.data() }, "mace_recv" );
      auto scan = [&](const int* cnt, int64_t* off)   // off[0..N] = exclusive prefix sums of cnt
      {
        L.flat( size_t(N), CountToOffsetFunctor{ cnt, off }, "mace_scan" );
        if( N <= 0 ) { off[0] = 0; return; }
        const size_t nblk = ( size_t(N) + mlip_utils::kScanBlock - 1 ) / mlip_utils::kScanBlock;
        grow( B.part, nblk );
        L.flat( nblk, mlip_utils::ScanSumFunctor{ off, B.part.data(), size_t(N) }, "mace_scan" );
        int64_t acc = 0;
        for(size_t b=0;b<nblk;b++) { const int64_t sz = B.part[b]; B.part[b] = acc; acc += sz; }
        L.flat( nblk, mlip_utils::ScanOffsetFunctor{ off, B.part.data(), size_t(N) }, "mace_scan" );
      };
      scan( B.scnt.data(), B.soff.data() );
      L.flat( nbonds, SenderFillFunctor{ bv.j, B.soff.data(), B.cur.data(), B.sbond.data() }, "mace_send_fill" );
      L.flat( size_t(N), SenderSortFunctor{ B.soff.data(), B.sbond.data() }, "mace_send_sort" );

      DevGraph g;
      g.n_nodes = N; g.n_central = n_central; g.type = bv.type; g.central_atoms = bv.central_atoms; g.offset = bv.offset; g.nbh = bv.j; g.rij = bv.rij;
      g.rcv = B.rcv.data(); g.soff = B.soff.data(); g.sbond = B.sbond.data();

      // bond chunks: when the radial values exceed edge_memory_gb, each consumer recomputes them by node ranges whose
      // bonds [offset[i0],offset[i1]) fit in a chunk buffer. Receivers of a node range: qmap[qoff[i0]..qoff[i1]) (node order)
      const size_t nv = P.values.size();
      std::vector<int> chunked( nv, 0 ), producer( nv, -1 );
      for(size_t o=0;o<P.ops.size();o++) producer[ P.ops[o].out ] = int(o);
      std::vector<int> cnode( 1, 0 );
      int wchunk = 0;
      {
        double full = 0.0;
        for(size_t k=0;k<nv;k++) if( B.model.chunkable[k] ) { full += 8.0 * double(nbonds) * P.values[k].width; wchunk = std::max( wchunk, P.values[k].width ); }
        if( wchunk > 0 && full > B.edge_memory_gb * 1e9 )
        {
          for(size_t k=0;k<nv;k++) chunked[k] = B.model.chunkable[k];
          const int64_t cap = std::max( int64_t(1024), int64_t( B.edge_memory_gb * 1e9 / ( 8.0 * wchunk ) ) );
          while( cnode.back() < N )
          {
            const int i0 = cnode.back();
            const int64_t* it = std::upper_bound( bv.offset + i0 + 1, bv.offset + N + 1, bv.offset[i0] + cap );
            int i1 = int( it - bv.offset ) - 1;    // last node boundary within the cap
            if( i1 <= i0 ) i1 = i0 + 1;
            cnode.push_back( i1 );
          }
          grow( B.qcnt, size_t(N) + 1 ); grow( B.qoff, size_t(N) + 1 ); grow( B.qmap, std::max( size_t(n_central), size_t(1) ) );
          L.flat( size_t(N), ZeroIntFunctor{ B.qcnt.data() }, "mace_zero" );
          L.flat( size_t(n_central), CentralMarkFunctor{ bv.central_atoms, B.qcnt.data() }, "mace_qmap" );
          scan( B.qcnt.data(), B.qoff.data() );
          L.flat( size_t(n_central), ReceiverMapFunctor{ bv.central_atoms, B.qoff.data(), B.qmap.data() }, "mace_qmap" );
          size_t maxb = 0;
          for(size_t c=0;c+1<cnode.size();c++) maxb = std::max( maxb, size_t( bv.offset[cnode[c+1]] - bv.offset[cnode[c]] ) );
          grow( B.rbuf, std::max( maxb, size_t(1) ) * wchunk );
        }
        else cnode.push_back( N );
      }
      B.last_chunks = cnode.size() - 1;

      // values and gradients
      B.val.resize( nv ); B.grad.resize( nv );
      for(size_t k=0;k<nv;k++)
      {
        const MaceValue& V = P.values[k];
        const size_t n = chunked[k] ? size_t(1) : std::max( ( V.kind == MACE_EDGE ? nbonds : size_t(N) ) * V.width , size_t(1) );
        grow( B.val[k], n );
        if( chunked[k] ) continue;
        if( V.needs_grad && !B.model.grad_in_place[k] ) { grow( B.grad[k], n ); L.flat( n, ZeroFunctor{ B.grad[k].data() }, "mace_zero" ); }
      }
      auto val = [&](int k) { return B.val[k].data(); };
      auto grad = [&](int k) -> double* { return P.values[k].needs_grad ? ( B.model.grad_in_place[k] ? B.val[k].data() : B.grad[k].data() ) : nullptr; };
      L.flat( nbonds, EdgeGeometryFunctor{ v, bv.rij, val(kMaceR), val(kMaceY) }, "mace_geom" );

      // radial tiles by chunks
      const size_t ntiles = ( nbonds + kTB - 1 ) / kTB;
      const size_t ks = std::max( B.model.radial_scratch, size_t(1) );
      const size_t chunk = std::max( size_t(1), std::min( ntiles, size_t( B.radial_scratch_gb * 1e9 / 8.0 / double(ks) ) ) );
      grow( B.scratch, chunk * ks );
      // device copies of the radial tables
      if( B.spline != B.spline_built_for )
      {
        B.scoef.clear(); B.stab.clear(); B.sn.clear(); B.sstart.clear(); B.sih.clear(); B.sview.assign( P.ops.size(), DevSpline{} );
        if( B.spline != nullptr )
        {
          const size_t nt = B.spline->tables.size();
          B.scoef.resize( nt ); B.stab.resize( nt ); B.sn.resize( nt ); B.sstart.resize( nt ); B.sih.resize( nt );
          for(size_t k=0;k<nt;k++)
          {
            const MaceSplineTable& T = B.spline->tables[k];
            constexpr int ns = MaceSplineTable::kSeg;
            B.scoef[k].assign( T.coef.begin(), T.coef.end() ); B.stab[k].assign( T.tab_of.begin(), T.tab_of.end() );
            B.sstart[k].assign( T.seg_start, T.seg_start + ns + 1 ); B.sn[k].assign( T.seg_n, T.seg_n + ns ); B.sih[k].assign( T.seg_inv_h, T.seg_inv_h + ns );
            DevSpline d; d.coef = B.scoef[k].data(); d.tab_of = B.stab[k].data(); d.n_el = T.n_el; d.ncol = T.ncol;
            d.seg_start = B.sstart[k].data(); d.seg_n = B.sn[k].data(); d.seg_inv_h = B.sih[k].data();
            d.seg_len = T.seg_len; d.inv_seg_len = T.inv_seg_len; d.n_int = T.n_int;
            B.sview[ T.op ] = d;
          }
        }
        B.spline_built_for = B.spline;
      }

      // radial of bonds [eb,ee) into rows e - rb of R (gR in the backward pass), groups gsel (all if null)
      auto radial_range = [&](const DevOp& op, double* R, double* gR, double* gr, size_t eb, size_t ee, size_t rb, const int* gsel, int ngsel)
      {
        const size_t oi = size_t( &op - B.model.ops.data() );
        if( oi < B.sview.size() && B.sview[oi].ncol > 0 )
        {
          if( ee > eb ) L.block( ee - eb, RadialSplineFunctor{ v, op, g, B.sview[oi], val(kMaceR), gR ? nullptr : R, gR, gr, eb, rb, gsel, ngsel }, "mace_spline" );
          return;
        }
        const size_t nt = ( ee - eb + kTB - 1 ) / kTB;
        for(size_t t0=0;t0<nt;t0+=chunk)
        {
          const size_t n = std::min( chunk, nt - t0 );
          L.block( n, RadialMlpFunctor{ v, op, g, val(kMaceR), R, gR, gr, B.scratch.data(), ks, eb, ee, t0, rb, gsel, ngsel }, "mace_radial" );
        }
      };
      auto radial = [&](const DevOp& op, double* R, double* gR, double* gr) { radial_range( op, R, gR, gr, 0, nbonds, 0, nullptr, 0 ); };
      // chunked consumer o of radial value rv: f( eb, ee, q0, nq ) per chunk after the radial of its groups into rbuf
      auto by_chunk = [&](size_t o, int rv, bool fwd_radial, auto&& f)
      {
        const DevOp& rop = B.model.ops[ producer[rv] ];
        const int* gs = B.model.chunk_groups[o].data(); const int ngs = int( B.model.chunk_groups[o].size() );
        for(size_t c=0;c+1<cnode.size();c++)
        {
          const int i0 = cnode[c], i1 = cnode[c+1];
          const size_t eb = size_t( bv.offset[i0] ), ee = size_t( bv.offset[i1] );
          const size_t q0 = size_t( B.qoff[i0] ), nq = size_t( B.qoff[i1] - B.qoff[i0] );
          if( fwd_radial && ngs > 0 ) radial_range( rop, B.rbuf.data(), nullptr, nullptr, eb, ee, eb, gs, ngs );
          f( rop, gs, ngs, eb, ee, q0, nq );
        }
      };
      auto nrows = [&](const DevOp& op) { return op.local ? size_t(N) : size_t(n_central); };

      // ---------------- forward
      for(size_t o=0;o<P.ops.size();o++)
      {
        const DevOp& op = B.model.ops[o];
        const MaceValue& V = P.values[op.out];
        double* y = val( op.out );
        const double* x = op.nin > 0 ? val( op.in[0] ) : nullptr;
        switch( op.kind )
        {
          case MACE_EMBED: L.flat( nrows(op) * op.wout, EmbeddingFunctor{ v, op, g, y }, "mace_embed" ); break;
          case MACE_LINEAR: case MACE_ELEM_LINEAR: L.block( nrows(op), LinearFunctor{ v, op, g, x, y }, "mace_linear" ); break;
          case MACE_RADIAL: if( !chunked[op.out] ) radial( op, y, nullptr, nullptr ); break;
          case MACE_ZBL: L.flat( size_t(n_central), ZblFunctor{ v, op, g, val(kMaceR), y, nullptr, nullptr }, "mace_zbl" ); break;
          case MACE_CONV:
            if( chunked[op.in[2]] )
              by_chunk( o, op.in[2], true, [&](const DevOp&, const int*, int, size_t eb, size_t, size_t q0, size_t nq)
              { if( nq > 0 ) L.block( nq, ConvolutionFunctor{ v, op, g, x, val(kMaceY), B.rbuf.data(), P.values[op.in[2]].width, y, B.qmap.data(), q0, eb }, "mace_conv" ); } );
            else L.block( size_t(n_central), ConvolutionFunctor{ v, op, g, x, val(kMaceY), val(op.in[2]), P.values[op.in[2]].width, y }, "mace_conv" );
            break;
          case MACE_EDGE_SUM:
            if( chunked[op.in[0]] )
              by_chunk( o, op.in[0], true, [&](const DevOp&, const int*, int, size_t eb, size_t, size_t q0, size_t nq)
              { if( nq > 0 ) L.flat( nq, EdgeSumFunctor{ op, g, B.rbuf.data(), y, nullptr, nullptr, B.qmap.data(), q0, eb }, "mace_edge_sum" ); } );
            else L.flat( size_t(n_central), EdgeSumFunctor{ op, g, x, y, nullptr, nullptr }, "mace_edge_sum" );
            break;
          case MACE_NODE_DIV: case MACE_ADD: L.flat( nrows(op) * op.wout, ElementwiseFunctor{ op, g, x, val(op.in[1]), y }, "mace_elt" ); break;
          case MACE_ACT: L.flat( nrows(op) * op.wout, ElementwiseFunctor{ op, g, x, nullptr, y }, "mace_elt" ); break;
          case MACE_GATE: L.block( nrows(op), GateFunctor{ v, op, g, x, y, nullptr, nullptr }, "mace_gate" ); break;
          case MACE_SYMCON: L.block( nrows(op), SymmetricContractionFunctor{ v, op, g, x, y, nullptr, nullptr }, "mace_symcon" ); break;
          case MACE_ENERGY:
          {
            grow( B.ein, size_t( std::max( op.nin, 1 ) ) );
            for(int k=0;k<op.nin;k++) B.ein[k] = val( op.in[k] );
            L.flat( size_t(n_central), EnergyReadoutFunctor{ v, op, g, B.ein.data(), y, out.energy_atom }, "mace_energy" );
          } break;
          default: break;
        }
        if( V.kind == MACE_NODE && V.sender_read && !V.local ) exchange( y, size_t( op.wout ), true );
      }

      // ---------------- backward
      // in-place gradients: columns no conv owns start at zero (their values are not read any more)
      for(size_t k=0;k<nv;k++)
        if( B.model.grad_in_place[k] && P.values[k].needs_grad && !B.model.zero_cols[k].empty() && !chunked[k] )
        {
          const int nc = int( B.model.zero_cols[k].size() );
          L.flat( nbonds * nc, ZeroColumnsFunctor{ B.val[k].data(), B.model.zero_cols[k].data(), nc, P.values[k].width }, "mace_zero_cols" );
        }
      {
        const DevOp& eop = B.model.ops[ P.energy_op ];
        for(int k=0;k<eop.nin;k++)
          if( P.values[eop.in[k]].needs_grad ) L.flat( size_t(n_central), GradientSeedFunctor{ g, grad( eop.in[k] ), k < eop.n_scaled ? eop.scale : 1.0 }, "mace_seed" );
      }
      for(size_t o=P.ops.size();o-->0;)
      {
        const DevOp& op = B.model.ops[o];
        if( op.kind == MACE_ENERGY ) continue;
        const MaceValue& V = P.values[op.out];
        if( !V.needs_grad ) continue;
        double* gy = grad( op.out );
        if( V.kind == MACE_NODE && V.sender_read && !V.local ) exchange( gy, size_t( op.wout ), false );
        double* gx = op.nin > 0 ? grad( op.in[0] ) : nullptr;
        const double* x = op.nin > 0 ? val( op.in[0] ) : nullptr;
        switch( op.kind )
        {
          case MACE_LINEAR: case MACE_ELEM_LINEAR: if( gx ) L.block( size_t(n_central), LinearBackwardFunctor{ v, op, g, gy, gx }, "mace_linear_b" ); break;
          case MACE_RADIAL: if( !chunked[op.out] ) radial( op, val( op.out ), gy, grad(kMaceR) ); break;
          case MACE_ZBL: L.flat( size_t(n_central), ZblFunctor{ v, op, g, val(kMaceR), nullptr, gy, grad(kMaceR) }, "mace_zbl_b" ); break;
          case MACE_CONV:
          {
            const int ir = op.in[2], wr = P.values[ir].width;
            if( chunked[ir] )
            {
              // per chunk: radial values, sender gradients, edge gradients in place, radial backward
              const int* zc = B.model.chunk_zero[o].data(); const int nz = int( B.model.chunk_zero[o].size() );
              double* rbuf = B.rbuf.data();
              by_chunk( o, ir, true, [&](const DevOp& rop, const int* gs, int ngs, size_t eb, size_t ee, size_t q0, size_t nq)
              {
                if( gx ) L.block( size_t(N), ConvSenderBackwardFunctor{ v, op, g, val(kMaceY), rbuf, wr, gy, gx, int64_t(eb), int64_t(ee), eb }, "mace_conv_send_b" );
                if( nq > 0 ) L.block( nq, ConvEdgeBackwardFunctor{ v, op, g, x, val(kMaceY), rbuf, wr, gy, grad(kMaceY), rbuf, true, B.qmap.data(), q0, eb }, "mace_conv_edge_b" );
                if( nz > 0 && ee > eb ) L.flat( ( ee - eb ) * nz, ZeroColumnsFunctor{ rbuf, zc, nz, wr }, "mace_zero_cols" );
                if( ngs > 0 ) radial_range( rop, rbuf, rbuf, grad(kMaceR), eb, ee, eb, gs, ngs );
              } );
              break;
            }
            // sender gradients first: they read the radial values that an in-place gradient overwrites
            if( gx ) L.block( size_t(N), ConvSenderBackwardFunctor{ v, op, g, val(kMaceY), val(ir), wr, gy, gx }, "mace_conv_send_b" );
            L.block( size_t(n_central), ConvEdgeBackwardFunctor{ v, op, g, x, val(kMaceY), val(ir), wr, gy, grad(kMaceY), grad(ir), B.model.grad_in_place[ir] != 0 }, "mace_conv_edge_b" );
          } break;
          case MACE_EDGE_SUM:
            if( chunked[op.in[0]] )
            {
              if( !P.values[op.in[0]].needs_grad ) break;
              const int* zc = B.model.chunk_zero[o].data(); const int nz = int( B.model.chunk_zero[o].size() );
              const int wr = P.values[op.in[0]].width;
              double* rbuf = B.rbuf.data();
              by_chunk( o, op.in[0], false, [&](const DevOp& rop, const int* gs, int ngs, size_t eb, size_t ee, size_t q0, size_t nq)
              {
                if( nz > 0 && ee > eb ) L.flat( ( ee - eb ) * nz, ZeroColumnsFunctor{ rbuf, zc, nz, wr }, "mace_zero_cols" );
                if( nq > 0 ) L.flat( nq, EdgeSumFunctor{ op, g, nullptr, nullptr, gy, rbuf, B.qmap.data(), q0, eb }, "mace_edge_sum_b" );
                if( ngs > 0 ) radial_range( rop, rbuf, rbuf, grad(kMaceR), eb, ee, eb, gs, ngs );
              } );
            }
            else if( gx ) L.flat( size_t(n_central), EdgeSumFunctor{ op, g, nullptr, nullptr, gy, gx }, "mace_edge_sum_b" );
            break;
          case MACE_NODE_DIV: L.block( size_t(n_central), NodeDivBackwardFunctor{ op, g, x, val(op.in[1]), gy, gx, grad(op.in[1]) }, "mace_node_div_b" ); break;
          case MACE_ADD: L.flat( size_t(n_central) * op.wout, ElementwiseBackwardFunctor{ op, g, x, gy, gx, grad(op.in[1]) }, "mace_elt_b" ); break;
          case MACE_ACT: if( gx ) L.flat( size_t(n_central) * op.wout, ElementwiseBackwardFunctor{ op, g, x, gy, gx, nullptr }, "mace_elt_b" ); break;
          case MACE_GATE: if( gx ) L.block( size_t(n_central), GateFunctor{ v, op, g, x, nullptr, gy, gx }, "mace_gate_b" ); break;
          case MACE_SYMCON: if( gx ) L.block( size_t(n_central), SymmetricContractionFunctor{ v, op, g, x, nullptr, gy, gx }, "mace_symcon_b" ); break;
          default: break;
        }
      }

      // ---------------- forces and virials
      grow( B.gvec, 3 * std::max( nbonds, size_t(1) ) );
      L.flat( nbonds, EdgeForceVectorFunctor{ v, bv.rij, grad(kMaceY), grad(kMaceR), B.gvec.data() }, "mace_gvec" );
      L.flat( size_t(n_central), ReceiverForceFunctor{ g, B.gvec.data(), out.f, out.virial_atom }, "mace_force_recv" );
      L.flat( size_t(N), SenderForceFunctor{ g, B.gvec.data(), out.f }, "mace_force_send" );
    }

  }
}

namespace onika
{
  namespace parallel
  {
#   define MACE_GPU_FLAT(F) template<> struct ParallelForFunctorTraits< exaStamp::mace_gpu::F > { static inline constexpr bool CudaCompatible = true; };
#   define MACE_GPU_BLOCK(F) template<> struct BlockParallelForFunctorTraits< exaStamp::mace_gpu::F > { static inline constexpr bool CudaCompatible = true; };
    MACE_GPU_FLAT(ZeroFunctor) MACE_GPU_FLAT(ZeroIntFunctor) MACE_GPU_FLAT(EdgeGeometryFunctor) MACE_GPU_FLAT(ReceiverCountFunctor) MACE_GPU_FLAT(CountToOffsetFunctor) MACE_GPU_FLAT(SenderFillFunctor)
    MACE_GPU_FLAT(SenderSortFunctor) MACE_GPU_FLAT(CentralMarkFunctor) MACE_GPU_FLAT(ReceiverMapFunctor) MACE_GPU_FLAT(EmbeddingFunctor) MACE_GPU_FLAT(ZblFunctor) MACE_GPU_FLAT(EdgeSumFunctor) MACE_GPU_FLAT(ElementwiseFunctor) MACE_GPU_FLAT(EnergyReadoutFunctor)
    MACE_GPU_FLAT(GradientSeedFunctor) MACE_GPU_FLAT(ZeroColumnsFunctor) MACE_GPU_FLAT(ElementwiseBackwardFunctor) MACE_GPU_FLAT(EdgeForceVectorFunctor) MACE_GPU_FLAT(ReceiverForceFunctor) MACE_GPU_FLAT(SenderForceFunctor)
    MACE_GPU_BLOCK(LinearFunctor) MACE_GPU_BLOCK(RadialMlpFunctor) MACE_GPU_BLOCK(RadialSplineFunctor) MACE_GPU_BLOCK(ConvolutionFunctor) MACE_GPU_BLOCK(GateFunctor) MACE_GPU_BLOCK(SymmetricContractionFunctor)
    MACE_GPU_BLOCK(LinearBackwardFunctor) MACE_GPU_BLOCK(ConvEdgeBackwardFunctor) MACE_GPU_BLOCK(ConvSenderBackwardFunctor) MACE_GPU_BLOCK(NodeDivBackwardFunctor)
#   undef MACE_GPU_FLAT
#   undef MACE_GPU_BLOCK
  }
}

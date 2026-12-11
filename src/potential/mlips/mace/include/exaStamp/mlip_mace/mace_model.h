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

// MACE model program read from a TurboMACE .tmace file (https://github.com/SMTG-Bham/TurboMACE, MIT; written by
// turbomace-export from a mace-torch checkpoint).
//
// File: a safetensors container. 8 bytes little-endian header length n, n bytes of JSON header, then the tensors.
// The header maps tensor names to { dtype, shape, data_offsets } and holds __metadata__.turbomace, a JSON string
// { format_version, meta, ops }: meta has atomic_numbers (model elements, in model order), r_max (cutoff, Angstrom),
// sh_lmax, the heads; ops is the program in execution order, each { op, inputs, output, attrs, params } where params
// maps a weight's role to a tensor name. The op semantics follow TurboMACE's reference executor
// (python/turbomace/reference/executor.py), which is the specification used here.
//
// Feature layout: a node value is a list of irrep blocks [mul, l, parity]; one atom's row holds the blocks one after
// the other, block b at offset off[b] as [2l+1][mul] (component-major, channel fastest). Edge values are rows of
// cols values per bond. Reserved inputs: "r" (bond length, 1 col) and "Y" (edge spherical harmonics, (sh_lmax+1)^2
// cols, sph::eval of the unit vector from sender to receiver).

#pragma once

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace exaStamp
{
  namespace mlip_mace
  {
    static constexpr int kMaceMaxL = 6;   // largest harmonic degree of mace_sh.h

    enum MaceOpKind : int
    {
      MACE_EMBED = 0, MACE_LINEAR, MACE_ELEM_LINEAR, MACE_RADIAL, MACE_EDGE_MLP, MACE_ZBL, MACE_CONV, MACE_EDGE_SUM,
      MACE_NODE_DIV, MACE_ADD, MACE_ACT, MACE_GATE, MACE_SYMCON, MACE_ENERGY, MACE_NOPS
    };
    static inline const char* mace_op_name(int k)
    {
      static const char* names[] = { "embed", "linear", "elem_linear", "radial", "edge_mlp", "zbl", "conv", "edge_sum",
                                     "node_div", "add", "act", "gate", "symcon", "energy" };
      return ( k >= 0 && k < MACE_NOPS ) ? names[k] : "?";
    }

    // activation codes (identity, silu, tanh, abs, sigmoid), value scaled by a constant
    enum MaceAct : int { MACE_ACT_ID = 0, MACE_ACT_SILU = 1, MACE_ACT_TANH = 2, MACE_ACT_ABS = 3, MACE_ACT_SIGMOID = 4 };

    struct MaceIrreps
    {
      std::vector<int> mul, l, par, off;   // per block; off: offset in the row
      int dim = 0;
      inline int nblocks() const { return int( mul.size() ); }
      inline int bdim(int b) const { return mul[b] * ( 2 * l[b] + 1 ); }
      inline void add(int m, int ll, int p) { mul.push_back(m); l.push_back(ll); par.push_back(p); off.push_back(dim); dim += m * ( 2 * ll + 1 ); }
      inline std::string str() const
      {
        std::ostringstream o;
        for(int b=0;b<nblocks();b++) o << ( b ? "+" : "" ) << mul[b] << "x" << l[b] << ( par[b] > 0 ? "e" : "o" );
        return o.str();
      }
    };

    enum MaceValueKind : int { MACE_NODE = 0, MACE_EDGE = 1 };

    struct MaceValue
    {
      std::string name;
      int kind = MACE_NODE;
      MaceIrreps ir;            // node values (a node scalar is one 1x0e block)
      int width = 0;            // node: ir.dim, edge: columns
      bool local = true;        // node value that depends on the species only (no bond): computed on every atom
      bool needs_grad = false;  // depends on the bond geometry
      bool sender_read = false; // read at the sender of a bond (conv input 0, edge_mlp input 1)
      int producer = -1;        // op index, -1 for the reserved inputs
    };

    // one dense layer of a radial MLP: x [nin] -> x W [nout] (+ b) (layer norm) (activation)
    struct MaceDense
    {
      int nin = 0, nout = 0;
      std::vector<double> w;    // [nin][nout]
      std::vector<double> wt;   // transpose [nout][nin]
      std::vector<double> wp, wtp;   // host GEMM panels of w and wt (mace_pack_panels)
      std::vector<double> b;    // [nout] or empty
      std::vector<double> lng, lnb;  // layer norm gain / bias [nout], or empty
      double ln_eps = 0.0;
      int act = -1;             // -1: none
      double cst = 1.0;
    };

    // radial features of a bond: transform of r, basis, polynomial cutoff
    struct MaceRadialBasis
    {
      int basis = 0;            // 0 bessel: prefactor sin(w x) / x, 1 gaussian: exp(coeff (x - w)^2), 2 chebyshev T_1..T_n(x)
      std::vector<double> bw;
      double prefactor = 1.0, gcoeff = 0.0;
      int nbasis = 0;
      double cut_rmax = 0.0;
      int cut_p = 6;
      int transform = 0;        // 0 none, 1 agnesi, 2 soft
      double tq = 0, tp = 0, ta = 0, talpha = 0;
      std::vector<double> radii;  // per model element
      bool apply_cutoff = true;
    };

    struct MaceRadialGroup
    {
      int col = 0, ncol = 0;
      bool tanh_sq = false;
      bool pair = false;
      std::vector<double> src, tgt;   // pair inputs: per element rows [n_el][src_w], [n_el][tgt_w]
      int src_w = 0, tgt_w = 0;
      std::vector<MaceDense> layers;
    };

    struct MaceConvIns
    {
      int in_block = 0, out_block = 0, sh_l = 0, sh_off = 0, w_off = 0;
      std::vector<int> mo, m1, m2;    // sparse CG: out component, input component, harmonic component
      std::vector<double> val;
    };

    struct MaceSymBlock
    {
      int L = 0, corr = 0, n_mono = 0, K = 0;
      std::vector<int> mono;          // [n_mono][corr] input components, -1: none
      std::vector<int> u_M, u_mono, u_K;
      std::vector<double> uval;
      std::vector<double> w;          // [n_el][K][C]
      int n_w = 0;                    // elements of w
    };

    struct MaceOp
    {
      int kind = -1;
      std::vector<int> in;
      int out = -1;
      MaceIrreps ir_in, ir_out;
      // embed
      std::vector<double> table;      // [n_el][dim]
      // linear, elem_linear
      std::vector<int> path_in, path_out;
      std::vector< std::vector<double> > pw;  // per path [n_w][mi][mo]
      int n_w = 1;
      std::vector<int> bias_block;
      std::vector< std::vector<double> > bias;
      // radial, edge_mlp
      MaceRadialBasis rb;
      std::vector<MaceRadialGroup> groups;
      int n_out = 0;
      double mlp_rmax = 0.0;          // edge_mlp: zero beyond
      std::vector<MaceDense> mlp;     // edge_mlp: w_r then w1.. (the first layer adds A[snd] + B[rcv])
      // conv
      std::vector<MaceConvIns> ins;
      // symcon
      std::vector<MaceSymBlock> sym;
      bool agnostic = false;
      int n_comp = 0, C = 0;
      // act, gate
      int fn = 0; double cst = 1.0;
      int n_scalars = 0, act_s = 0, act_g = 0; double cst_s = 1.0, cst_g = 1.0;
      std::vector<int> gated;         // [ng][3] input block, output block, gate offset
      // edge_sum, node_div
      int col = 0; double a = 1.0, b = 0.0;
      // zbl
      double zc[4] = { 0, 0, 0, 0 };
      std::vector<double> zradii, zZ;
      double a_exp = 0.23, a_pref = 0.8854;
      int zp = 6;
      // energy
      std::vector<double> e0;
      double scale = 1.0, shift = 0.0;
      int n_scaled = 0;
    };

    struct MaceProgram
    {
      std::string model_class, head;
      std::vector<int> atomic_numbers;  // per model element
      double r_max = 0.0;
      int sh_lmax = 0;
      int num_interactions = 0;
      std::vector<MaceValue> values;    // 0: "r", 1: "Y"
      std::vector<MaceOp> ops;
      int energy_op = -1;
      inline int n_el() const { return int( atomic_numbers.size() ); }
      inline int nY() const { return ( sh_lmax + 1 ) * ( sh_lmax + 1 ); }
    };

    static constexpr int kMaceR = 0, kMaceY = 1;

    // bond chunks: a radial output can be recomputed by chunks of bonds for each of its consumers, instead of stored for
    // every bond, when it is read only by conv ops (edge weights: input 2, each column by one conv instruction) and
    // edge_sum ops (input 0, columns of no conv), and every MLP group of the radial op feeds one consumer at most
    struct MaceChunkPlan
    {
      std::vector<int> chunkable;                   // per value
      std::vector<int> producer;                    // per value: op computing it
      std::vector< std::vector<int> > groups;       // per op (consumer of a chunkable value): radial groups to compute
      std::vector< std::vector<int> > zero;         // per op: columns of these groups whose gradient it does not overwrite
      std::vector< std::vector<int> > owned;        // per op: columns of these groups whose gradient it writes (conv) or accumulates (edge_sum)
    };

    static inline MaceChunkPlan mace_chunk_plan( const MaceProgram& P )
    {
      MaceChunkPlan C;
      const size_t nv = P.values.size(), no = P.ops.size();
      C.chunkable.assign( nv, 0 ); C.producer.assign( nv, -1 );
      C.groups.assign( no, {} ); C.zero.assign( no, {} ); C.owned.assign( no, {} );
      for(size_t o=0;o<no;o++) C.producer[ P.ops[o].out ] = int(o);
      for(const auto& rop : P.ops)
      {
        if( rop.kind != MACE_RADIAL ) continue;
        const int rv = rop.out, w = P.values[rv].width;
        std::vector<int> owner( w, -1 ), by_conv( w, 0 );
        bool ok = true;
        for(size_t o=0;o<no && ok;o++)
        {
          const auto& op = P.ops[o];
          for(size_t k=0;k<op.in.size();k++)
          {
            if( op.in[k] != rv ) continue;
            if( op.kind == MACE_CONV && k == 2 )
            {
              for(const auto& I : op.ins)
                for(int c=0;c<op.ir_in.mul[I.in_block];c++)
                {
                  const int col = I.w_off + c;
                  if( col < 0 || col >= w || owner[col] >= 0 ) ok = false; else { owner[col] = int(o); by_conv[col] = 1; }
                }
            }
            else if( op.kind != MACE_EDGE_SUM || k != 0 ) ok = false;
          }
        }
        for(size_t o=0;o<no && ok;o++)
        {
          const auto& op = P.ops[o];
          if( op.kind != MACE_EDGE_SUM || op.in[0] != rv ) continue;
          if( op.col < 0 || op.col >= w || owner[op.col] >= 0 ) ok = false; else owner[op.col] = int(o);
        }
        std::vector<int> gowner( rop.groups.size(), -1 );
        for(size_t gi=0;gi<rop.groups.size() && ok;gi++)
        {
          const auto& G = rop.groups[gi];
          for(int c=G.col;c<G.col+G.ncol;c++)
          {
            if( c < 0 || c >= w ) { ok = false; break; }
            if( owner[c] < 0 ) continue;
            if( gowner[gi] >= 0 && gowner[gi] != owner[c] ) ok = false;
            gowner[gi] = owner[c];
          }
        }
        if( !ok ) continue;
        C.chunkable[rv] = 1;
        for(size_t gi=0;gi<rop.groups.size();gi++)
        {
          const int o = gowner[gi];
          if( o < 0 ) continue;
          C.groups[o].push_back( int(gi) );
          const auto& G = rop.groups[gi];
          for(int c=G.col;c<G.col+G.ncol;c++)
          {
            if( owner[c] == o ) C.owned[o].push_back( c );
            if( !by_conv[c] ) C.zero[o].push_back( c );   // an edge_sum accumulates into its column: zeroed as well
          }
        }
      }
      return C;
    }

    // columns of a GEMM panel: W [K][n] stored as ceil(n / kMacePanel) panels [K][kMacePanel], zero padded
    static constexpr int kMacePanel = 8;
    static inline std::vector<double> mace_pack_panels( const std::vector<double>& W, int K, int n )
    {
      const int nb = ( n + kMacePanel - 1 ) / kMacePanel;
      std::vector<double> P( size_t(nb) * K * kMacePanel, 0.0 );
      for(int j=0;j<nb;j++) for(int k=0;k<K;k++) for(int c=0;c<kMacePanel && j*kMacePanel+c<n;c++)
        P[ ( size_t(j) * K + k ) * kMacePanel + c ] = W[ size_t(k) * n + j * kMacePanel + c ];
      return P;
    }

    // ---------------------------------------------------------------- reader

    namespace tmace_details
    {
      struct Tensor
      {
        std::vector<double> f;
        std::vector<int64_t> i;
        std::vector<int64_t> shape;
        bool is_int = false;
        inline size_t size() const { return is_int ? i.size() : f.size(); }
      };

      struct File
      {
        std::string path;
        YAML::Node header;
        std::string data;               // tensor bytes
        [[noreturn]] void fail(const std::string& msg) const { throw std::runtime_error( "MACE model " + path + ": " + msg ); }

        Tensor tensor(const std::string& name) const
        {
          const YAML::Node t = header[name];
          if( !t || !t.IsMap() ) fail( "missing tensor '" + name + "'" );
          Tensor out;
          const std::string dt = t["dtype"].as<std::string>();
          out.shape = t["shape"].as< std::vector<int64_t> >();
          const auto ofs = t["data_offsets"].as< std::vector<uint64_t> >();
          if( ofs.size() != 2 || ofs[1] < ofs[0] || ofs[1] > data.size() ) fail( "bad data offsets of tensor '" + name + "'" );
          size_t n = 1;
          for(auto s : out.shape) n *= size_t(s);
          const char* p = data.data() + ofs[0];
          const size_t nb = ofs[1] - ofs[0];
          auto expect = [&](size_t es) { if( nb != n * es ) fail( "tensor '" + name + "' has " + std::to_string(nb) + " bytes for " + std::to_string(n) + " values of " + dt ); };
          if( dt == "F64" ) { expect(8); out.f.resize(n); std::memcpy( out.f.data(), p, nb ); }
          else if( dt == "F32" ) { expect(4); out.f.resize(n); for(size_t k=0;k<n;k++) { float x; std::memcpy(&x, p+4*k, 4); out.f[k] = x; } }
          else if( dt == "I64" ) { expect(8); out.is_int = true; out.i.resize(n); std::memcpy( out.i.data(), p, nb ); }
          else if( dt == "I32" ) { expect(4); out.is_int = true; out.i.resize(n); for(size_t k=0;k<n;k++) { int32_t x; std::memcpy(&x, p+4*k, 4); out.i[k] = x; } }
          else fail( "tensor '" + name + "' has unsupported dtype " + dt );
          return out;
        }
      };

      static inline bool has(const YAML::Node& n, const char* k) { return n.IsMap() && n[k] && !n[k].IsNull(); }

      // a JSON boolean, or a number (nonzero: true)
      static inline bool flag(const YAML::Node& n)
      {
        if( !n || n.IsNull() ) return false;
        bool b = false;
        if( YAML::convert<bool>::decode( n, b ) ) return b;
        return n.as<double>() != 0.0;
      }

      static inline MaceIrreps irreps(const YAML::Node& n)
      {
        MaceIrreps ir;
        for(const auto& b : n) ir.add( b[0].as<int>(), b[1].as<int>(), b[2].as<int>() );
        return ir;
      }

      static inline int act_code(const YAML::Node& a, int& code, double& cst)
      {
        if( !a || a.IsNull() ) { code = -1; cst = 1.0; return 0; }
        const std::string f = a["fn"].as<std::string>();
        cst = has(a, "cst") ? a["cst"].as<double>() : 1.0;
        if( f == "silu" ) code = MACE_ACT_SILU;
        else if( f == "tanh" ) code = MACE_ACT_TANH;
        else if( f == "abs" ) code = MACE_ACT_ABS;
        else if( f == "sigmoid" ) code = MACE_ACT_SIGMOID;
        else if( f == "identity" || f == "none" ) code = MACE_ACT_ID;
        else return -1;
        return 0;
      }
    }

    // Reads and checks a .tmace file. head: name of the head to keep (multi-head files), empty for the default.
    static inline MaceProgram read_tmace(const std::string& path, const std::string& head_name = "")
    {
      using namespace tmace_details;
      File F;
      F.path = path;
      std::ifstream is( path, std::ios::binary );
      if( !is ) F.fail( "cannot open file" );
      uint64_t n = 0;
      unsigned char nb[8];
      if( !is.read( reinterpret_cast<char*>(nb), 8 ) ) F.fail( "not a safetensors file" );
      for(int k=7;k>=0;k--) n = ( n << 8 ) | nb[k];
      if( n == 0 || n > ( uint64_t(1) << 31 ) ) F.fail( "not a safetensors file (header size)" );
      std::string hjson( n, '\0' );
      if( !is.read( hjson.data(), n ) ) F.fail( "truncated header" );
      F.data.assign( std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>() );
      try { F.header = YAML::Load( hjson ); }
      catch( const YAML::Exception& e ) { F.fail( std::string("cannot parse the safetensors header: ") + e.what() ); }
      if( !F.header["__metadata__"] || !F.header["__metadata__"]["turbomace"] ) F.fail( "no TurboMACE program (not written by turbomace-export)" );
      YAML::Node prog;
      try { prog = YAML::Load( F.header["__metadata__"]["turbomace"].as<std::string>() ); }
      catch( const YAML::Exception& e ) { F.fail( std::string("cannot parse the program: ") + e.what() ); }

      const int version = prog["format_version"].as<int>();
      if( version < 1 || version > 2 ) F.fail( "format version " + std::to_string(version) + " is not supported (1 or 2)" );
      const YAML::Node meta = prog["meta"];
      MaceProgram P;
      P.model_class = has(meta, "model_class") ? meta["model_class"].as<std::string>() : "";
      P.atomic_numbers = meta["atomic_numbers"].as< std::vector<int> >();
      P.r_max = meta["r_max"].as<double>();
      P.sh_lmax = meta["sh_lmax"].as<int>();
      P.num_interactions = has(meta, "num_interactions") ? meta["num_interactions"].as<int>() : 0;
      P.head = has(meta, "head") ? meta["head"].as<std::string>() : "";
      if( P.sh_lmax < 0 || P.sh_lmax > kMaceMaxL ) F.fail( "sh_lmax " + std::to_string(P.sh_lmax) + " above " + std::to_string(kMaceMaxL) );
      if( has(meta, "sh_frame") && meta["sh_frame"].as<std::string>() != "xyz" ) F.fail( "edge harmonics frame " + meta["sh_frame"].as<std::string>() + " (polar models) is not supported" );
      if( has(meta, "polar") ) F.fail( "polar (long-range electrostatic) models are not supported" );
      if( has(meta, "embedding") ) F.fail( "models with charge / spin input features (joint embedding) are not supported" );
      if( has(meta, "program_heads") && meta["program_heads"].size() > 1 ) F.fail( "programs with several heads are not supported yet: export one head" );
      if( !head_name.empty() && head_name != P.head ) F.fail( "head '" + head_name + "' requested, the file holds head '" + P.head + "'" );
      const int ne = P.n_el();
      if( ne <= 0 ) F.fail( "no elements" );

      // values
      std::map<std::string, int> vid;
      auto new_value = [&](const std::string& name, int kind) -> int
      {
        if( vid.count(name) ) F.fail( "value '" + name + "' produced twice" );
        MaceValue v; v.name = name; v.kind = kind;
        vid[name] = int( P.values.size() );
        P.values.push_back( v );
        return int( P.values.size() ) - 1;
      };
      { const int r = new_value( "r", MACE_EDGE ); P.values[r].width = 1; P.values[r].local = false; P.values[r].needs_grad = true; }
      { const int y = new_value( "Y", MACE_EDGE ); P.values[y].width = P.nY(); P.values[y].local = false; P.values[y].needs_grad = true; }
      auto value_of = [&](const std::string& name) -> int
      {
        const auto it = vid.find( name );
        if( it == vid.end() ) F.fail( "value '" + name + "' used before it is produced" );
        return it->second;
      };
      auto weight = [&](const YAML::Node& params, const std::string& role, bool integer = false) -> Tensor
      {
        if( !has(params, role.c_str()) ) F.fail( "missing parameter '" + role + "'" );
        Tensor t = F.tensor( params[role].as<std::string>() );
        if( t.is_int != integer ) F.fail( "parameter '" + role + "' has the wrong type" );
        return t;
      };
      auto act = [&](const YAML::Node& a, int& code, double& cst)
      {
        if( act_code( a, code, cst ) != 0 ) F.fail( "unknown activation " + a["fn"].as<std::string>() );
      };
      auto node_value = [&](int id) -> const MaceValue&
      {
        if( P.values[id].kind != MACE_NODE ) F.fail( "value '" + P.values[id].name + "' is not a node value" );
        return P.values[id];
      };
      auto radial_basis = [&](const YAML::Node& a, MaceRadialBasis& rb)
      {
        const YAML::Node b = a["basis"], c = a["cutoff"], t = a["transform"];
        const std::string bt = b["type"].as<std::string>();
        if( bt == "bessel" ) { rb.basis = 0; rb.bw = b["w"].as< std::vector<double> >(); rb.prefactor = b["prefactor"].as<double>(); rb.nbasis = int( rb.bw.size() ); }
        else if( bt == "gaussian" ) { rb.basis = 1; rb.bw = b["w"].as< std::vector<double> >(); rb.gcoeff = b["coeff"].as<double>(); rb.nbasis = int( rb.bw.size() ); }
        else if( bt == "chebyshev" ) { rb.basis = 2; rb.nbasis = b["n"].as<int>(); }
        else F.fail( "unknown radial basis " + bt );
        rb.cut_rmax = c["r_max"].as<double>();
        rb.cut_p = c["p"].as<int>();
        const std::string tt = t["type"].as<std::string>();
        if( tt == "none" ) rb.transform = 0;
        else if( tt == "agnesi" ) { rb.transform = 1; rb.tq = t["q"].as<double>(); rb.tp = t["p"].as<double>(); rb.ta = t["a"].as<double>(); }
        else if( tt == "soft" ) { rb.transform = 2; rb.talpha = t["alpha"].as<double>(); }
        else F.fail( "unknown radial transform " + tt );
        if( rb.transform != 0 )
        {
          rb.radii = t["radii"].as< std::vector<double> >();
          if( int(rb.radii.size()) != ne ) F.fail( "radial transform radii: one per element expected" );
        }
        rb.apply_cutoff = flag( a["apply_cutoff"] );
      };
      auto dense = [&](const Tensor& w, const std::string& what) -> MaceDense
      {
        if( w.shape.size() != 2 ) F.fail( what + ": weight matrix expected" );
        MaceDense d; d.nin = int( w.shape[0] ); d.nout = int( w.shape[1] ); d.w = w.f;
        d.wt.resize( d.w.size() );
        for(int i=0;i<d.nin;i++) for(int o=0;o<d.nout;o++) d.wt[ size_t(o) * d.nin + i ] = d.w[ size_t(i) * d.nout + o ];
        d.wp = mace_pack_panels( d.w, d.nin, d.nout );
        d.wtp = mace_pack_panels( d.wt, d.nout, d.nin );
        return d;
      };

      for(const auto& on : prog["ops"])
      {
        const std::string k = on["op"].as<std::string>();
        const YAML::Node a = on["attrs"], prm = on["params"];
        MaceOp op;
        int kind = -1;
        for(int q=0;q<MACE_NOPS;q++) if( k == mace_op_name(q) ) kind = q;
        if( kind < 0 ) F.fail( "op '" + k + "' is not supported (polar, field, LES and per-atom input models are not)" );
        op.kind = kind;
        for(const auto& x : on["inputs"]) op.in.push_back( value_of( x.as<std::string>() ) );
        const std::string out_name = on["output"].as<std::string>();
        const int nin = int( op.in.size() );
        auto need_inputs = [&](int m) { if( nin != m ) F.fail( k + ": " + std::to_string(m) + " inputs expected" ); };
        int out_kind = MACE_NODE;
        MaceIrreps out_ir;
        int out_width = 0;

        switch( kind )
        {
          case MACE_EMBED:
          {
            need_inputs(0);
            op.ir_out = irreps( a["irreps_out"] );
            if( op.ir_out.nblocks() != 1 || op.ir_out.l[0] != 0 ) F.fail( "embed: one scalar block expected" );
            const Tensor t = weight( prm, "table" );
            if( t.size() != size_t(ne) * op.ir_out.dim ) F.fail( "embed: table size" );
            op.table = t.f;
            out_ir = op.ir_out;
          } break;

          case MACE_LINEAR: case MACE_ELEM_LINEAR:
          {
            need_inputs(1);
            op.ir_in = irreps( a["irreps_in"] ); op.ir_out = irreps( a["irreps_out"] );
            if( node_value( op.in[0] ).ir.dim != op.ir_in.dim ) F.fail( k + ": input irreps do not match " + P.values[op.in[0]].name );
            const YAML::Node paths = a["paths"];
            op.n_w = kind == MACE_ELEM_LINEAR ? ne : 1;
            for(size_t j=0;j<paths.size();j++)
            {
              const int bi = paths[j][0].as<int>(), bo = paths[j][1].as<int>();
              if( bi < 0 || bi >= op.ir_in.nblocks() || bo < 0 || bo >= op.ir_out.nblocks() || op.ir_in.l[bi] != op.ir_out.l[bo] ) F.fail( k + ": bad path" );
              const Tensor w = weight( prm, "w" + std::to_string(j) );
              if( w.size() != size_t(op.n_w) * op.ir_in.mul[bi] * op.ir_out.mul[bo] ) F.fail( k + ": weight size of path " + std::to_string(j) );
              op.path_in.push_back( bi ); op.path_out.push_back( bo ); op.pw.push_back( w.f );
            }
            if( has(a, "bias_blocks") )
              for(const auto& bo : a["bias_blocks"])
              {
                const int b = bo.as<int>();
                if( b < 0 || b >= op.ir_out.nblocks() || op.ir_out.l[b] != 0 ) F.fail( k + ": bias on a non-scalar block" );
                const Tensor t = weight( prm, "b" + std::to_string(b) );
                if( t.size() != size_t(op.ir_out.mul[b]) ) F.fail( k + ": bias size" );
                op.bias_block.push_back( b ); op.bias.push_back( t.f );
              }
            out_ir = op.ir_out;
          } break;

          case MACE_RADIAL:
          {
            radial_basis( a, op.rb );
            op.n_out = a["n_out"].as<int>();
            if( !has(a, "groups") ) F.fail( "radial: no MLP groups" );
            int g = 0;
            for(const auto& gn : a["groups"])
            {
              MaceRadialGroup G;
              G.col = gn["col"].as<int>(); G.ncol = gn["ncol"].as<int>();
              G.tanh_sq = gn["post"].as<std::string>() == "tanh_sq";
              G.pair = has(gn, "pair_inputs") && flag( gn["pair_inputs"] );
              const std::string gp = "g" + std::to_string(g) + "_";
              if( G.pair )
              {
                const Tensor s = weight( prm, gp + "src" ), t = weight( prm, gp + "tgt" );
                if( s.shape.size() != 2 || t.shape.size() != 2 || s.shape[0] != ne || t.shape[0] != ne ) F.fail( "radial: pair input tables" );
                G.src = s.f; G.tgt = t.f; G.src_w = int( s.shape[1] ); G.tgt_w = int( t.shape[1] );
              }
              const YAML::Node acts = gn["acts"];
              int width = op.rb.nbasis + G.src_w + G.tgt_w;
              for(size_t j=0;j<acts.size();j++)
              {
                const std::string js = std::to_string(j);
                MaceDense d = dense( weight( prm, gp + "w" + js ), "radial layer" );
                if( d.nin != width ) F.fail( "radial: layer " + js + " input width" );
                act( acts[j], d.act, d.cst );
                if( has(gn, "bias") && flag( gn["bias"][j] ) ) d.b = weight( prm, gp + "b" + js ).f;
                if( has(gn, "ln_eps") && !gn["ln_eps"][j].IsNull() )
                {
                  d.ln_eps = gn["ln_eps"][j].as<double>();
                  d.lng = weight( prm, gp + "lng" + js ).f; d.lnb = weight( prm, gp + "lnb" + js ).f;
                }
                width = d.nout;
                G.layers.push_back( d );
              }
              if( width != G.ncol || G.col < 0 || G.col + G.ncol > op.n_out ) F.fail( "radial: group columns" );
              op.groups.push_back( G );
              ++ g;
            }
            out_kind = MACE_EDGE; out_width = op.n_out;
          } break;

          case MACE_EDGE_MLP:
          {
            need_inputs(3);
            radial_basis( a, op.rb );
            op.n_out = a["n_out"].as<int>();
            op.mlp_rmax = a["r_max"].as<double>();
            const YAML::Node acts = a["acts"];
            for(size_t j=0;j<acts.size();j++)
            {
              MaceDense d = dense( weight( prm, j == 0 ? std::string("w_r") : "w" + std::to_string(j) ), "edge_mlp layer" );
              act( acts[j], d.act, d.cst );
              op.mlp.push_back( d );
            }
            if( op.mlp.empty() || op.mlp[0].nin != op.rb.nbasis || op.mlp.back().nout != op.n_out ) F.fail( "edge_mlp: layer sizes" );
            for(int q : { 1, 2 })
            {
              const MaceValue& v = node_value( op.in[q] );
              if( v.ir.nblocks() != 1 || v.ir.l[0] != 0 || v.width != op.mlp[0].nout ) F.fail( "edge_mlp: node inputs must be scalars of the first layer width" );
            }
            out_kind = MACE_EDGE; out_width = op.n_out;
          } break;

          case MACE_ZBL:
          {
            const auto c = a["c"].as< std::vector<double> >();
            if( c.size() != 4 ) F.fail( "zbl: 4 coefficients expected" );
            for(int q=0;q<4;q++) op.zc[q] = c[q];
            op.zradii = a["radii"].as< std::vector<double> >();
            op.zZ = a["Z"].as< std::vector<double> >();
            if( int(op.zradii.size()) != ne || int(op.zZ.size()) != ne ) F.fail( "zbl: one radius and Z per element expected" );
            op.a_exp = a["a_exp"].as<double>(); op.a_pref = a["a_prefactor"].as<double>(); op.zp = a["p"].as<int>();
            out_ir.add( 1, 0, 1 );
          } break;

          case MACE_CONV:
          {
            need_inputs(3);
            op.ir_in = irreps( a["irreps_in"] ); op.ir_out = irreps( a["irreps_out"] );
            if( node_value( op.in[0] ).ir.dim != op.ir_in.dim ) F.fail( "conv: input irreps" );
            if( op.in[1] != kMaceY ) F.fail( "conv: second input must be Y" );
            if( P.values[op.in[2]].kind != MACE_EDGE ) F.fail( "conv: third input must be edge weights" );
            int j = 0;
            for(const auto& x : a["instructions"])
            {
              MaceConvIns I;
              I.in_block = x["in_block"].as<int>(); I.out_block = x["out_block"].as<int>();
              I.sh_off = x["sh_off"].as<int>(); I.w_off = x["w_off"].as<int>();
              I.sh_l = has(x, "sh_l") ? x["sh_l"].as<int>() : int( std::lround( std::sqrt( double(I.sh_off) ) ) );
              if( I.in_block < 0 || I.in_block >= op.ir_in.nblocks() || I.out_block < 0 || I.out_block >= op.ir_out.nblocks() ) F.fail( "conv: instruction blocks" );
              const int C = op.ir_in.mul[I.in_block];
              if( op.ir_out.mul[I.out_block] != C ) F.fail( "conv: instruction multiplicities" );
              if( I.sh_off != I.sh_l * I.sh_l || I.sh_l > P.sh_lmax ) F.fail( "conv: instruction harmonic" );
              if( I.w_off < 0 || I.w_off + C > P.values[op.in[2]].width ) F.fail( "conv: instruction weight columns" );
              const Tensor idx = weight( prm, "cg_idx" + std::to_string(j), true );
              const Tensor val = weight( prm, "cg_val" + std::to_string(j) );
              if( idx.size() != 3 * val.size() ) F.fail( "conv: CG table sizes" );
              const int d1 = 2 * op.ir_in.l[I.in_block] + 1, d2 = 2 * I.sh_l + 1, d3 = 2 * op.ir_out.l[I.out_block] + 1;
              for(size_t e=0;e<val.size();e++)
              {
                const int M = int( idx.i[3*e] ), m1 = int( idx.i[3*e+1] ), m2 = int( idx.i[3*e+2] );
                if( M < 0 || M >= d3 || m1 < 0 || m1 >= d1 || m2 < 0 || m2 >= d2 ) F.fail( "conv: CG index out of range" );
                I.mo.push_back( M ); I.m1.push_back( m1 ); I.m2.push_back( m2 ); I.val.push_back( val.f[e] );
              }
              op.ins.push_back( I );
              ++ j;
            }
            out_ir = op.ir_out;
          } break;

          case MACE_EDGE_SUM:
          {
            need_inputs(1);
            if( P.values[op.in[0]].kind != MACE_EDGE ) F.fail( "edge_sum: edge input expected" );
            op.col = a["col"].as<int>();
            if( op.col < 0 || op.col >= P.values[op.in[0]].width ) F.fail( "edge_sum: column" );
            out_ir.add( 1, 0, 1 );
          } break;

          case MACE_NODE_DIV:
          {
            need_inputs(2);
            op.a = a["a"].as<double>(); op.b = a["b"].as<double>();
            if( node_value( op.in[1] ).width != 1 ) F.fail( "node_div: the divisor must be a node scalar" );
            out_ir = node_value( op.in[0] ).ir;
          } break;

          case MACE_ADD:
          {
            need_inputs(2);
            const MaceIrreps& x = node_value( op.in[0] ).ir;
            const MaceIrreps& y = node_value( op.in[1] ).ir;
            if( x.mul != y.mul || x.l != y.l ) F.fail( "add: irreps differ" );
            out_ir = x;
          } break;

          case MACE_ACT:
          {
            need_inputs(1);
            act( a, op.fn, op.cst );
            out_ir = node_value( op.in[0] ).ir;
          } break;

          case MACE_GATE:
          {
            need_inputs(1);
            op.ir_in = irreps( a["irreps_in"] ); op.ir_out = irreps( a["irreps_out"] );
            if( node_value( op.in[0] ).ir.dim != op.ir_in.dim ) F.fail( "gate: input irreps" );
            op.n_scalars = a["n_scalars"].as<int>();
            act( a["act_scalars"], op.act_s, op.cst_s );
            act( a["act_gates"], op.act_g, op.cst_g );
            for(const auto& g : a["gated"]) { op.gated.push_back( g[0].as<int>() ); op.gated.push_back( g[1].as<int>() ); op.gated.push_back( g[2].as<int>() ); }
            out_ir = op.ir_out;
          } break;

          case MACE_SYMCON:
          {
            need_inputs(1);
            op.ir_in = irreps( a["irreps_in"] ); op.ir_out = irreps( a["irreps_out"] );
            if( node_value( op.in[0] ).ir.dim != op.ir_in.dim ) F.fail( "symcon: input irreps" );
            op.agnostic = flag( a["agnostic"] );
            op.C = op.ir_in.mul[0];
            op.n_comp = 0;
            for(int b=0;b<op.ir_in.nblocks();b++) { if( op.ir_in.mul[b] != op.C ) F.fail( "symcon: input blocks of different multiplicities" ); op.n_comp += 2 * op.ir_in.l[b] + 1; }
            if( has(a, "n_comp") && a["n_comp"].as<int>() != op.n_comp ) F.fail( "symcon: n_comp" );
            int j = 0;
            for(const auto& bn : a["blocks"])
            {
              MaceSymBlock B;
              B.L = bn["L"].as<int>(); B.corr = bn["correlation"].as<int>(); B.n_mono = bn["n_mono"].as<int>();
              const std::string js = std::to_string(j);
              const Tensor mono = weight( prm, "mono" + js, true ), uidx = weight( prm, "uidx" + js, true );
              const Tensor uval = weight( prm, "uval" + js ), w = weight( prm, "w" + js );
              if( mono.shape.size() != 2 || mono.shape[0] != B.n_mono ) F.fail( "symcon: monomial table" );
              B.corr = int( mono.shape[1] );
              for(auto c : mono.i) { if( c >= op.n_comp ) F.fail( "symcon: monomial component" ); B.mono.push_back( int(c) ); }
              if( w.shape.size() != 3 || w.shape[2] != op.C ) F.fail( "symcon: weight shape" );
              B.n_w = int( w.shape[0] ); B.K = int( w.shape[1] ); B.w = w.f;
              if( !op.agnostic && B.n_w != ne ) F.fail( "symcon: one weight set per element expected" );
              if( uidx.size() != 3 * uval.size() ) F.fail( "symcon: U table sizes" );
              if( j >= op.ir_out.nblocks() || op.ir_out.l[j] != B.L || op.ir_out.mul[j] != op.C ) F.fail( "symcon: output block " + js );
              for(size_t e=0;e<uval.size();e++)
              {
                const int M = int( uidx.i[3*e] ), mo = int( uidx.i[3*e+1] ), K = int( uidx.i[3*e+2] );
                if( M < 0 || M > 2 * B.L || mo < 0 || mo >= B.n_mono || K < 0 || K >= B.K ) F.fail( "symcon: U index out of range" );
                B.u_M.push_back( M ); B.u_mono.push_back( mo ); B.u_K.push_back( K ); B.uval.push_back( uval.f[e] );
              }
              op.sym.push_back( B );
              ++ j;
            }
            if( int(op.sym.size()) != op.ir_out.nblocks() ) F.fail( "symcon: one block per output irrep expected" );
            out_ir = op.ir_out;
          } break;

          case MACE_ENERGY:
          {
            if( has(a, "n_heads") ) F.fail( "energy: several heads are not supported yet" );
            op.scale = a["scale"].as<double>(); op.shift = a["shift"].as<double>();
            op.n_scaled = has(a, "n_scaled") ? a["n_scaled"].as<int>() : nin;
            op.e0 = weight( prm, "e0" ).f;
            if( int(op.e0.size()) != ne ) F.fail( "energy: one e0 per element expected" );
            for(int q=0;q<nin;q++) if( node_value( op.in[q] ).width != 1 ) F.fail( "energy: inputs must be node scalars" );
            if( P.energy_op >= 0 ) F.fail( "several energy ops" );
            P.energy_op = int( P.ops.size() );
            out_ir.add( 1, 0, 1 );
          } break;
        }

        const int o = new_value( out_name, out_kind );
        MaceValue& v = P.values[o];
        v.producer = int( P.ops.size() );
        if( out_kind == MACE_NODE ) { v.ir = out_ir; v.width = out_ir.dim; }
        else v.width = out_width;
        // dependence on the geometry
        bool loc = out_kind == MACE_NODE, ng = false;
        if( kind == MACE_RADIAL || kind == MACE_EDGE_MLP || kind == MACE_ZBL || kind == MACE_CONV || kind == MACE_EDGE_SUM ) loc = false;
        for(int x : op.in) { loc = loc && P.values[x].local; ng = ng || P.values[x].needs_grad; }
        if( kind == MACE_RADIAL || kind == MACE_ZBL || kind == MACE_EDGE_MLP ) ng = true;   // implicit input r
        v.local = loc;
        v.needs_grad = ng;
        if( kind == MACE_CONV ) P.values[op.in[0]].sender_read = true;
        if( kind == MACE_EDGE_MLP ) P.values[op.in[1]].sender_read = true;
        op.out = o;
        P.ops.push_back( std::move(op) );
      }
      if( P.energy_op < 0 || P.energy_op != int(P.ops.size()) - 1 ) F.fail( "the program must end with its energy op" );
      return P;
    }

  }
}

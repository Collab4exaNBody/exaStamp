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

// Host side of the ACE engine: an atomic cluster expansion in its C-tilde form (AceModel), read from a PACE .yace
// (YAML) or .ace (text) file, and the flat tables of the kernels built from it (build_ace_tables, ace_tables.h).
// Readers and builder throw std::runtime_error with a message naming the offending entry.
//
// Supported: radial bases ChebExpCos, ChebPow, SBessel; core repulsion (prehc, lambdahc); inner cutoff 'density'
// (energy cutoff on rho_core) or 'distance' (rcut_in, dcut_in); FinnisSinclair / FinnisSinclairShiftedScaled
// embeddings with any number of densities. Not supported: ZBL inner cutoff, ACE.jl radial bases, B-basis .yaml files
// (convert them to .yace with pace_yaml2yace).

#include <exaStamp/mlip_utils/ace/ace_tables.h>
#include <exaStamp/mlip_utils/ace/ace_math.h>

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace exaStamp
{
  namespace mlip_ace
  {
    struct AceModelBond
    {
      std::string radbasename = "ChebExpCos";
      std::string inner_type = "density";
      int nradbase = 0, nradmax = 0, lmax = 0;
      double lambda = 0.0, rcut = 0.0, dcut = 0.0, rcut_in = 0.0, dcut_in = 0.0, prehc = 0.0, lambdahc = 0.0;
      std::vector<double> crad;   // [nradmax][lmax+1][nradbase]
    };

    struct AceModelEmbedding
    {
      int ndensity = 1;
      std::vector<double> fs;     // [w_0, m_0, w_1, m_1 ...]
      std::string npoti = "FinnisSinclair";
      double rho_cut = 0.0, drho_cut = 0.0;
    };

    struct AceModelFunction
    {
      int rank = 0, ndens = 1, nrow = 0;
      std::vector<int> mus, ns, ls, ms;    // ms: [nrow][rank]
      std::vector<double> ct;              // [nrow][ndens]
    };

    struct AceModel
    {
      std::vector<std::string> elements;
      std::vector<double> e0;
      double spacing = 0.001;              // deltaSplineBins
      std::vector<AceModelEmbedding> emb;  // [nel]
      std::vector<AceModelBond> bonds;     // [nel][nel]
      std::vector< std::vector<AceModelFunction> > funcs;   // [nel] functions of central element mu
    };

    template<class... T> [[noreturn]] inline void ace_fail(const T&... msg)
    {
      std::ostringstream oss;
      ( oss << ... << msg );
      throw std::runtime_error( oss.str() );
    }

    // ---------------------------------------------------------------- .yace (YAML)

    inline YAML::Node ace_req(const YAML::Node& n, const char* key, const std::string& where)
    {
      const YAML::Node x = n[key];
      if( !x ) ace_fail(where, ": missing '", key, "'");
      return x;
    }

    inline AceModel read_yace( const std::string& path )
    {
      YAML::Node root;
      try { root = YAML::LoadFile( path ); }
      catch( const YAML::Exception& e ) { ace_fail("cannot read model file: ", e.what()); }
      AceModel M;
      M.elements = ace_req(root, "elements", "model").as< std::vector<std::string> >();
      const int nel = M.elements.size();
      if( nel == 0 ) ace_fail("no element");
      M.e0 = ace_req(root, "E0", "model").as< std::vector<double> >();
      if( int(M.e0.size()) != nel ) ace_fail("E0 has ", M.e0.size(), " values for ", nel, " elements");
      M.spacing = ace_req(root, "deltaSplineBins", "model").as<double>();
      const YAML::Node emb = ace_req(root, "embeddings", "model");
      M.emb.resize( nel );
      for(int mu=0;mu<nel;mu++)
      {
        const YAML::Node e = emb[mu];
        const std::string w = "embeddings." + std::to_string(mu);
        if( !e ) ace_fail(w, ": missing");
        AceModelEmbedding& E = M.emb[mu];
        E.ndensity = ace_req(e, "ndensity", w).as<int>();
        E.fs = ace_req(e, "FS_parameters", w).as< std::vector<double> >();
        E.npoti = ace_req(e, "npoti", w).as<std::string>();
        E.rho_cut = ace_req(e, "rho_core_cutoff", w).as<double>();
        E.drho_cut = ace_req(e, "drho_core_cutoff", w).as<double>();
      }
      const YAML::Node bonds = ace_req(root, "bonds", "model");
      if( !bonds.IsMap() || int(bonds.size()) != nel * nel ) ace_fail("bonds: expected every ordered element pair");
      M.bonds.resize( nel * nel );
      std::vector<bool> seen( nel * nel, false );
      for(const auto& kv : bonds)
      {
        const auto key = kv.first.as< std::vector<int> >();
        if( key.size() != 2 || key[0] < 0 || key[0] >= nel || key[1] < 0 || key[1] >= nel ) ace_fail("bonds: bad key");
        const int bi = key[0] * nel + key[1];
        if( seen[bi] ) ace_fail("bonds: duplicate pair");
        seen[bi] = true;
        const YAML::Node n = kv.second;
        const std::string w = "bonds [" + std::to_string(key[0]) + "," + std::to_string(key[1]) + "]";
        AceModelBond& B = M.bonds[bi];
        B.radbasename = ace_req(n, "radbasename", w).as<std::string>();
        B.nradmax = ace_req(n, "nradmax", w).as<int>();
        B.lmax = ace_req(n, "lmax", w).as<int>();
        B.nradbase = ace_req(n, "nradbasemax", w).as<int>();
        const auto rp = ace_req(n, "radparameters", w).as< std::vector<double> >();
        B.lambda = rp.empty() ? 0.0 : rp[0];
        B.rcut = ace_req(n, "rcut", w).as<double>();
        B.dcut = ace_req(n, "dcut", w).as<double>();
        if( n["prehc"] ) B.prehc = n["prehc"].as<double>();
        if( n["lambdahc"] ) B.lambdahc = n["lambdahc"].as<double>();
        if( n["rcut_in"] ) B.rcut_in = n["rcut_in"].as<double>();
        if( n["dcut_in"] ) B.dcut_in = n["dcut_in"].as<double>();
        if( n["inner_cutoff_type"] ) B.inner_type = n["inner_cutoff_type"].as<std::string>();
        if( B.nradmax < 1 || B.nradbase < 1 || B.lmax < 0 ) ace_fail(w, ": invalid sizes");
        const auto rc3 = ace_req(n, "radcoefficients", w).as< std::vector< std::vector< std::vector<double> > > >();
        if( int(rc3.size()) != B.nradmax ) ace_fail(w, ": radcoefficients: wrong radial dimension");
        for(int nn=0;nn<B.nradmax;nn++)
        {
          if( int(rc3[nn].size()) != B.lmax + 1 ) ace_fail(w, ": radcoefficients: wrong angular dimension");
          for(int l=0;l<=B.lmax;l++)
          {
            if( int(rc3[nn][l].size()) != B.nradbase ) ace_fail(w, ": radcoefficients: wrong base dimension");
            B.crad.insert( B.crad.end(), rc3[nn][l].begin(), rc3[nn][l].end() );
          }
        }
      }
      const YAML::Node funcs = ace_req(root, "functions", "model");
      M.funcs.resize( nel );
      for(int mu=0;mu<nel;mu++)
      {
        const YAML::Node fl = funcs[mu];
        const std::string wb = "functions." + std::to_string(mu);
        if( !fl || !fl.IsSequence() || fl.size() == 0 ) ace_fail(wb, ": expected a list of functions");
        for(size_t fi=0;fi<fl.size();fi++)
        {
          const YAML::Node f = fl[fi];
          const std::string w = wb + "[" + std::to_string(fi) + "]";
          if( ace_req(f, "mu0", w).as<int>() != mu ) ace_fail(w, ": mu0 does not match the element");
          AceModelFunction F;
          F.ndens = ace_req(f, "ndensity", w).as<int>();
          F.rank = ace_req(f, "rank", w).as<int>();
          F.nrow = ace_req(f, "num_ms_combs", w).as<int>();
          F.mus = ace_req(f, "mus", w).as< std::vector<int> >();
          F.ns = ace_req(f, "ns", w).as< std::vector<int> >();
          F.ls = ace_req(f, "ls", w).as< std::vector<int> >();
          F.ms = ace_req(f, "ms_combs", w).as< std::vector<int> >();
          F.ct = ace_req(f, "ctildes", w).as< std::vector<double> >();
          M.funcs[mu].push_back( std::move(F) );
        }
      }
      return M;
    }

    // ---------------------------------------------------------------- .ace (text, ML-PACE ACECTildeBasisSet::load)

    // whitespace-token scanner with the semantics of the fscanf patterns of ML-PACE
    struct AceTextScanner
    {
      std::string s;
      size_t p = 0;
      void ws() { while( p < s.size() && std::isspace( (unsigned char) s[p] ) ) ++ p; }
      bool at(const char* lit) { ws(); const size_t n = std::char_traits<char>::length( lit ); return s.compare( p, n, lit ) == 0; }
      // literal with its own internal spaces matching any whitespace
      void lit(const char* l, const char* what)
      {
        for(const char* c=l; *c; ++c)
        {
          if( std::isspace( (unsigned char) *c ) ) { ws(); continue; }
          if( c == l ) ws();
          if( p >= s.size() || s[p] != *c ) ace_fail(".ace: expected '", l, "' (", what, ")");
          ++ p;
        }
      }
      std::string word(const char* what)
      {
        ws();
        const size_t b = p;
        while( p < s.size() && !std::isspace( (unsigned char) s[p] ) ) ++ p;
        if( b == p ) ace_fail(".ace: unexpected end of file (", what, ")");
        return s.substr( b, p - b );
      }
      double num(const char* what)
      {
        const std::string w = word( what );
        char* e = nullptr;
        const double v = std::strtod( w.c_str(), &e );
        if( e == w.c_str() || *e != '\0' ) ace_fail(".ace: '", w, "' is not a number (", what, ")");
        return v;
      }
      int n_central(const char* what)
      {
        const std::string w = word( what );
        char* e = nullptr;
        const long v = std::strtol( w.c_str(), &e, 10 );
        if( e == w.c_str() || *e != '\0' ) ace_fail(".ace: '", w, "' is not an integer (", what, ")");
        return int( v );
      }
    };

    inline AceModel read_ace( const std::string& path )
    {
      std::ifstream in( path );
      if( !in ) ace_fail("cannot open model file");
      AceTextScanner sc;
      { std::ostringstream oss; oss << in.rdbuf(); sc.s = oss.str(); }
      // header lines (comments) up to nelements=
      {
        const size_t q = sc.s.find( "nelements=" );
        if( q == std::string::npos ) ace_fail(".ace: no 'nelements='");
        sc.p = q;
      }
      AceModel M;
      sc.lit( "nelements=", "nelements" );
      const int nel = sc.n_central( "nelements" );
      if( nel < 1 ) ace_fail(".ace: nelements must be positive");
      sc.lit( "elements:", "elements" );
      for(int mu=0;mu<nel;mu++) M.elements.push_back( sc.word( "elements" ) );
      sc.lit( "lmax=", "lmax" );
      const int lmax = sc.n_central( "lmax" );
      AceModelEmbedding E0;
      if( sc.at( "embedding-function:" ) ) { sc.lit( "embedding-function:", "embedding-function" ); E0.npoti = sc.word( "embedding-function" ); }
      const int nfs = sc.n_central( "FS parameters size" );
      sc.lit( "FS parameters:", "FS parameters" );
      for(int k=0;k<nfs;k++) E0.fs.push_back( sc.num( "FS parameter" ) );
      M.emb.assign( nel, E0 );   // the .ace format has one embedding, for every element
      sc.lit( "core energy-cutoff parameters:", "core energy-cutoff parameters" );
      for(int mu=0;mu<nel;mu++) { M.emb[mu].rho_cut = sc.num( "rho_core_cutoff" ); M.emb[mu].drho_cut = sc.num( "drho_core_cutoff" ); }
      M.e0.assign( nel, 0.0 );
      if( sc.at( "E0:" ) ) { sc.lit( "E0:", "E0" ); for(int mu=0;mu<nel;mu++) M.e0[mu] = sc.num( "E0" ); }
      sc.lit( "radbasename=", "radbasename" );
      const std::string radbasename = sc.word( "radbasename" );
      if( radbasename != "ChebExpCos" && radbasename != "ChebPow" ) ace_fail(".ace: radbasename ", radbasename, " is not supported (ChebExpCos, ChebPow)");
      sc.lit( "nradbase=", "nradbase" );
      const int nradbase = sc.n_central( "nradbase" );
      sc.lit( "nradmax=", "nradmax" );
      const int nradmax = sc.n_central( "nradmax" );
      sc.lit( "cutoffmax=", "cutoffmax" );
      sc.num( "cutoffmax" );
      sc.lit( "deltaSplineBins=", "deltaSplineBins" );
      M.spacing = sc.num( "deltaSplineBins" );
      M.bonds.resize( nel * nel );
      for(auto& B : M.bonds) { B.radbasename = radbasename; B.inner_type = "density"; B.nradbase = nradbase; B.nradmax = nradmax; B.lmax = lmax; }
      sc.lit( "core repulsion parameters:", "core repulsion parameters" );
      for(auto& B : M.bonds) { B.prehc = sc.num( "prehc" ); B.lambdahc = sc.num( "lambdahc" ); }
      sc.lit( "radparameter=", "radparameter" );
      for(auto& B : M.bonds) B.lambda = sc.num( "radparameter" );
      sc.lit( "cutoff=", "cutoff" );
      for(auto& B : M.bonds) B.rcut = sc.num( "cutoff" );
      sc.lit( "dcut=", "dcut" );
      for(auto& B : M.bonds) B.dcut = sc.num( "dcut" );
      sc.lit( "crad=", "crad" );
      for(auto& B : M.bonds)
      {
        B.crad.assign( size_t(nradmax) * ( lmax + 1 ) * nradbase, 0.0 );
        for(int k=0;k<nradbase;k++) for(int n=0;n<nradmax;n++) for(int l=0;l<=lmax;l++)
          B.crad[ ( size_t(n) * ( lmax + 1 ) + l ) * nradbase + k ] = sc.num( "crad" );
      }
      sc.lit( "rankmax=", "rankmax" );
      sc.n_central( "rankmax" );
      sc.lit( "ndensitymax=", "ndensitymax" );
      const int ndens = sc.n_central( "ndensitymax" );
      for(auto& E : M.emb) E.ndensity = ndens;
      sc.lit( "num_c_tilde_max=", "num_c_tilde_max" );
      sc.word( "num_c_tilde_max" );
      sc.lit( "num_ms_combinations_max=", "num_ms_combinations_max" );
      sc.word( "num_ms_combinations_max" );
      M.funcs.resize( nel );
      auto read_func = [&]( int mu_expected )
      {
        AceModelFunction F;
        sc.lit( "ctilde_basis_func:", "ctilde_basis_func" );
        sc.lit( "rank=", "rank" ); F.rank = sc.n_central( "rank" );
        sc.lit( "ndens=", "ndens" ); F.ndens = sc.n_central( "ndens" );
        sc.lit( "mu0=", "mu0" );
        if( sc.n_central( "mu0" ) != mu_expected ) ace_fail(".ace: a basis function of element ", mu_expected, " has another mu0");
        if( F.rank < 1 || F.ndens < 1 ) ace_fail(".ace: invalid rank or ndens");
        sc.lit( "mu=(", "mu" ); for(int r=0;r<F.rank;r++) F.mus.push_back( sc.n_central( "mu" ) ); sc.lit( ")", "mu" );
        sc.lit( "n=(", "n" ); for(int r=0;r<F.rank;r++) F.ns.push_back( sc.n_central( "n" ) ); sc.lit( ")", "n" );
        sc.lit( "l=(", "l" ); for(int r=0;r<F.rank;r++) F.ls.push_back( sc.n_central( "l" ) ); sc.lit( ")", "l" );
        sc.lit( "num_ms=", "num_ms" ); F.nrow = sc.n_central( "num_ms" );
        for(int row=0;row<F.nrow;row++)
        {
          sc.lit( "<", "ms" );
          for(int r=0;r<F.rank;r++) F.ms.push_back( sc.n_central( "ms" ) );
          sc.lit( ">:", "ms" );
          for(int p=0;p<F.ndens;p++) F.ct.push_back( sc.num( "ctilde" ) );
        }
        M.funcs[mu_expected].push_back( std::move(F) );
      };
      sc.lit( "total_basis_size_rank1:", "total_basis_size_rank1" );
      std::vector<int> n1( nel ), n2( nel );
      for(int mu=0;mu<nel;mu++) n1[mu] = sc.n_central( "total_basis_size_rank1" );
      for(int mu=0;mu<nel;mu++) for(int k=0;k<n1[mu];k++) read_func( mu );
      sc.lit( "total_basis_size:", "total_basis_size" );
      for(int mu=0;mu<nel;mu++) n2[mu] = sc.n_central( "total_basis_size" );
      for(int mu=0;mu<nel;mu++) for(int k=0;k<n2[mu];k++) read_func( mu );
      return M;
    }

    // reads a .yace or an .ace file (by extension)
    inline AceModel read_ace_model( const std::string& path )
    {
      auto ends = [&](const char* e) { const size_t n = std::char_traits<char>::length( e ); return path.size() >= n && path.compare( path.size() - n, n, e ) == 0; };
      if( ends( ".yace" ) ) return read_yace( path );
      if( ends( ".ace" ) ) return read_ace( path );
      if( ends( ".yaml" ) ) ace_fail("B-basis .yaml potentials are not supported: convert to .yace with pace_yaml2yace");
      ace_fail("unknown model file extension (.yace or .ace expected)");
    }

    // ---------------------------------------------------------------- tables

    // spline coefficients [(n+1)][nf][4] of nf functions with values v / derivatives d at the nodes r = h (k+1), k < n
    inline void build_ace_spline(const std::vector<double>& v, const std::vector<double>& d, int n, int nf, double h, double* c)
    {
      std::fill( c, c + size_t(n + 1) * nf * 4, 0.0 );
      for(int k=1;k<=n;k++)
      {
        const bool right = k < n;
        for(int f=0;f<nf;f++)
        {
          const double f0 = v[size_t(k-1)*nf+f], f1 = right ? v[size_t(k)*nf+f] : 0.0;
          const double d0 = d[size_t(k-1)*nf+f] * h, d1 = right ? d[size_t(k)*nf+f] * h : 0.0;
          double* o = c + ( size_t(k) * nf + f ) * 4;
          o[0] = f0;
          o[1] = d0;
          o[2] = 3.0 * ( f1 - f0 ) - d1 - 2.0 * d0;
          o[3] = -2.0 * ( f1 - f0 ) + d1 + d0;
        }
      }
    }

    struct AceBuildOptions
    {
      bool analytic = false;      // radial functions always evaluated directly (debug)
      bool rho_guard = false;     // YE3T: count atoms with rho >= rho_core_cutoff - drho_core_cutoff (one linear density)
      bool strict_real = false;   // YE3T: conjugate monomials must come in pairs with matching coefficients (merged either way)
    };

    // flat tables of a model; summary: one line describing it
    inline std::shared_ptr<AceTables> build_ace_tables( const AceModel& M, const AceBuildOptions& opt, std::string& summary )
    {
      auto T = std::make_shared<AceTables>();
      T->analytic = opt.analytic;
      const int nel = M.elements.size();
      T->elements = M.elements;
      T->nel = nel;
      if( !( M.spacing > 0.0 ) ) ace_fail("deltaSplineBins must be positive");

      // embeddings
      int P = 1;
      for(const auto& E : M.emb) P = std::max( P , E.ndensity );
      if( P > kAceMaxDens ) ace_fail("at most ", kAceMaxDens, " densities");
      T->ndens = P;
      T->e0.assign( M.e0.begin(), M.e0.end() );
      T->emb.assign( nel, 0 );
      T->fs_w.assign( size_t(nel) * P, 0.0 );
      T->fs_m.assign( size_t(nel) * P, 1.0 );
      T->rho_cut.assign( nel, 0.0 );
      T->drho_cut.assign( nel, 0.0 );
      T->rho_lim.assign( nel, std::numeric_limits<double>::infinity() );
      for(int mu=0;mu<nel;mu++)
      {
        const AceModelEmbedding& E = M.emb[mu];
        const std::string w = "embedding of " + M.elements[mu];
        if( E.npoti == "FinnisSinclair" ) T->emb[mu] = kEmbFinnisSinclair;
        else if( E.npoti == "FinnisSinclairShiftedScaled" ) T->emb[mu] = kEmbFinnisSinclairShiftedScaled;
        else ace_fail(w, ": unsupported embedding ", E.npoti);
        if( E.ndensity < 1 || int(E.fs.size()) < 2 * E.ndensity ) ace_fail(w, ": ", E.fs.size(), " FS parameters for ", E.ndensity, " densities");
        for(int p=0;p<E.ndensity;p++) { T->fs_w[mu*P+p] = E.fs[2*p]; T->fs_m[mu*P+p] = E.fs[2*p+1]; }
        if( E.drho_cut < 0.0 ) ace_fail(w, ": negative drho_core_cutoff");
        T->rho_cut[mu] = E.rho_cut;
        T->drho_cut[mu] = E.drho_cut;
        if( opt.rho_guard && P == 1 && E.fs[1] == 1.0 ) T->rho_lim[mu] = E.rho_cut - E.drho_cut;
      }

      // bonds, radial splines
      if( int(M.bonds.size()) != nel * nel ) ace_fail("bonds: expected every ordered element pair");
      T->bonds.resize( nel * nel );
      std::vector<double> pool;
      for(int bi=0;bi<nel*nel;bi++)
      {
        const AceModelBond& m = M.bonds[bi];
        const std::string w = "bond " + M.elements[bi/nel] + "-" + M.elements[bi%nel];
        AceBond b;
        if( m.radbasename == "ChebExpCos" ) b.radkind = kRadChebExpCos;
        else if( m.radbasename == "ChebPow" ) b.radkind = kRadChebPow;
        else if( m.radbasename == "SBessel" || m.radbasename == "TEST_SBessel" ) b.radkind = kRadSBessel;
        else ace_fail(w, ": unsupported radial basis ", m.radbasename, " (ChebExpCos, ChebPow, SBessel)");
        if( m.inner_type == "zbl" ) ace_fail(w, ": the ZBL inner cutoff is not supported");
        if( m.inner_type != "density" && m.inner_type != "distance" ) ace_fail(w, ": unknown inner_cutoff_type ", m.inner_type);
        b.inner = m.inner_type == "distance";
        b.rc_in = m.rcut_in;
        b.dc_in = m.dcut_in;
        b.prehc = m.prehc;
        b.lambdahc = m.lambdahc;
        b.nrad = m.nradmax;
        b.lb = m.lmax;
        b.nbase = m.nradbase;
        b.lambda = m.lambda;
        b.rc = m.rcut;
        b.dcut = m.dcut;
        if( b.radkind != kRadSBessel && !( b.lambda > 0.0 ) ) ace_fail(w, ": radparameters[0] must be positive");
        if( !( b.rc > 0.0 ) || b.dcut < 0.0 || b.dcut >= b.rc ) ace_fail(w, ": invalid outer cutoff");
        if( b.radkind == kRadChebExpCos && !( b.dcut > 0.0 ) ) ace_fail(w, ": invalid outer cutoff");
        if( b.nrad < 1 || b.nbase < 1 || b.lb < 0 ) ace_fail(w, ": invalid sizes");
        if( b.nbase > 64 ) ace_fail(w, ": at most 64 radial base functions");
        if( b.lb > kAceMaxLmax ) ace_fail(w, ": lmax ", b.lb, " > ", kAceMaxLmax);
        b.ncontr = b.nrad * ( b.lb + 1 );
        if( m.crad.size() != size_t(b.ncontr) * b.nbase ) ace_fail(w, ": wrong number of radial coefficients");
        b.crad = pool.size();
        pool.insert( pool.end(), m.crad.begin(), m.crad.end() );
        // spline tables
        const double ratio = b.rc / M.spacing;
        if( ratio < 1.0 || ratio > 1e8 ) ace_fail(w, ": spline interval count out of range");
        b.nint = int( ratio );
        b.scale = double( b.nint ) / b.rc;
        const double h = b.rc / double( b.nint );
        std::vector<double> gv( size_t(b.nint) * b.nbase ), gd( gv.size() );
        for(int k=0;k<b.nint;k++)
        {
          const double r = h * double( k + 1 );
          double* g = gv.data() + size_t(k) * b.nbase;
          double* dg = gd.data() + size_t(k) * b.nbase;
          if( r >= b.rc ) { std::fill( g, g + b.nbase, 0.0 ); std::fill( dg, dg + b.nbase, 0.0 ); }
          else radial_base( b, r, g, dg );
        }
        b.bspl = pool.size();
        pool.resize( pool.size() + size_t(b.nint + 1) * b.nbase * 4 );
        build_ace_spline( gv, gd, b.nint, b.nbase, h, pool.data() + b.bspl );
        // core repulsion
        if( b.prehc != 0.0 )
        {
          std::vector<double> cv( b.nint ), cd( b.nint );
          for(int k=0;k<b.nint;k++)
          {
            const double r = h * double( k + 1 );
            if( r >= b.rc ) { cv[k] = 0.0; cd[k] = 0.0; }
            else core_repulsion( b, r, cv[k], cd[k] );
          }
          b.hspl = pool.size();
          pool.resize( pool.size() + size_t(b.nint + 1) * 4 );
          build_ace_spline( cv, cd, b.nint, 1, h, pool.data() + b.hspl );
          T->has_core = true;
        }
        T->bonds[bi] = b;
        T->lmax = std::max( T->lmax , b.lb );
        T->nbase_max = std::max( T->nbase_max , b.nbase );
        T->ncontr_max = std::max( T->ncontr_max , b.ncontr );
        T->rcut = std::max( T->rcut , b.rc );
      }
      T->pool.assign( pool.begin(), pool.end() );
      T->nlh = ( T->lmax + 1 ) * ( T->lmax + 2 ) / 2;
      T->ylm_a.resize( T->nlh );
      T->ylm_b.resize( T->nlh );
      ylm_coefficients( T->lmax, T->ylm_a.data(), T->ylm_b.data() );

      // functions -> sources, channels, merged monomials (P coefficients each), per central element
      if( int(M.funcs.size()) != nel ) ace_fail("functions: expected one list per element");
      std::vector<int> src_kind, src_r, src_lm, src_nu, ch_src, ch_tr, node_ch, node_depth;
      std::vector<double> node_coef;
      std::vector<int> src0{ 0 }, ch0{ 0 }, no0{ 0 }, srcb;
      size_t nmono = 0, nnode = 0, nfunc = 0, nrows = 0;
      for(int mu=0;mu<nel;mu++)
      {
        const std::string wb = "functions of " + M.elements[mu];
        using CKey = std::tuple<int,int,int,int,int>;    // kind, nu, n, l, m
        std::map<CKey,int> chan;
        std::vector<CKey> chan_keys;
        std::map< std::vector<std::pair<int,int>> , int > mono;
        std::vector< std::vector<std::pair<int,int>> > mono_keys;
        std::vector< std::vector<double> > mono_coef;
        for(size_t fi=0;fi<M.funcs[mu].size();fi++)
        {
          const AceModelFunction& f = M.funcs[mu][fi];
          const std::string w = wb + "[" + std::to_string(fi) + "]";
          const int rank = f.rank, nrow = f.nrow, nd = f.ndens;
          if( nd < 1 || nd > P ) ace_fail(w, ": ", nd, " densities, the embedding has ", P);
          if( rank < 1 || int(f.mus.size()) != rank || int(f.ns.size()) != rank || int(f.ls.size()) != rank ) ace_fail(w, ": inconsistent rank");
          if( nrow < 1 || int(f.ms.size()) != rank * nrow || int(f.ct.size()) != nrow * nd ) ace_fail(w, ": inconsistent ms_combs / ctildes");
          if( rank == 1 && ( f.ls[0] != 0 || f.ms[0] != 0 || nrow != 1 ) ) ace_fail(w, ": rank-one functions need one l = m = 0 row");
          ++ nfunc;
          for(int row=0;row<nrow;row++)
          {
            ++ nrows;
            int msum = 0;
            std::vector<int> rc;
            for(int s=0;s<rank;s++)
            {
              const int nu = f.mus[s], n = f.ns[s] - 1, l = f.ls[s], m = f.ms[size_t(row)*rank+s];
              if( nu < 0 || nu >= nel ) ace_fail(w, ": neighbour element out of range");
              const AceBond& b = T->bonds[ mu * nel + nu ];
              if( n < 0 || n >= ( rank == 1 ? b.nbase : b.nrad ) ) ace_fail(w, ": radial index out of range");
              if( l < 0 || l > b.lb || std::abs(m) > l ) ace_fail(w, ": angular index out of range");
              msum += m;
              const CKey k{ rank == 1 ? 0 : 1, nu, n, l, m };
              auto it = chan.find( k );
              if( it == chan.end() ) { it = chan.emplace( k, int(chan_keys.size()) ).first; chan_keys.push_back( k ); }
              rc.push_back( it->second );
            }
            if( msum != 0 ) ace_fail(w, ": a ms row does not couple to M = 0");
            std::sort( rc.begin(), rc.end() );
            std::vector<std::pair<int,int>> mk;
            for(size_t p=0;p<rc.size();)
            {
              size_t e = p + 1;
              while( e < rc.size() && rc[e] == rc[p] ) ++ e;
              mk.emplace_back( rc[p], int(e - p) );
              p = e;
            }
            auto it = mono.find( mk );
            if( it == mono.end() ) { it = mono.emplace( mk, int(mono_keys.size()) ).first; mono_keys.push_back( mk ); mono_coef.push_back( std::vector<double>( P, 0.0 ) ); }
            for(int p=0;p<nd;p++) mono_coef[ it->second ][p] += f.ct[ size_t(row) * nd + p ];
          }
        }
        // sources (m >= 0), sorted by neighbour element, in order of first use
        std::map<CKey,int> srcmap;
        std::vector<CKey> skeys;
        for(const auto& k : chan_keys)
        {
          const CKey s{ std::get<0>(k), std::get<1>(k), std::get<2>(k), std::get<3>(k), std::abs( std::get<4>(k) ) };
          if( srcmap.find( s ) == srcmap.end() ) { srcmap.emplace( s, 0 ); skeys.push_back( s ); }
        }
        std::stable_sort( skeys.begin(), skeys.end(), [](const CKey& a, const CKey& b) { return std::get<1>(a) < std::get<1>(b); } );
        for(size_t q=0;q<skeys.size();q++) srcmap[ skeys[q] ] = int(q);
        for(int nu=0;nu<=nel;nu++)
        {
          int q = 0;
          while( q < int(skeys.size()) && std::get<1>( skeys[q] ) < nu ) ++ q;
          srcb.push_back( q );
        }
        for(const auto& s : skeys)
        {
          const int kind = std::get<0>(s), nu = std::get<1>(s), n = std::get<2>(s), l = std::get<3>(s), m = std::get<4>(s);
          const AceBond& b = T->bonds[ mu * nel + nu ];
          src_kind.push_back( kind );
          src_nu.push_back( nu );
          src_r.push_back( kind == 0 ? n : n * ( b.lb + 1 ) + l );
          src_lm.push_back( kind == 0 ? 0 : lmh( l, m ) );
        }
        for(const auto& k : chan_keys)
        {
          const int m = std::get<4>(k);
          const CKey s{ std::get<0>(k), std::get<1>(k), std::get<2>(k), std::get<3>(k), std::abs(m) };
          ch_src.push_back( srcmap[s] );
          ch_tr.push_back( m < 0 ? ( ( -m ) % 2 == 0 ? 1 : -1 ) : 0 );
        }
        // complex-conjugate symmetry: the monomial with the partner channels (m -> -m) has the conjugate value times
        // prod (s_c / s_partner)^p (channel = s X, X = A or conj A), the same real part times the ratio: one monomial of
        // each pair is kept with the summed coefficients (exact for Re rho). strict_real: the coefficients must agree and
        // every monomial must have its partner (the real densities of ye3t-lammps models)
        std::vector<int> partner( chan_keys.size(), -1 );
        for(size_t c=0;c<chan_keys.size();c++)
        {
          const auto& k = chan_keys[c];
          const auto it = chan.find( CKey{ std::get<0>(k), std::get<1>(k), std::get<2>(k), std::get<3>(k), -std::get<4>(k) } );
          if( it != chan.end() ) partner[c] = it->second;
        }
        auto cscale = [&](int c) { const int m = std::get<4>( chan_keys[c] ); return m < 0 && ( -m ) % 2 == 1 ? -1.0 : 1.0; };
        std::vector<bool> done( mono_keys.size(), false );
        struct Mono { std::vector<int> f; std::vector<double> c; };
        std::vector<Mono> monos;
        for(size_t k=0;k<mono_keys.size();k++)
        {
          if( done[k] ) continue;
          done[k] = true;
          std::vector<std::pair<int,int>> pk;
          double ratio = 1.0;
          bool ok = true;
          for(const auto& fp : mono_keys[k])
          {
            if( partner[fp.first] < 0 ) { ok = false; break; }
            pk.emplace_back( partner[fp.first], fp.second );
            for(int e=0;e<fp.second;e++) ratio *= cscale( fp.first ) / cscale( partner[fp.first] );
          }
          std::vector<double> c = mono_coef[k];
          if( ok )
          {
            std::sort( pk.begin(), pk.end() );
            const auto it = mono.find( pk );
            if( it != mono.end() && size_t(it->second) != k )
            {
              for(int p=0;p<P;p++)
              {
                const double cp = mono_coef[ it->second ][p];
                const double sc = std::max( { 1.0, std::fabs(c[p]), std::fabs(cp) } );
                if( opt.strict_real && std::fabs( c[p] - ratio * cp ) > 1.0e-10 * sc ) ace_fail(wb, ": the coefficients are not real-symmetric (complex density)");
                c[p] += ratio * cp;
              }
              done[ it->second ] = true;
            }
            else if( it == mono.end() && opt.strict_real )
            {
              for(int p=0;p<P;p++) if( std::fabs( c[p] ) > 0.0 ) ace_fail(wb, ": a monomial without its complex-conjugate partner (complex density)");
            }
          }
          Mono x;
          for(const auto& fp : mono_keys[k]) for(int e=0;e<fp.second;e++) x.f.push_back( fp.first );
          std::sort( x.f.begin(), x.f.end() );
          if( int(x.f.size()) > kAceMaxRank ) ace_fail(wb, ": rank ", x.f.size(), " > ", kAceMaxRank);
          x.c = std::move( c );
          monos.push_back( std::move(x) );
        }
        // prefix tree of the factor lists (powers expanded), pre-order
        std::stable_sort( monos.begin(), monos.end(), [](const Mono& a, const Mono& b) { return a.f < b.f; } );
        std::vector<int> path;
        int nnodes = 0;
        for(const auto& x : monos)
        {
          size_t cp = 0;
          while( cp < path.size() && cp < x.f.size() && path[cp] == x.f[cp] ) ++ cp;
          if( cp == x.f.size() && cp == path.size() ) { for(int p=0;p<P;p++) node_coef[ node_coef.size() - P + p ] += x.c[p]; continue; }
          path.resize( cp );
          for(size_t d=cp;d<x.f.size();d++)
          {
            path.push_back( x.f[d] );
            node_ch.push_back( x.f[d] );
            node_depth.push_back( d + 1 );
            for(int p=0;p<P;p++) node_coef.push_back( 0.0 );
            ++ nnodes;
          }
          for(int p=0;p<P;p++) node_coef[ node_coef.size() - P + p ] = x.c[p];
        }
        nmono += monos.size();
        nnode += nnodes;
        src0.push_back( src_kind.size() );
        ch0.push_back( ch_src.size() );
        no0.push_back( no0.back() + nnodes );
        T->nsrc_max = std::max( T->nsrc_max , int( skeys.size() ) );
        T->nch_max = std::max( T->nch_max , int( chan_keys.size() ) );
      }
      T->src_kind.assign( src_kind.begin(), src_kind.end() );
      T->src_r.assign( src_r.begin(), src_r.end() );
      T->src_lm.assign( src_lm.begin(), src_lm.end() );
      T->src_nu.assign( src_nu.begin(), src_nu.end() );
      T->ch_src.assign( ch_src.begin(), ch_src.end() );
      T->ch_tr.assign( ch_tr.begin(), ch_tr.end() );
      T->node_ch.assign( node_ch.begin(), node_ch.end() );
      T->node_depth.assign( node_depth.begin(), node_depth.end() );
      T->node_coef.assign( node_coef.begin(), node_coef.end() );
      T->src0.assign( src0.begin(), src0.end() );
      T->srcb.assign( srcb.begin(), srcb.end() );
      T->ch0.assign( ch0.begin(), ch0.end() );
      T->no0.assign( no0.begin(), no0.end() );

      std::ostringstream oss;
      oss << nel << " element(s), " << nfunc << " functions (" << nrows << " rows -> " << nmono << " real monomials, " << nnode
          << " product nodes), " << P << " densit" << ( P > 1 ? "ies" : "y" ) << ", lmax " << T->lmax << ", rcut " << T->rcut << " ang, "
          << src_kind.size() << " sources" << ( T->has_core ? ", core repulsion" : "" ) << ", " << T->bytes() / 1024 << " KB of tables"
          << ( T->analytic ? ", analytic radials" : "" );
      summary = oss.str();
      return T;
    }

  }
}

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

// Reader of n2p2 models (a directory with input.nn, scaling.data and weights.ZZZ.data, ZZZ the atomic number) into
// the flat tables of the native kernels (n2p2_kernels.h).
//   input.nn     "keyword values" lines, '#' starts a comment; the training keywords are ignored
//   elements     ordered by atomic number: element indices of the symmetry functions, scaling.data and networks
//   symmetry functions of each central element, ordered by type then by the parameters of the type (cutoff
//                function, cutoff radius, eta, shift, zeta, lambda, neighbour elements for the exponential types;
//                core function, neighbour elements, cutoff radius, low radius, angular support for the compact ones);
//                this is the order of scaling.data and of the network inputs
//   scaling.data "element function min max mean sigma" (1-based indices)
//   weights      one connection per line: value, 'a' (weight) or 'b' (bias), index, then the layer and neuron of both
//                ends (a) or of the neuron (b), layers from 0, neurons from 1
// Supported: symmetry functions 2, 3, 9, 20, 21, 22, cutoff functions 0..8, all activations, the scaling keywords,
// normalize_nodes and the energy / length normalisation (mean_energy, conv_energy, conv_length). Not supported (error):
// weighted symmetry functions, per-element network shapes, nnp_type other than 2 (4G electrostatics).

#include <exaStamp/mlip_n2p2/n2p2_kernels.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace exaStamp
{
  namespace mlip_n2p2
  {
    namespace n2p2_reader
    {
      inline int atomic_number( const std::string& s )
      {
        static const char* sym[] = { "H","He","Li","Be","B","C","N","O","F","Ne","Na","Mg","Al","Si","P","S","Cl","Ar","K","Ca",
          "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Se","Br","Kr","Rb","Sr","Y","Zr","Nb","Mo","Tc","Ru",
          "Rh","Pd","Ag","Cd","In","Sn","Sb","Te","I","Xe","Cs","Ba","La","Ce","Pr","Nd","Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er",
          "Tm","Yb","Lu","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg","Tl","Pb","Bi","Po","At","Rn","Fr","Ra","Ac","Th","Pa","U",
          "Np","Pu","Am","Cm","Bk","Cf","Es","Fm","Md","No","Lr","Rf","Db","Sg","Bh","Hs","Mt","Ds","Rg","Cn","Nh","Fl","Mc",
          "Lv","Ts","Og" };
        for(int z=0;z<118;z++) if( s == sym[z] ) return z + 1;
        throw std::runtime_error( "n2p2: unknown element '" + s + "'" );
      }

      inline std::vector<std::string> words( const std::string& line )
      {
        std::istringstream is( line.substr( 0, line.find('#') ) );
        std::vector<std::string> w;
        for(std::string s; is >> s; ) w.push_back( s );
        return w;
      }

      inline double num( const std::string& s, const std::string& what )
      {
        size_t n = 0;
        double v = 0.0;
        try { v = std::stod( s, &n ); } catch( ... ) { n = 0; }
        if( n != s.size() ) throw std::runtime_error( "n2p2: " + what + ": '" + s + "' is not a number" );
        return v;
      }

      inline int activation_code( const std::string& a )
      {
        static const std::map<std::string, int> m = { { "l", ACT_LINEAR }, { "t", ACT_TANH }, { "s", ACT_LOGISTIC }, { "p", ACT_SOFTPLUS },
          { "r", ACT_RELU }, { "g", ACT_GAUSSIAN }, { "c", ACT_COS }, { "S", ACT_REVLOGISTIC }, { "e", ACT_EXP }, { "h", ACT_HARMONIC } };
        auto it = m.find( a );
        if( it == m.end() ) throw std::runtime_error( "n2p2: unknown activation function '" + a + "'" );
        return it->second;
      }
    }

    struct N2p2Model
    {
      std::vector<std::string> elements;     // by atomic number
      std::vector<std::vector<N2p2Sf>> sf;   // per central element, sorted
      std::vector<std::vector<std::string>> sf_subtype;
      std::vector<N2p2Net> net;
      std::vector<double> w;
      int normalize_nodes = 0;
      double mean_energy = 0.0, conv_energy = 1.0, conv_length = 1.0;
      double rcut = 0.0;
    };

    // model of directory dir
    inline N2p2Model read_n2p2( const std::string& dir )
    {
      using namespace n2p2_reader;
      N2p2Model M;
      const std::string input = dir + "/input.nn";
      std::ifstream in( input );
      if( !in ) throw std::runtime_error( "cannot open '" + input + "'" );
      std::map<std::string, std::vector<std::string>> kw;
      std::vector<std::vector<std::string>> sflines;
      for(std::string line; std::getline( in, line ); )
      {
        const std::vector<std::string> w = words( line );
        if( w.empty() ) continue;
        if( w[0] == "symfunction_short" ) sflines.push_back( w );
        else if( w[0] == "symfunction" ) throw std::runtime_error( "n2p2: keyword 'symfunction' (4G-HDNNP) is not supported" );
        else kw[ w[0] ].assign( w.begin() + 1, w.end() );
      }
      auto has = [&]( const std::string& k ) { return kw.count( k ) > 0; };
      auto value = [&]( const std::string& k ) -> const std::vector<std::string>& {
        auto it = kw.find( k );
        if( it == kw.end() || it->second.empty() ) throw std::runtime_error( "n2p2: " + input + ": keyword '" + k + "' missing" );
        return it->second; };
      if( has( "nnp_type" ) && num( value( "nnp_type" )[0], "nnp_type" ) != 2.0 ) throw std::runtime_error( "n2p2: only nnp_type 2 (short-range HDNNP) is supported" );
      for(const char* k : { "element_nodes_short", "element_activation_short" }) if( has( k ) ) throw std::runtime_error( std::string("n2p2: keyword '") + k + "' (per-element network shape) is not supported" );

      // elements by atomic number
      M.elements = value( "elements" );
      std::stable_sort( M.elements.begin(), M.elements.end(), []( const std::string& a, const std::string& b ) { return atomic_number( a ) < atomic_number( b ); } );
      const int ne = int( M.elements.size() );
      if( has( "number_of_elements" ) && int( num( value( "number_of_elements" )[0], "number_of_elements" ) ) != ne )
        throw std::runtime_error( "n2p2: number_of_elements does not match the elements line" );
      auto element = [&]( const std::string& s ) {
        for(int e=0;e<ne;e++) if( M.elements[e] == s ) return e;
        throw std::runtime_error( "n2p2: element '" + s + "' of a symmetry function is not in the elements line" ); };

      // cutoff function
      const std::vector<std::string>& ct = value( "cutoff_type" );
      const int cut = int( num( ct[0], "cutoff_type" ) );
      const double alpha = ct.size() > 1 ? num( ct[1], "cutoff_type" ) : 0.0;
      if( cut < CUT_HARD || cut > CUT_POLY4 ) throw std::runtime_error( "n2p2: cutoff_type " + ct[0] + " unknown" );
      if( alpha < 0.0 || alpha >= 1.0 ) throw std::runtime_error( "n2p2: cutoff parameter alpha must be in [0, 1)" );

      // symmetry functions
      M.sf.assign( ne, {} );
      M.sf_subtype.assign( ne, {} );
      struct Entry { N2p2Sf f; std::string sub; double al_deg, ar_deg; };
      std::vector<std::vector<Entry>> entries( ne );
      for(const auto& w : sflines)
      {
        if( w.size() < 3 ) throw std::runtime_error( "n2p2: short symfunction_short line" );
        const int ec = element( w[1] );
        Entry x{};
        N2p2Sf& f = x.f;
        f.type = int( num( w[2], "symmetry function type" ) );
        f.cut = cut;
        f.alpha = alpha;
        auto arg = [&]( size_t k ) { if( k >= w.size() ) throw std::runtime_error( "n2p2: symmetry function of type " + w[2] + ": missing parameter" ); return w[k]; };
        auto compact = [&]( const std::string& sub ) {
          x.sub = sub;
          // p1..p4 polynomials, a third character 'a' for the asymmetric radial version; e... the exponential
          if( sub.empty() || sub.size() > 3 ) throw std::runtime_error( "n2p2: compact function '" + sub + "' unknown" );
          f.asym = 0;
          if( sub[0] == 'e' ) f.core = CORE_EXP;
          else if( sub[0] == 'p' && sub.size() >= 2 && sub[1] >= '1' && sub[1] <= '4' && ( sub.size() == 2 || sub[2] == 'a' ) )
          {
            f.core = CORE_POLY1 + ( sub[1] - '1' );
            f.asym = sub.size() == 3 ? 1 : 0;
          }
          else throw std::runtime_error( "n2p2: compact function '" + sub + "' unknown" ); };
        switch( f.type )
        {
          case 2:
            f.e1 = element( arg(3) ); f.eta = num( arg(4), "eta" ); f.rs = num( arg(5), "rs" ); f.rc = num( arg(6), "rc" );
            break;
          case 3: case 9:
            f.e1 = element( arg(3) ); f.e2 = element( arg(4) ); f.eta = num( arg(5), "eta" ); f.lambda = num( arg(6), "lambda" );
            f.zeta = num( arg(7), "zeta" ); f.rc = num( arg(8), "rc" ); f.rs = w.size() > 9 ? num( w[9], "rs" ) : 0.0;
            break;
          case 20:
            f.e1 = element( arg(3) ); f.rl = num( arg(4), "rl" ); f.rc = num( arg(5), "rc" ); compact( arg(6) );
            break;
          case 21: case 22:
            f.e1 = element( arg(3) ); f.e2 = element( arg(4) ); f.rl = num( arg(5), "rl" ); f.rc = num( arg(6), "rc" );
            x.al_deg = num( arg(7), "left angle" ); x.ar_deg = num( arg(8), "right angle" ); compact( arg(9) );
            if( x.al_deg >= x.ar_deg ) throw std::runtime_error( "n2p2: angular support left >= right" );
            f.al = x.al_deg * M_PI / 180.0; f.ar = x.ar_deg * M_PI / 180.0;
            break;
          default:
            throw std::runtime_error( "n2p2: symmetry function type " + w[2] + " is not supported (2, 3, 9, 20, 21, 22)" );
        }
        if( f.e2 >= 0 && f.e1 > f.e2 ) std::swap( f.e1, f.e2 );
        if( f.type >= 20 && f.rl >= f.rc ) throw std::runtime_error( "n2p2: compact symmetry function with rl >= rc" );
        M.rcut = std::max( M.rcut, f.rc );
        entries[ec].push_back( x );
      }
      for(int e=0;e<ne;e++)
      {
        std::stable_sort( entries[e].begin(), entries[e].end(), []( const Entry& a, const Entry& b ) {
          const N2p2Sf &x = a.f, &y = b.f;
          if( x.type != y.type ) return x.type < y.type;
          if( x.type < 20 )
            return std::make_tuple( x.cut, x.alpha, x.rc, x.eta, x.rs, x.zeta, x.lambda, x.e1, x.e2 )
                 < std::make_tuple( y.cut, y.alpha, y.rc, y.eta, y.rs, y.zeta, y.lambda, y.e1, y.e2 );
          return std::make_tuple( a.sub, x.e1, x.e2, x.rc, x.rl, a.al_deg, a.ar_deg )
               < std::make_tuple( b.sub, y.e1, y.e2, y.rc, y.rl, b.al_deg, b.ar_deg ); } );
        for(const auto& x : entries[e]) { M.sf[e].push_back( x.f ); M.sf_subtype[e].push_back( x.sub ); }
        if( M.sf[e].empty() ) throw std::runtime_error( "n2p2: no symmetry function for element " + M.elements[e] );
      }

      // scaling
      int st = 0;   // 0 none, 1 scale, 2 center, 3 scale+center, 4 sigma
      const bool sc = has( "scale_symmetry_functions" ), ce = has( "center_symmetry_functions" );
      if( sc && !ce ) st = 1;
      else if( !sc && ce ) st = 2;
      else if( sc && ce ) st = 3;
      else if( has( "scale_symmetry_functions_sigma" ) ) st = 4;
      const double smin = has( "scale_min_short" ) ? num( value( "scale_min_short" )[0], "scale_min_short" ) : 0.0;
      const double smax = has( "scale_max_short" ) ? num( value( "scale_max_short" )[0], "scale_max_short" ) : 1.0;
      if( st != 0 )
      {
        const std::string sfile = dir + "/scaling.data";
        std::ifstream sin( sfile );
        if( !sin ) throw std::runtime_error( "cannot open '" + sfile + "'" );
        std::vector<std::vector<int>> seen( ne );
        for(int e=0;e<ne;e++) seen[e].assign( M.sf[e].size(), 0 );
        for(std::string line; std::getline( sin, line ); )
        {
          const std::vector<std::string> w = words( line );
          if( w.size() < 5 ) continue;
          const int e = int( num( w[0], "scaling element" ) ) - 1, s = int( num( w[1], "scaling function" ) ) - 1;
          if( e < 0 || e >= ne || s < 0 || s >= int( M.sf[e].size() ) ) throw std::runtime_error( "n2p2: " + sfile + ": index out of range" );
          const double gmin = num( w[2], "min" ), gmax = num( w[3], "max" ), gmean = num( w[4], "mean" );
          const double gsig = w.size() > 5 ? num( w[5], "sigma" ) : 0.0;
          double fac = 1.0, ref = 0.0, s0 = 0.0;
          switch( st )
          {
            case 1: fac = ( smax - smin ) / ( gmax - gmin ); ref = gmin; s0 = smin; break;
            case 2: fac = 1.0; ref = gmean; s0 = 0.0; break;
            case 3: fac = ( smax - smin ) / ( gmax - gmin ); ref = gmean; s0 = smin; break;
            default: fac = ( smax - smin ) / gsig; ref = gmean; s0 = smin;
          }
          if( !std::isfinite( fac ) ) throw std::runtime_error( "n2p2: " + sfile + ": symmetry function with a zero range, cannot scale" );
          M.sf[e][s].sa = fac;
          M.sf[e][s].sb = s0 - fac * ref;
          seen[e][s] = 1;
        }
        for(int e=0;e<ne;e++) for(int s=0;s<int(M.sf[e].size());s++)
          if( !seen[e][s] ) throw std::runtime_error( "n2p2: " + sfile + ": no scaling data for function " + std::to_string( s + 1 ) + " of element " + M.elements[e] );
      }

      // networks
      const int nhl = int( num( value( "global_hidden_layers_short" )[0], "global_hidden_layers_short" ) );
      const std::vector<std::string>& nodes = value( "global_nodes_short" );
      const std::vector<std::string>& acts = value( "global_activation_short" );
      if( nhl < 0 || nhl + 1 > kN2p2MaxLayers ) throw std::runtime_error( "n2p2: at most " + std::to_string( kN2p2MaxLayers - 1 ) + " hidden layers" );
      if( int( nodes.size() ) < nhl || int( acts.size() ) < nhl + 1 ) throw std::runtime_error( "n2p2: global_nodes_short / global_activation_short too short" );
      M.normalize_nodes = has( "normalize_nodes" ) ? 1 : 0;
      M.net.assign( ne, N2p2Net{} );
      for(int e=0;e<ne;e++)
      {
        N2p2Net& n = M.net[e];
        n.nl = nhl + 1;
        n.size[0] = int( M.sf[e].size() );
        for(int l=0;l<nhl;l++) n.size[l+1] = int( num( nodes[l], "global_nodes_short" ) );
        n.size[nhl+1] = 1;
        for(int l=0;l<=nhl;l++) n.act[l] = activation_code( acts[l] );
        for(int l=0;l<n.nl;l++)
        {
          n.woff[l] = long( M.w.size() );
          M.w.resize( M.w.size() + size_t( n.size[l] ) * n.size[l+1], std::nan( "" ) );
          n.boff[l] = long( M.w.size() );
          M.w.resize( M.w.size() + n.size[l+1], std::nan( "" ) );
          n.nhidden += n.size[l+1];
        }
        char name[32];
        std::snprintf( name, sizeof(name), "/weights.%03d.data", atomic_number( M.elements[e] ) );
        const std::string wfile = dir + name;
        std::ifstream win( wfile );
        if( !win ) throw std::runtime_error( "cannot open '" + wfile + "'" );
        // n2p2 itself reads only the first column, line by line, in its connection order: for each layer, the weights
        // (source neuron outer, target neuron inner), then the biases of the next layer. The values are placed here
        // from the layer / neuron columns, and each line must also be the connection n2p2 expects at its position, so
        // that both read the same network.
        std::vector<std::vector<int>> expect;   // { 'a', ls, ns, le, ne } or { 'b', l, n }, neurons from 1
        for(int l=0;l<n.nl;l++)
        {
          for(int ns=1;ns<=n.size[l];ns++) for(int nd=1;nd<=n.size[l+1];nd++) expect.push_back( { 'a', l, ns, l + 1, nd } );
          for(int nd=1;nd<=n.size[l+1];nd++) expect.push_back( { 'b', l + 1, nd } );
        }
        size_t pos = 0;
        for(std::string line; std::getline( win, line ); )
        {
          const std::vector<std::string> w = words( line );
          if( w.empty() ) continue;
          if( w.size() < 5 || ( w[1] != "a" && w[1] != "b" ) || ( w[1] == "a" && w.size() < 7 ) ) throw std::runtime_error( "n2p2: " + wfile + ": bad line '" + line + "'" );
          const double v = num( w[0], wfile );
          std::vector<int> got = { w[1][0], int( num( w[3], wfile ) ), int( num( w[4], wfile ) ) };
          if( w[1] == "a" ) { got.push_back( int( num( w[5], wfile ) ) ); got.push_back( int( num( w[6], wfile ) ) ); }
          if( pos >= expect.size() ) throw std::runtime_error( "n2p2: " + wfile + ": more connections than the network of input.nn (" + std::to_string( expect.size() ) + ")" );
          if( got != expect[pos] ) throw std::runtime_error( "n2p2: " + wfile + ": line '" + line + "' is not connection " + std::to_string( pos + 1 )
                                                               + " in the n2p2 order (per layer: weights, source neuron outer, then biases)" );
          if( w[1] == "a" ) M.w[ n.woff[got[1]] + size_t( got[4] - 1 ) * n.size[got[1]] + ( got[2] - 1 ) ] = v;
          else M.w[ n.boff[got[1]-1] + ( got[2] - 1 ) ] = v;
          ++pos;
        }
        if( pos != expect.size() ) throw std::runtime_error( "n2p2: " + wfile + ": " + std::to_string( pos ) + " connections, the network of input.nn has " + std::to_string( expect.size() ) );
        for(int l=0;l<n.nl;l++)
          for(long k=n.woff[l];k<n.boff[l]+n.size[l+1];k++)
            if( std::isnan( M.w[k] ) ) throw std::runtime_error( "n2p2: " + wfile + ": missing weights (network shape of input.nn: " + std::to_string( n.size[0] ) + " inputs)" );
      }

      if( has( "mean_energy" ) ) M.mean_energy = num( value( "mean_energy" )[0], "mean_energy" );
      if( has( "conv_energy" ) ) M.conv_energy = num( value( "conv_energy" )[0], "conv_energy" );
      if( has( "conv_length" ) ) M.conv_length = num( value( "conv_length" )[0], "conv_length" );
      return M;
    }

    // flat tables; cflength / cfenergy: model length / energy unit per exaStamp length (Angstrom) / energy (eV)
    inline void build_n2p2_tables( const N2p2Model& M, double cflength, double cfenergy, N2p2Tables& T )
    {
      const int ne = int( M.elements.size() );
      T.ne = ne;
      T.rcut = M.rcut;
      T.len = cflength;
      T.e_scale = 1.0 / ( M.conv_energy * cfenergy );
      T.normalize_nodes = M.normalize_nodes;
      T.e0.assign( ne, M.mean_energy / cfenergy );
      T.sf.clear();
      T.sf0.assign( 1, 0 );
      T.nsf_max = 0;
      T.nhid_max = 0;
      for(int e=0;e<ne;e++)
      {
        for(const auto& f : M.sf[e]) T.sf.push_back( f );
        T.sf0.push_back( int( T.sf.size() ) );
        T.nsf_max = std::max( T.nsf_max, int( M.sf[e].size() ) );
        T.nhid_max = std::max( T.nhid_max, M.net[e].nhidden );
      }
      T.net.assign( M.net.begin(), M.net.end() );
      T.w.assign( M.w.begin(), M.w.end() );
    }
  }
}

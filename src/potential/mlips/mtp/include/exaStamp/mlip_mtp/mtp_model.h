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

// Reader of moment tensor potential files (MLIP-2/3 text format, .mtp / .almtp) into the flat tables of the native
// kernels (mtp_kernels.h). Lines are "key = value"; the radial coefficients follow "radial_coeffs" as one "a-b" header
// per species pair and one {...} row per radial function; list values are {...}, nested lists {{...}, ...}. Reading
// stops at a '#' line (the "#MVS_v1.1" active-learning block is not used). Only the RBChebyshev radial basis exists in
// this format. The top-level "scaling" multiplies the radial basis (1 if absent); a scaling nested in the radial basis
// block is ignored, as in the MLIP interpreters.

#include <exaStamp/mlip_mtp/mtp_kernels.h>

#include <algorithm>
#include <cctype>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace exaStamp
{
  namespace mlip_mtp
  {
    struct MtpModel
    {
      int nsp = 0, nrb = 0, nrf = 0;
      double scaling = 1.0, rmin = 0.0, rmax = 0.0;
      int nmom = 0;
      std::vector<double> rcoef;   // [(a*nsp+b)*nrf*nrb + mu*nrb + n]
      std::vector<int> basic;      // [nbasic][4] mu p q s
      std::vector<int> times;      // [ntimes][4] a0 a1 mult a3
      std::vector<int> mapping;    // [nscal]
      std::vector<double> spc;     // [nsp]
      std::vector<double> lin;     // [nscal]
    };

    namespace mtp_reader
    {
      inline std::string trim( const std::string& s )
      {
        size_t a = 0, b = s.size();
        while( a < b && std::isspace( (unsigned char) s[a] ) ) ++a;
        while( b > a && std::isspace( (unsigned char) s[b-1] ) ) --b;
        return s.substr( a , b - a );
      }

      // numbers of a value, braces and commas as separators
      inline std::vector<std::string> numbers( const std::string& v )
      {
        std::string t = v;
        for(char& c : t) if( c == '{' || c == '}' || c == ',' ) c = ' ';
        std::istringstream is( t );
        std::vector<std::string> out;
        std::string w;
        while( is >> w ) out.push_back( w );
        return out;
      }

      inline double to_double( const std::string& w, const std::string& key )
      {
        try { size_t n = 0; const double x = std::stod( w , &n ); if( n != w.size() ) throw 0; return x; }
        catch(...) { throw std::runtime_error( "MTP file: bad number '" + w + "' in " + key ); }
      }
      inline int to_int( const std::string& w, const std::string& key )
      {
        try { size_t n = 0; const int x = std::stoi( w , &n ); if( n != w.size() ) throw 0; return x; }
        catch(...) { throw std::runtime_error( "MTP file: bad integer '" + w + "' in " + key ); }
      }
    }

    inline MtpModel read_mtp( const std::string& path )
    {
      using namespace mtp_reader;
      std::ifstream in( path );
      if( !in ) throw std::runtime_error( "MTP: cannot open " + path );
      std::map<std::string,std::string> kv;
      std::vector<std::string> rc_lines;   // lines after "radial_coeffs" (pair headers and rows)
      std::string line;
      bool first = true, in_rc = false, in_rb = false;
      while( std::getline( in , line ) )
      {
        const std::string l = trim( line );
        if( l.empty() ) continue;
        if( first ) { if( l != "MTP" ) throw std::runtime_error( "MTP: " + path + " does not start with 'MTP'" ); first = false; continue; }
        if( l[0] == '#' ) break;
        const size_t eq = l.find( '=' );
        if( eq == std::string::npos )
        {
          if( l == "radial_coeffs" ) { in_rc = true; continue; }
          if( in_rc ) { rc_lines.push_back( l ); continue; }
          throw std::runtime_error( "MTP file " + path + ": unexpected line '" + l + "'" );
        }
        in_rc = false;
        const std::string key = trim( l.substr( 0 , eq ) ), val = trim( l.substr( eq + 1 ) );
        const bool indented = !line.empty() && std::isspace( (unsigned char) line[0] );
        if( key == "radial_basis_type" ) in_rb = true;
        else if( !indented ) in_rb = false;
        if( key == "scaling" && in_rb ) continue;   // radial basis scaling: superseded by the top-level one
        if( key == "magnetic_basis_type" ) throw std::runtime_error( "MTP file " + path + ": magnetic MTP is not supported" );
        kv[key] = val;
      }
      auto get = [&](const std::string& k) -> const std::string& {
        auto it = kv.find( k );
        if( it == kv.end() ) throw std::runtime_error( "MTP file " + path + ": missing '" + k + "'" );
        return it->second;
      };
      auto get_alt = [&](const std::string& k1, const std::string& k2) -> const std::string& { return kv.count( k1 ) ? kv[k1] : get( k2 ); };

      MtpModel M;
      if( get( "radial_basis_type" ) != "RBChebyshev" ) throw std::runtime_error( "MTP file " + path + ": radial_basis_type '" + kv["radial_basis_type"] + "' is not supported (RBChebyshev only)" );
      M.scaling = kv.count( "scaling" ) ? to_double( kv["scaling"] , "scaling" ) : 1.0;
      M.nsp = to_int( get( "species_count" ) , "species_count" );
      M.rmin = to_double( get_alt( "min_dist" , "min_val" ) , "min_dist" );
      M.rmax = to_double( get_alt( "max_dist" , "max_val" ) , "max_dist" );
      M.nrb = to_int( get( "radial_basis_size" ) , "radial_basis_size" );
      M.nrf = to_int( get( "radial_funcs_count" ) , "radial_funcs_count" );
      M.nmom = to_int( get( "alpha_moments_count" ) , "alpha_moments_count" );
      if( M.nsp < 1 || M.nrb < 1 || M.nrf < 1 || M.rmax <= M.rmin ) throw std::runtime_error( "MTP file " + path + ": bad sizes or distances" );

      // radial coefficients: for each pair header "a-b", nrf rows of nrb values
      M.rcoef.assign( size_t( M.nsp ) * M.nsp * M.nrf * M.nrb , 0.0 );
      if( rc_lines.size() != size_t( M.nsp ) * M.nsp * ( M.nrf + 1 ) ) throw std::runtime_error( "MTP file " + path + ": radial_coeffs needs species_count^2 blocks of 1 + radial_funcs_count lines" );
      for(int pr=0;pr<M.nsp*M.nsp;pr++)
      {
        const std::string& h = rc_lines[ size_t(pr) * ( M.nrf + 1 ) ];
        const size_t dash = h.find( '-' );
        if( dash == std::string::npos ) throw std::runtime_error( "MTP file " + path + ": bad radial_coeffs pair header '" + h + "'" );
        const int a = to_int( trim( h.substr( 0 , dash ) ) , "radial_coeffs" ), b = to_int( trim( h.substr( dash + 1 ) ) , "radial_coeffs" );
        if( a < 0 || b < 0 || a >= M.nsp || b >= M.nsp ) throw std::runtime_error( "MTP file " + path + ": radial_coeffs pair " + h + " out of range" );
        for(int mu=0;mu<M.nrf;mu++)
        {
          const auto w = numbers( rc_lines[ size_t(pr) * ( M.nrf + 1 ) + 1 + mu ] );
          if( int( w.size() ) != M.nrb ) throw std::runtime_error( "MTP file " + path + ": radial_coeffs row of " + h + " needs radial_basis_size values" );
          for(int n=0;n<M.nrb;n++) M.rcoef[ ( size_t( a * M.nsp + b ) * M.nrf + mu ) * M.nrb + n ] = to_double( w[n] , "radial_coeffs" );
        }
      }

      auto int_list = [&](const std::string& key, size_t count) {
        const auto w = numbers( get( key ) );
        if( w.size() != count ) throw std::runtime_error( "MTP file " + path + ": " + key + " has " + std::to_string( w.size() ) + " values, " + std::to_string( count ) + " expected" );
        std::vector<int> v( count );
        for(size_t k=0;k<count;k++) v[k] = to_int( w[k] , key );
        return v;
      };
      auto dbl_list = [&](const std::string& key, size_t count) {
        const auto w = numbers( get( key ) );
        if( w.size() != count ) throw std::runtime_error( "MTP file " + path + ": " + key + " has " + std::to_string( w.size() ) + " values, " + std::to_string( count ) + " expected" );
        std::vector<double> v( count );
        for(size_t k=0;k<count;k++) v[k] = to_double( w[k] , key );
        return v;
      };
      const int nbasic = to_int( get( "alpha_index_basic_count" ) , "alpha_index_basic_count" );
      const int ntimes = to_int( get( "alpha_index_times_count" ) , "alpha_index_times_count" );
      const int nscal = to_int( get( "alpha_scalar_moments" ) , "alpha_scalar_moments" );
      M.basic = int_list( "alpha_index_basic" , 4 * size_t( nbasic ) );
      M.times = int_list( "alpha_index_times" , 4 * size_t( ntimes ) );
      M.mapping = int_list( "alpha_moment_mapping" , nscal );
      M.spc = dbl_list( "species_coeffs" , M.nsp );
      M.lin = dbl_list( "moment_coeffs" , nscal );

      // consistency of the moment indices
      if( nbasic > M.nmom ) throw std::runtime_error( "MTP file " + path + ": more basic moments than moments" );
      for(int k=0;k<nbasic;k++)
      {
        const int* b = &M.basic[4*k];
        if( b[0] < 0 || b[0] >= M.nrf || b[1] < 0 || b[2] < 0 || b[3] < 0 ) throw std::runtime_error( "MTP file " + path + ": bad alpha_index_basic entry " + std::to_string( k ) );
      }
      for(int k=0;k<ntimes;k++)
      {
        const int* t = &M.times[4*k];
        for(int c : { 0, 1, 3 }) if( t[c] < 0 || t[c] >= M.nmom ) throw std::runtime_error( "MTP file " + path + ": bad alpha_index_times entry " + std::to_string( k ) );
      }
      for(int m : M.mapping) if( m < 0 || m >= M.nmom ) throw std::runtime_error( "MTP file " + path + ": bad alpha_moment_mapping entry " + std::to_string( m ) );
      return M;
    }

    // flat tables of the kernels
    inline void build_mtp_tables( const MtpModel& M, MtpTables& T )
    {
      T.nsp = M.nsp; T.nrb = M.nrb; T.nrf = M.nrf;
      T.scaling = M.scaling; T.rmin = M.rmin; T.rmax = M.rmax;
      T.nbasic = int( M.basic.size() / 4 ); T.ntimes = int( M.times.size() / 4 ); T.nmom = M.nmom; T.nscal = int( M.mapping.size() );
      T.max_rank = 0;
      for(int k=0;k<T.nbasic;k++) T.max_rank = std::max( T.max_rank , M.basic[4*k+1] + M.basic[4*k+2] + M.basic[4*k+3] );
      if( T.nrb > kMtpMaxRadialBasis || T.nrf > kMtpMaxRadialFuncs || T.max_rank > kMtpMaxRank )
        throw std::runtime_error( "MTP: radial_basis_size <= " + std::to_string( kMtpMaxRadialBasis ) + ", radial_funcs_count <= " + std::to_string( kMtpMaxRadialFuncs )
                                  + " and moment ranks <= " + std::to_string( kMtpMaxRank ) + " are supported" );
      T.rcoef.assign( M.rcoef.begin(), M.rcoef.end() );
      T.basic.assign( M.basic.begin(), M.basic.end() );
      T.times.assign( M.times.begin(), M.times.end() );
      T.mapping.assign( M.mapping.begin(), M.mapping.end() );
      T.lin.assign( M.lin.begin(), M.lin.end() );
      T.spc.assign( M.spc.begin(), M.spc.end() );
    }
  }
}

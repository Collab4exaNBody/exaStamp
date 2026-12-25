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


// Reads MEAM library and parameter files into MeamAlloyParameters.

#include "meam_alloy_parameters.h"
#include "meam_reference_structure.h"

#include <onika/log.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>

namespace exaStamp
{
  using exanb::fatal_error;

  namespace
  {
    const std::map<std::string,MeamLattice>& lattice_names()
    {
      static const std::map<std::string,MeamLattice> names = {
        { "fcc", MeamLattice::FCC }, { "bcc", MeamLattice::BCC }, { "hcp", MeamLattice::HCP }, { "sc", MeamLattice::SC },
        { "dia", MeamLattice::DIA }, { "b1", MeamLattice::B1 }, { "b2", MeamLattice::B2 } };
      return names;
    }

    std::string unquoted( const std::string& s )
    {
      std::string r;
      for(char c : s) if( c != '\'' && c != '"' ) r += c;
      return r;
    }

    MeamLattice lattice_from_name( const std::string& s, const std::string& where )
    {
      std::string l = unquoted( s );
      std::transform( l.begin(), l.end(), l.begin(), [](unsigned char c){ return std::tolower(c); } );
      const auto it = lattice_names().find( l );
      if( it == lattice_names().end() )
        fatal_error() << "MEAM: reference structure '" << l << "' (" << where << ") is not available: use fcc, bcc, hcp, sc, dia, b1 or b2" << std::endl;
      return it->second;
    }

    double number( const std::string& s, const std::string& where )
    {
      std::string v = unquoted( s );
      std::replace_if( v.begin(), v.end(), [](char c){ return c=='d' || c=='D'; }, 'e' );   // Fortran exponents
      size_t used = 0;
      double x = 0.0;
      try { x = std::stod( v, &used ); } catch( const std::exception& ) { used = 0; }
      if( used == 0 || used != v.size() ) fatal_error() << "MEAM: '" << s << "' is not a number (" << where << ")" << std::endl;
      return x;
    }

    std::string without_comment( std::string line )
    {
      const auto p = line.find( '#' );
      if( p != std::string::npos ) line.resize( p );
      return line;
    }

    // library entry: elt lat z ielement atwt alpha b0 b1 b2 b3 alat esub asub t0 t1 t2 t3 rozero ibar
    static constexpr size_t LIBRARY_ENTRY_SIZE = 19;

    MeamElementParameters element_from_entry( const std::vector<std::string>& w )
    {
      const std::string where = "library entry of " + unquoted( w[0] );
      auto v = [&]( size_t k ) { return number( w[k], where ); };
      MeamElementParameters e;
      e.name = unquoted( w[0] );
      e.lattice = lattice_from_name( w[1], where );
      e.Z = v(2);
      e.atomic_number = int( std::lround( v(3) ) );
      e.alpha = v(5);
      e.beta0 = v(6); e.beta1 = v(7); e.beta2 = v(8); e.beta3 = v(9);
      e.lattice_constant = v(10);
      e.Ecoh = e.E0 = v(11);
      e.A = v(12);
      e.t0 = v(13); e.t1 = v(14); e.t2 = v(15); e.t3 = v(16);
      e.rho_scale = v(17);
      e.G_form = int( std::lround( v(18) ) );
      if( e.t0 != 1.0 ) fatal_error() << "MEAM: t0 must be 1 (" << where << ")" << std::endl;
      if( e.G_form != 0 && e.G_form != 1 && e.G_form != 3 && e.G_form != 4 && e.G_form != -5 )
        fatal_error() << "MEAM: ibar = " << e.G_form << " is not available (" << where << ")" << std::endl;
      return e;
    }
  }

  std::string meam_lattice_name( MeamLattice l )
  {
    for(const auto& p : lattice_names()) if( p.second == l ) return p.first;
    return "?";
  }

  void MeamAlloyParameters::load()
  {
    const int ne = int( element_names.size() );
    if( ne < 1 || ne > MEAM_MAX_ELEMENTS ) fatal_error() << "MEAM: " << ne << " elements, between 1 and " << MEAM_MAX_ELEMENTS << " expected" << std::endl;

    // ---- library ----
    elements.assign( ne, MeamElementParameters{} );
    {
      std::ifstream in( library_file );
      if( !in ) fatal_error() << "MEAM: cannot read library file '" << library_file << "'" << std::endl;
      std::vector<bool> found( ne, false );
      std::vector<std::string> entry;
      std::string line, word;
      while( std::getline( in, line ) )
      {
        std::istringstream words( without_comment( line ) );
        while( words >> word ) entry.push_back( word );
        if( entry.empty() ) continue;
        if( entry.size() > LIBRARY_ENTRY_SIZE ) fatal_error() << "MEAM: library entry of " << entry[0] << " has " << entry.size() << " values, " << LIBRARY_ENTRY_SIZE << " expected" << std::endl;
        if( entry.size() < LIBRARY_ENTRY_SIZE ) continue;
        for(int a=0;a<ne;a++)
        {
          // an element can have several entries: the first one is used
          if( !found[a] && unquoted( entry[0] ) == element_names[a] ) { elements[a] = element_from_entry( entry ); found[a] = true; }
        }
        entry.clear();
      }
      if( !entry.empty() ) fatal_error() << "MEAM: incomplete last entry in '" << library_file << "'" << std::endl;
      for(int a=0;a<ne;a++) if( !found[a] ) fatal_error() << "MEAM: element '" << element_names[a] << "' not found in '" << library_file << "'" << std::endl;
    }

    // ---- default values ----
    pairs.assign( size_t(ne)*ne, MeamPairParameters{} );
    Cmin.assign( size_t(ne)*ne*ne, 2.0 );
    Cmax.assign( size_t(ne)*ne*ne, 2.8 );
    for(int a=0;a<ne;a++)
    {
      auto& e = elements[a];
      const MeamReferenceStructure ref( e.lattice );
      if( std::lround( e.Z ) != ref.Z1 )
        fatal_error() << "MEAM: " << e.name << " has z = " << e.Z << ", its reference structure " << meam_lattice_name( e.lattice ) << " has " << ref.Z1 << " first neighbors" << std::endl;
      if( ref.two_elements ) fatal_error() << "MEAM: " << meam_lattice_name( e.lattice ) << " cannot be the reference structure of one element (" << e.name << ")" << std::endl;
      e.s0 = ref.s[0]; e.s1 = ref.s[1]; e.s2 = ref.s[2]; e.s3 = ref.s[3];
      auto& p = pair(a,a);
      p.lattice = e.lattice; p.lattice_set = true;
      p.Ecoh = e.Ecoh; p.alpha = e.alpha; p.re = e.lattice_constant * ref.first_distance;
    }

    // ---- parameter file ----
    if( !parameter_file.empty() )
    {
      std::ifstream in( parameter_file );
      if( !in ) fatal_error() << "MEAM: cannot read parameter file '" << parameter_file << "'" << std::endl;
      std::string line;
      int line_number = 0;
      while( std::getline( in, line ) )
      {
        ++ line_number;
        line = without_comment( line );
        if( line.find_first_not_of( " \t\r\n" ) == std::string::npos ) continue;
        const std::string where = parameter_file + ", line " + std::to_string( line_number );
        const auto eq = line.find( '=' );
        if( eq == std::string::npos ) fatal_error() << "MEAM: no '=' (" << where << ")" << std::endl;

        // left side: keyword and indices
        std::string left = line.substr( 0, eq );
        std::replace_if( left.begin(), left.end(), [](char c){ return c=='(' || c==')' || c==','; }, ' ' );
        std::istringstream ls( left );
        std::string key, value;
        ls >> key;
        std::vector<int> id;
        for(int k=0; ls >> k; )
        {
          if( k < 1 || k > ne ) fatal_error() << "MEAM: element index " << k << " of " << key << " is not between 1 and " << ne << " (" << where << ")" << std::endl;
          id.push_back( k - 1 );
        }
        std::istringstream( line.substr( eq + 1 ) ) >> value;
        if( value.empty() ) fatal_error() << "MEAM: no value for " << key << " (" << where << ")" << std::endl;

        auto indices = [&]( size_t n ) { if( id.size() != n ) fatal_error() << "MEAM: " << key << " needs " << n << " indices, got " << id.size() << " (" << where << ")" << std::endl; };
        auto real = [&]() { return number( value, where ); };
        auto integer = [&]() { return int( std::lround( real() ) ); };
        auto for_pair = [&]( auto set ) { indices( 2 ); set( pair( id[0], id[1] ) ); if( id[0] != id[1] ) set( pair( id[1], id[0] ) ); };
        auto for_triplet = [&]( std::vector<double>& c ) { indices( 3 ); c[ triplet( id[0], id[1], id[2] ) ] = c[ triplet( id[1], id[0], id[2] ) ] = real(); };

        if     ( key == "rc" )             { indices( 0 ); rc = real(); }
        else if( key == "delr" )           { indices( 0 ); rp = real(); }
        else if( key == "gsmooth_factor" ) { indices( 0 ); gsmooth_factor = real(); }
        else if( key == "augt1" )          { indices( 0 ); augment_t1 = integer(); }
        else if( key == "ialloy" )         { indices( 0 ); t_average = integer(); }
        else if( key == "mixture_ref_t" )  { indices( 0 ); mixture_ref_t = integer(); }
        else if( key == "erose_form" )     { indices( 0 ); rose_form = integer(); }
        else if( key == "emb_lin_neg" )    { indices( 0 ); linear_negative_embedding = integer(); }
        else if( key == "bkgd_dyn" )       { indices( 0 ); dynamic_background = integer(); }
        else if( key == "rho0" )           { indices( 1 ); elements[ id[0] ].rho_scale = real(); }
        else if( key == "Ec" )             for_pair( [&]( MeamPairParameters& p ){ p.Ecoh = real(); } );
        else if( key == "delta" )          for_pair( [&]( MeamPairParameters& p ){ p.delta = real(); } );
        else if( key == "alpha" )          for_pair( [&]( MeamPairParameters& p ){ p.alpha = real(); } );
        else if( key == "re" )             for_pair( [&]( MeamPairParameters& p ){ p.re = real(); } );
        else if( key == "attrac" )         for_pair( [&]( MeamPairParameters& p ){ p.attrac = real(); } );
        else if( key == "repuls" )         for_pair( [&]( MeamPairParameters& p ){ p.repuls = real(); } );
        else if( key == "nn2" )            for_pair( [&]( MeamPairParameters& p ){ p.second_neighbors = integer() != 0; } );
        else if( key == "zbl" )            for_pair( [&]( MeamPairParameters& p ){ p.zbl = integer() != 0; } );
        else if( key == "lattce" )         for_pair( [&]( MeamPairParameters& p ){ p.lattice = lattice_from_name( value, where ); p.lattice_set = true; } );
        else if( key == "Cmin" )           for_triplet( Cmin );
        else if( key == "Cmax" )           for_triplet( Cmax );
        else fatal_error() << "MEAM: keyword '" << key << "' is not available (" << where << ")" << std::endl;
      }
    }

    // ---- values that depend on others ----
    if( rc <= 0.0 || rp <= 0.0 || rp > rc ) fatal_error() << "MEAM: rc = " << rc << " , delr = " << rp << std::endl;
    if( t_average < 0 || t_average > 2 ) fatal_error() << "MEAM: ialloy = " << t_average << ", 0, 1 or 2 expected" << std::endl;
    if( rose_form < 0 || rose_form > 2 ) fatal_error() << "MEAM: erose_form = " << rose_form << ", 0, 1 or 2 expected" << std::endl;
    for(size_t k=0;k<Cmin.size();k++)
      if( !( Cmin[k] >= 0.0 && Cmax[k] > Cmin[k] && Cmax[k] > 1.0 ) ) fatal_error() << "MEAM: Cmin = " << Cmin[k] << " , Cmax = " << Cmax[k] << std::endl;
    for(int a=0;a<ne;a++)
    {
      auto& e = elements[a];
      const auto& p = pair(a,a);
      if( p.lattice != e.lattice ) fatal_error() << "MEAM: lattce of " << e.name << " differs from its library entry" << std::endl;
      if( augment_t1 ) e.t1 += 0.6 * e.t3;
      e.Ecoh = e.E0 = p.Ecoh; e.alpha = p.alpha; e.r0 = 1.0 / p.re;
      e.rc = e.rmax = e.Rcut = rc; e.rp = rp; e.rd = rc - rp;
      e.Cmin = Cmin[ triplet(a,a,a) ]; e.Cmax = Cmax[ triplet(a,a,a) ];
    }
    for(int a=0;a<ne;a++) for(int b=0;b<ne;b++) if( a != b )
    {
      auto& p = pair(a,b);
      const std::string where = elements[a].name + "-" + elements[b].name;
      if( !p.lattice_set ) fatal_error() << "MEAM: lattce of " << where << " is needed in the parameter file" << std::endl;
      if( !MeamReferenceStructure( p.lattice, true ).two_elements )
        fatal_error() << "MEAM: reference structure " << meam_lattice_name( p.lattice ) << " of " << where << ": dia, b1 or b2 expected for two elements" << std::endl;
      if( p.Ecoh == 0.0 ) p.Ecoh = 0.5 * ( elements[a].Ecoh + elements[b].Ecoh ) - p.delta;
      if( p.alpha == 0.0 ) p.alpha = 0.5 * ( elements[a].alpha + elements[b].alpha );
      if( p.re == 0.0 ) p.re = 0.5 * ( pair(a,a).re + pair(b,b).re );
    }
  }

  double MeamAlloyParameters::screening_cutoff() const
  {
    // Atom k screens the pair (i,j) inside the ellipse x^2 + y^2/C = (rij/2)^2, C = Cmax. Its farthest point from i is at
    // rij * C / (2 sqrt(C-1)) for C > 2, else at rij.
    double ratio = 1.0;
    for(double C : Cmax) if( C > 2.0 ) ratio = std::max( ratio , 0.5 * C / std::sqrt( C - 1.0 ) );
    return rc * ratio;
  }
}

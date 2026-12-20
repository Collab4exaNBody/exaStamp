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

// Atomic crystals for oriented_lattice and polycrystal : a conventional cell (built-in structure, cell and positions
// with optional symmetry, or CIF file), its primitive cell (centring translations found from the atoms), conversions
// of Miller indices between the two, supercells, terminations, and the insertion of atoms in the grid.

#include <exaStamp/lattice/crystallography.h>
#include <exaStamp/lattice/lattice_options.h>
#include <exaStamp/lattice/lattice_box.h>
#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/simple_block_rcb.h>
#include <exanb/core/grid_algorithm.h>
#include <onika/file_utils.h>
#include <onika/log.h>
#include <yaml-cpp/yaml.h>

#include <vector>
#include <string>
#include <map>
#include <set>
#include <sstream>
#include <cmath>
#include <limits>
#include <algorithm>
#include <mpi.h>

namespace exaStamp
{
  using onika::math::Vec3d;
  using onika::math::Mat3d;

  struct AtomCrystalInput
  {
    YAML::Node m_node;
  };

  inline long atom_crystal_lcm( long a, long b ) { return a / lattice_gcd(a,b) * b; }

  // a rational number as text : "1/2", "-3", "0"
  inline std::string atom_crystal_rational( long num, long den )
  {
    if( den < 0 ) { num = -num; den = -den; }
    const long g = lattice_gcd( num, den );
    if( g > 1 ) { num /= g; den /= g; }
    std::ostringstream s;
    if( den == 1 ) s << num; else s << num << "/" << den;
    return s.str();
  }

  struct AtomCrystal
  {
    std::string m_name;                  // structure name or source
    Mat3d m_H;                           // conventional cell (a along x, b in the xy plane)
    std::vector<Vec3d> m_frac;           // atoms of the conventional cell
    std::vector<std::string> m_type;     // species of each atom
    // primitive cell : vectors B_j = m_Bi[j] / m_D in the conventional fractional basis
    LatticeIMat3 m_Bi = { LatticeIVec3{1,0,0} , LatticeIVec3{0,1,0} , LatticeIVec3{0,0,1} };
    long m_D = 1;
    long m_centring = 1;                 // lattice points per conventional cell
    Mat3d m_Hp;                          // primitive cell vectors (columns), H B
    std::vector<Vec3d> m_pfrac;          // atoms of the primitive cell
    std::vector<std::string> m_ptype;

    inline Mat3d B() const { return lattice_imat_to_mat( m_Bi ) * ( 1.0 / double(m_D) ); }

    // conventional direction num/den -> primitive integer vector (false if not a lattice vector)
    inline bool dir_to_primitive( const LatticeIVec3& num, long den, LatticeIVec3& out ) const
    {
      const Vec3d u = onika::math::inverse( B() ) * ( lattice_dvec(num) * ( 1.0 / double(den) ) );
      const double c[3] = { u.x, u.y, u.z };
      for(int k=0;k<3;k++) { if( std::fabs( c[k] - std::round(c[k]) ) > 1.e-6 ) return false; out[k] = std::lround( c[k] ); }
      return true;
    }
    // conventional direction (only its direction matters) -> shortest primitive integer vector along it
    inline LatticeIVec3 direction_to_primitive( const LatticeIVec3& uvw ) const
    {
      if( uvw[0]==0 && uvw[1]==0 && uvw[2]==0 ) return uvw;
      LatticeIVec3 out = {0,0,0};
      if( ! dir_to_primitive( uvw, 1, out ) ) onika::fatal_error() << "lattice: direction "<<lattice_ivec_str(uvw)<<" is not a lattice direction" << std::endl;
      return lattice_reduce( out );
    }
    // conventional plane (hkl) -> primitive plane indices : h_p = B^T h_c, reduced
    inline LatticeIVec3 plane_to_primitive( const LatticeIVec3& hkl ) const
    {
      LatticeIVec3 h = { 0,0,0 };
      for(int j=0;j<3;j++) h[j] = lattice_idot( m_Bi[j] , hkl );   // D h_p
      return lattice_reduce( h );
    }
    // primitive direction -> conventional, as [p/q, ...]
    inline std::string dir_str( const LatticeIVec3& up ) const
    {
      long w[3] = { 0,0,0 };
      for(int r=0;r<3;r++) for(int j=0;j<3;j++) w[r] += m_Bi[j][r] * up[j];
      std::ostringstream s;
      s << "[" << atom_crystal_rational(w[0],m_D) << "," << atom_crystal_rational(w[1],m_D) << "," << atom_crystal_rational(w[2],m_D) << "]";
      return s.str();
    }
    // conventional direction of a primitive vector, as a fraction num / den (den > 0)
    inline void dir_conventional( const LatticeIVec3& up, LatticeIVec3& num, long& den ) const
    {
      for(int r=0;r<3;r++) { num[r] = 0; for(int j=0;j<3;j++) num[r] += m_Bi[j][r] * up[j]; }
      den = m_D;
      const long g = lattice_gcd( lattice_gcd3(num) , den );
      if( g > 1 ) { for(auto& x : num) x /= g; den /= g; }
    }
    // primitive plane -> conventional plane : h_c proportional to B^-T h_p
    inline std::string plane_str( const LatticeIVec3& hp ) const
    {
      const Mat3d Bt_inv = onika::math::transpose( onika::math::inverse( B() ) );
      Vec3d h = Bt_inv * lattice_dvec( hp );
      // scale to integers (denominators of B^-1 divide D * det(Bi))
      const long sc = std::max( 1L , std::labs( lattice_idet( m_Bi ) ) );
      h = h * double(sc);
      LatticeIVec3 hi = { std::lround(h.x) , std::lround(h.y) , std::lround(h.z) };
      return lattice_plane_str( lattice_reduce( hi ) );
    }
    inline LatticeIndexing indexing() const
    {
      LatticeIndexing ix;
      ix.dir = [this](const LatticeIVec3& v) { return dir_str(v); };
      ix.plane = [this](const LatticeIVec3& v) { return plane_str(v); };
      return ix;
    }
  };

  // ------------------------------------------------------------------------------------------------------------------
  // built-in structures : conventional cell, fractional positions and sublattice of each atom
  struct AtomStructure
  {
    std::string m_name;
    bool m_hexagonal = false;
    std::vector<Vec3d> m_frac;
    std::vector<int> m_sub;
    int m_nsub = 1;
  };

  inline bool atom_structure( std::string name, double u, AtomStructure& s )
  {
    for(auto& c : name) c = std::toupper( static_cast<unsigned char>(c) );
    if( name == "C-DIA" ) name = "DIAMOND";
    if( name == "B1" || name == "NACL" ) name = "ROCKSALT";
    if( name == "B2" ) name = "CSCL";
    if( name == "B3" || name == "ZNS" ) name = "ZINCBLENDE";
    if( name == "C1" || name == "CAF2" ) name = "FLUORITE";
    s.m_name = name;
    const std::vector<Vec3d> fcc = { {0,0,0} , {0,.5,.5} , {.5,0,.5} , {.5,.5,0} };
    auto add = [&](const std::vector<Vec3d>& pos, const Vec3d& sh, int sub)
    {
      for(const auto& p : pos)
      {
        Vec3d f = p + sh;
        f = Vec3d{ f.x - std::floor(f.x) , f.y - std::floor(f.y) , f.z - std::floor(f.z) };
        s.m_frac.push_back( f ); s.m_sub.push_back( sub );
      }
      s.m_nsub = std::max( s.m_nsub , sub+1 );
    };
    if( name == "SC" ) add( { {0,0,0} }, {0,0,0}, 0 );
    else if( name == "BCC" ) add( { {0,0,0} , {.5,.5,.5} }, {0,0,0}, 0 );
    else if( name == "FCC" ) add( fcc, {0,0,0}, 0 );
    else if( name == "DIAMOND" ) { add( fcc, {0,0,0}, 0 ); add( fcc, {.25,.25,.25}, 0 ); }
    else if( name == "ZINCBLENDE" ) { add( fcc, {0,0,0}, 0 ); add( fcc, {.25,.25,.25}, 1 ); }
    else if( name == "ROCKSALT" ) { add( fcc, {0,0,0}, 0 ); add( fcc, {.5,0,0}, 1 ); }
    else if( name == "FLUORITE" ) { add( fcc, {0,0,0}, 0 ); add( fcc, {.25,.25,.25}, 1 ); add( fcc, {.75,.75,.75}, 1 ); }
    else if( name == "CSCL" ) { add( { {0,0,0} }, {0,0,0}, 0 ); add( { {.5,.5,.5} }, {0,0,0}, 1 ); }
    else if( name == "L12" ) { add( { {0,0,0} }, {0,0,0}, 0 ); add( { {0,.5,.5} , {.5,0,.5} , {.5,.5,0} }, {0,0,0}, 1 ); }
    else if( name == "PEROVSKITE" ) { add( { {0,0,0} }, {0,0,0}, 0 ); add( { {.5,.5,.5} }, {0,0,0}, 1 ); add( { {.5,.5,0} , {.5,0,.5} , {0,.5,.5} }, {0,0,0}, 2 ); }
    else if( name == "HCP" ) { s.m_hexagonal = true; add( { {1./3,2./3,.25} , {2./3,1./3,.75} }, {0,0,0}, 0 ); }
    else if( name == "WURTZITE" ) { s.m_hexagonal = true; add( { {1./3,2./3,0.} , {2./3,1./3,.5} }, {0,0,0}, 0 ); add( { {1./3,2./3,0.} , {2./3,1./3,.5} }, {0,0,u}, 1 ); }
    else return false;
    return true;
  }

  inline const char* atom_structure_names() { return "SC, BCC, FCC, DIAMOND, ZINCBLENDE, ROCKSALT, FLUORITE, CSCL, L12, PEROVSKITE, HCP, WURTZITE"; }

  // ------------------------------------------------------------------------------------------------------------------
  // primitive cell : centring translations of the atoms (same species), then an integer basis of the lattice they
  // generate with the cell vectors
  inline void atom_crystal_primitive( AtomCrystal& c, double tol )
  {
    using namespace onika::math;
    const size_t n = c.m_frac.size();
    auto wrapd = [](Vec3d d) { return d - Vec3d{ std::round(d.x) , std::round(d.y) , std::round(d.z) }; };
    std::vector<Vec3d> trans;
    for(size_t j=1;j<n;j++)
    {
      if( c.m_type[j] != c.m_type[0] ) continue;
      Vec3d t = c.m_frac[j] - c.m_frac[0];
      t = t - Vec3d{ std::floor(t.x+1.e-9) , std::floor(t.y+1.e-9) , std::floor(t.z+1.e-9) };
      if( norm( c.m_H * wrapd(t) ) < tol ) continue;
      bool ok = true;
      for(size_t i=0;i<n && ok;i++)
      {
        bool found = false;
        for(size_t k=0;k<n && !found;k++)
        {
          if( c.m_type[k] != c.m_type[i] ) continue;
          if( norm( c.m_H * wrapd( c.m_frac[i] + t - c.m_frac[k] ) ) < tol ) found = true;
        }
        ok = found;
      }
      if( ok ) trans.push_back( t );
    }
    c.m_Bi = { LatticeIVec3{1,0,0} , LatticeIVec3{0,1,0} , LatticeIVec3{0,0,1} };
    c.m_D = 1;
    c.m_centring = 1;
    if( ! trans.empty() )
    {
      // common denominator of the translations
      long D = 1;
      for(const auto& t : trans)
      {
        const double v[3] = { t.x, t.y, t.z };
        for(int k=0;k<3;k++)
        {
          long d = 1;
          while( d <= 48 && std::fabs( v[k]*d - std::round(v[k]*d) ) > 1.e-4 ) ++d;
          if( d > 48 ) onika::fatal_error() << "lattice: centring translation with an irrational component, check the positions" << std::endl;
          D = atom_crystal_lcm( D , d );
        }
      }
      // generators (integer, units 1/D), row echelon basis by integer column elimination
      std::vector<LatticeIVec3> g;
      g.push_back( {D,0,0} ); g.push_back( {0,D,0} ); g.push_back( {0,0,D} );
      for(const auto& t : trans) g.push_back( { std::lround(t.x*D) , std::lround(t.y*D) , std::lround(t.z*D) } );
      std::vector<LatticeIVec3> basis;
      for(int col=0;col<3;col++)
      {
        while( true )
        {
          // smallest non-zero |v[col]|
          int best = -1;
          for(size_t q=0;q<g.size();q++) if( g[q][col] != 0 && ( best<0 || std::labs(g[q][col]) < std::labs(g[best][col]) ) ) best = q;
          if( best < 0 ) break;
          bool reduced = false;
          for(size_t q=0;q<g.size();q++)
          {
            if( int(q) == best || g[q][col] == 0 ) continue;
            const long f = g[q][col] / g[best][col];
            for(int k=0;k<3;k++) g[q][k] -= f * g[best][k];
            reduced = true;
          }
          bool others = false;
          for(size_t q=0;q<g.size();q++) if( int(q) != best && g[q][col] != 0 ) others = true;
          if( ! others )
          {
            basis.push_back( g[best] );
            g.erase( g.begin() + best );
            break;
          }
          if( ! reduced ) break;
        }
      }
      if( basis.size() != 3 ) onika::fatal_error() << "lattice: internal error, primitive basis of the centred lattice" << std::endl;
      c.m_Bi = { basis[0] , basis[1] , basis[2] };
      long det = lattice_idet( c.m_Bi );
      if( det < 0 ) { for(auto& x : c.m_Bi[2]) x = -x; det = -det; }
      c.m_D = D;
      c.m_centring = ( D*D*D ) / det;
      // a short basis : reduce each vector against the others (one pass of size reduction is enough for cubic cells)
      for(int pass=0;pass<4;pass++) for(int a=0;a<3;a++) for(int b=0;b<3;b++)
      {
        if( a == b ) continue;
        const Vec3d va = c.m_H * lattice_dvec(c.m_Bi[a]), vb = c.m_H * lattice_dvec(c.m_Bi[b]);
        const long f = std::lround( dot(va,vb) / dot(vb,vb) );
        if( f != 0 ) for(int k=0;k<3;k++) c.m_Bi[a][k] -= f * c.m_Bi[b][k];
      }
    }
    c.m_Hp = c.m_H * c.B();
    const Mat3d Binv = inverse( c.B() );
    c.m_pfrac.clear(); c.m_ptype.clear();
    for(size_t i=0;i<n;i++)
    {
      Vec3d f = Binv * c.m_frac[i];
      f = f - Vec3d{ std::floor(f.x+1.e-9) , std::floor(f.y+1.e-9) , std::floor(f.z+1.e-9) };
      bool dup = false;
      for(size_t k=0;k<c.m_pfrac.size() && !dup;k++) if( norm( c.m_Hp * wrapd( f - c.m_pfrac[k] ) ) < tol ) dup = true;
      if( ! dup ) { c.m_pfrac.push_back( f ); c.m_ptype.push_back( c.m_type[i] ); }
    }
    if( c.m_pfrac.size() * size_t(c.m_centring) != n )
    {
      onika::fatal_error() << "lattice: internal error, "<<c.m_pfrac.size()<<" atoms in the primitive cell for "<<n<<" in the conventional cell and "<<c.m_centring<<" lattice points" << std::endl;
    }
  }

  // ------------------------------------------------------------------------------------------------------------------
  // crystal from its YAML description
  inline AtomCrystal atom_crystal_from_yaml( const YAML::Node& node, double default_tol = 0.1 )
  {
    using namespace onika::math;
    if( ! node.IsMap() ) onika::fatal_error() << "lattice: crystal is a map : { structure, a, types } or { cell, positions, types } or { cif }" << std::endl;
    static const std::set<std::string> keys = { "structure","a","c","u","types","cell","positions","space_group","symmetry_operations","cif","symmetry_tolerance" };
    for(const auto& kv : node)
    {
      const std::string k = kv.first.as<std::string>();
      if( keys.find(k) == keys.end() ) onika::fatal_error() << "lattice: unknown crystal key '"<<k<<"' (structure, a, c, u, types, cell, positions, space_group, symmetry_operations, cif, symmetry_tolerance)" << std::endl;
    }
    const double tol = node["symmetry_tolerance"] ? lattice_length( node["symmetry_tolerance"] ) : default_tol;
    AtomCrystal c;
    std::vector<std::string> types;
    if( node["types"] ) for(const auto& t : node["types"]) types.push_back( t.as<std::string>() );
    const int nsrc = ( node["structure"] ? 1 : 0 ) + ( node["cell"] ? 1 : 0 ) + ( node["cif"] ? 1 : 0 );
    if( nsrc != 1 ) onika::fatal_error() << "lattice: crystal needs one of structure, cell (with positions) or cif" << std::endl;

    if( node["structure"] )
    {
      if( ! node["a"] ) onika::fatal_error() << "lattice: crystal structure needs the lattice parameter a" << std::endl;
      const double a = lattice_length( node["a"] );
      const double u = node["u"] ? node["u"].as<double>() : 0.375;
      AtomStructure st;
      if( ! atom_structure( node["structure"].as<std::string>(), u, st ) )
      {
        onika::fatal_error() << "lattice: unknown structure '"<<node["structure"].as<std::string>()<<"' ("<<atom_structure_names()<<")" << std::endl;
      }
      CrystalCell cell;
      cell.a = cell.b = cell.c = a;
      if( st.m_hexagonal )
      {
        cell.c = node["c"] ? lattice_length( node["c"] ) : a * std::sqrt( 8.0/3.0 );
        cell.gamma = 2.0*M_PI/3.0;
      }
      else if( node["c"] ) cell.c = lattice_length( node["c"] );   // tetragonal variant
      c.m_H = cell.matrix();
      c.m_frac = st.m_frac;
      if( types.size() == size_t(st.m_nsub) ) { for(int s : st.m_sub) c.m_type.push_back( types[s] ); }
      else if( types.size() == st.m_frac.size() ) c.m_type = types;
      else onika::fatal_error() << "lattice: structure "<<st.m_name<<" needs "<<st.m_nsub<<" type(s) (one per sublattice) or "<<st.m_frac.size()<<" (one per atom), got "<<types.size() << std::endl;
      std::ostringstream o; o << st.m_name << " a = " << a << " ang"; if( st.m_hexagonal || node["c"] ) o << ", c = " << cell.c << " ang";
      c.m_name = o.str();
    }
    else if( node["cell"] )
    {
      CrystalCell cell;
      if( ! YAML::convert<CrystalCell>::decode( node["cell"], cell ) ) onika::fatal_error() << "lattice: bad crystal cell" << std::endl;
      c.m_H = cell.matrix();
      if( ! node["positions"] ) onika::fatal_error() << "lattice: crystal cell needs positions (fractional)" << std::endl;
      std::vector<Vec3d> pos;
      for(const auto& p : node["positions"]) pos.push_back( Vec3d{ p[0].as<double>() , p[1].as<double>() , p[2].as<double>() } );
      if( types.size() != pos.size() ) onika::fatal_error() << "lattice: crystal needs one type per position ("<<pos.size()<<" positions, "<<types.size()<<" types)" << std::endl;
      std::vector<SymmetryOperation> ops;
      if( node["space_group"] && node["symmetry_operations"] ) onika::fatal_error() << "lattice: give space_group or symmetry_operations, not both" << std::endl;
      if( node["space_group"] ) ops = space_group_operations( node["space_group"].as<std::string>() );
      else if( node["symmetry_operations"] ) for(const auto& o : node["symmetry_operations"]) ops.push_back( parse_symmetry_operation( o.as<std::string>() ) );
      else ops.push_back( parse_symmetry_operation( "x,y,z" ) );
      check_symmetry_group( ops );
      for(size_t i=0;i<pos.size();i++)
      {
        for(const auto& op : ops)
        {
          Vec3d f = op.apply( pos[i] );
          f = f - Vec3d{ std::floor(f.x+1.e-9) , std::floor(f.y+1.e-9) , std::floor(f.z+1.e-9) };
          bool dup = false;
          for(size_t k=0;k<c.m_frac.size() && !dup;k++)
          {
            const Vec3d d = f - c.m_frac[k];
            if( norm( c.m_H * ( d - Vec3d{ std::round(d.x) , std::round(d.y) , std::round(d.z) } ) ) < tol )
            {
              if( c.m_type[k] != types[i] ) onika::fatal_error() << "lattice: positions of "<<types[i]<<" and "<<c.m_type[k]<<" coincide by symmetry" << std::endl;
              dup = true;
            }
          }
          if( ! dup ) { c.m_frac.push_back( f ); c.m_type.push_back( types[i] ); }
        }
      }
      std::ostringstream o; o << "cell, " << pos.size() << " position(s), " << ops.size() << " symmetry operation(s)";
      c.m_name = o.str();
    }
    else
    {
      const YAML::Node cn = node["cif"];
      if( ! cn.IsMap() || ! cn["file"] ) onika::fatal_error() << "lattice: crystal cif needs { file, species_key, species_map, block }" << std::endl;
      const std::string fname = onika::data_file_path( cn["file"].as<std::string>() );
      const auto blocks = read_cif_file( fname );
      const CifBlock* blk = &blocks.front();
      if( cn["block"] )
      {
        blk = nullptr;
        for(const auto& b : blocks) if( b.m_name == cn["block"].as<std::string>() ) blk = &b;
        if( blk == nullptr ) onika::fatal_error() << "lattice: no data block "<<cn["block"].as<std::string>()<<" in "<<fname << std::endl;
      }
      const CrystalCell cell = cif_cell( *blk );
      c.m_H = cell.matrix();
      std::string origin;
      const auto ops = cif_symmetry_operations( *blk, origin );
      const auto sites = cif_sites( *blk );
      const auto atoms = cif_expand_sites( c.m_H, sites, ops, tol );
      const std::string skey = cn["species_key"] ? cn["species_key"].as<std::string>() : "symbol";
      if( skey != "label" && skey != "symbol" ) onika::fatal_error() << "lattice: cif species_key is label or symbol" << std::endl;
      std::map<std::string,std::string> smap;
      if( cn["species_map"] ) for(const auto& kv : cn["species_map"]) smap[ kv.first.as<std::string>() ] = kv.second.as<std::string>();
      for(const auto& a : atoms)
      {
        const std::string key = ( skey == "label" ) ? sites[a.m_site].m_label : sites[a.m_site].m_symbol;
        const auto it = smap.find( key );
        c.m_frac.push_back( a.m_frac );
        c.m_type.push_back( it != smap.end() ? it->second : key );
      }
      std::ostringstream o; o << "CIF " << fname << " (" << sites.size() << " sites, " << ops.size() << " symmetry operations, " << origin << ")";
      c.m_name = o.str();
    }
    atom_crystal_primitive( c, tol );
    return c;
  }

  inline std::string atom_crystal_report( const AtomCrystal& c )
  {
    std::ostringstream o;
    std::map<std::string,int> count;
    for(const auto& t : c.m_type) count[t]++;
    o << c.m_name << " : " << c.m_frac.size() << " atom(s) per cell (";
    bool first = true;
    for(const auto& kv : count) { o << (first?"":", ") << kv.second << " " << kv.first; first = false; }
    o << ")";
    if( c.m_centring > 1 ) o << ", centred : primitive cell of " << c.m_pfrac.size() << " atom(s), vectors " << c.dir_str({1,0,0}) << " " << c.dir_str({0,1,0}) << " " << c.dir_str({0,0,1});
    return o.str();
  }

  // ------------------------------------------------------------------------------------------------------------------
  // supercell N (columns in the basis of H) of the atoms frac : new cell in the frame A1 along x, A2 in xy
  inline void atom_crystal_supercell( const LatticeIMat3& N, Mat3d& H, std::vector<Vec3d>& frac, std::vector<std::string>& type )
  {
    using namespace onika::math;
    const long det = lattice_check_supercell( N );
    const Mat3d Nm = lattice_imat_to_mat( N );
    const Mat3d Ninv = inverse( Nm );
    long lo[3] = {0,0,0}, hi[3] = {0,0,0};
    for(int cx=0;cx<=1;cx++) for(int cy=0;cy<=1;cy++) for(int cz=0;cz<=1;cz++)
    {
      const Vec3d p = Nm * Vec3d{ double(cx), double(cy), double(cz) };
      const double pp[3] = { p.x, p.y, p.z };
      for(int k=0;k<3;k++) { lo[k] = std::min( lo[k] , long(std::floor(pp[k])) - 1 ); hi[k] = std::max( hi[k] , long(std::ceil(pp[k])) + 1 ); }
    }
    std::vector<Vec3d> nf; std::vector<std::string> nt;
    for(long i=lo[0];i<=hi[0];i++) for(long j=lo[1];j<=hi[1];j++) for(long k=lo[2];k<=hi[2];k++)
    {
      for(size_t a=0;a<frac.size();a++)
      {
        const Vec3d s = Ninv * ( frac[a] + Vec3d{ double(i), double(j), double(k) } );
        const double e = 1.e-9;
        if( s.x < -e || s.x >= 1.0-e || s.y < -e || s.y >= 1.0-e || s.z < -e || s.z >= 1.0-e ) continue;
        nf.push_back( Vec3d{ std::max(0.0,s.x) , std::max(0.0,s.y) , std::max(0.0,s.z) } );
        nt.push_back( type[a] );
      }
    }
    if( nf.size() != size_t(det) * frac.size() )
    {
      onika::fatal_error() << "lattice: internal error, supercell of determinant "<<det<<" holds "<<nf.size()<<" atoms for "<<frac.size()<<" per cell" << std::endl;
    }
    H = lattice_cell_of( H * Nm ).matrix();
    frac.swap( nf ); type.swap( nt );
  }

  // termination along the third cell vector : none, auto (the middle of the widest gap between atomic planes), a
  // species name (the widest gap just below a plane holding this species) or a fraction of A3. Returns the report.
  inline std::string atom_crystal_termination( const std::string& term, const Mat3d& H, std::vector<Vec3d>& frac, const std::vector<std::string>& type )
  {
    using namespace onika::math;
    if( term == "none" || frac.empty() ) return std::string();
    const double h3 = std::fabs( determinant(H) ) / norm( cross( column1(H) , column2(H) ) );   // layer thickness (ang)
    const double ptol = 1.e-3 / h3;   // atoms within 1e-3 ang along the normal are one plane
    // planes : distinct s3 levels in [0,1)
    std::vector<std::pair<double,size_t>> s3;
    for(size_t a=0;a<frac.size();a++) { double z = frac[a].z - std::floor(frac[a].z); if( z >= 1.0-1.e-12 ) z = 0.0; s3.push_back( { z , a } ); }
    std::sort( s3.begin(), s3.end() );
    std::vector<double> level; std::vector< std::set<std::string> > level_types;
    for(const auto& p : s3)
    {
      if( level.empty() || p.first - level.back() > ptol ) { level.push_back( p.first ); level_types.push_back( {} ); }
      level_types.back().insert( type[p.second] );
    }
    if( level.size() > 1 && level.front() + 1.0 - level.back() <= ptol ) { for(const auto& t : level_types.back()) level_types.front().insert(t); level.pop_back(); level_types.pop_back(); }
    const size_t nl = level.size();
    double s_cut = 0.0, gap = 0.0;
    std::string what;
    auto gap_below = [&](size_t i) { return i==0 ? level[0] + 1.0 - level[nl-1] : level[i] - level[i-1]; };
    auto mid_below = [&](size_t i) { return i==0 ? 0.5*( level[0] + level[nl-1] - 1.0 ) : 0.5*( level[i] + level[i-1] ); };
    bool is_number = false;
    double num = 0.0;
    try { size_t pos=0; num = std::stod( term, &pos ); is_number = ( pos == term.size() ); } catch(...) { is_number = false; }
    if( is_number ) { s_cut = num; what = "face at " + term + " of A3"; gap = -1.0; }
    else
    {
      bool any = false;
      for(size_t i=0;i<nl;i++)
      {
        if( term != "auto" && level_types[i].find(term) == level_types[i].end() ) continue;
        const double g = gap_below(i);
        if( ! any || g > gap + 1.e-9 ) { gap = g; s_cut = mid_below(i); any = true; }
      }
      if( ! any ) onika::fatal_error() << "lattice: termination '"<<term<<"' : no atomic plane of this species (none, auto, a species name or a fraction of A3)" << std::endl;
      what = ( term == "auto" ) ? "auto" : ( "below a plane of " + term );
    }
    for(auto& f : frac) { f.z -= s_cut; f.z -= std::floor( f.z + 1.e-12 ); }
    std::ostringstream o;
    o << what << ", face at " << s_cut << " of A3 : " << nl << " atomic plane(s) per cell";
    if( gap >= 0.0 ) o << ", " << gap*h3 << " ang between the planes on each side";
    return o.str();
  }

  // z extent (ang) of the atoms of a cell (frame of H, A1 A2 in the xy plane)
  inline void atom_crystal_z_extent( const Mat3d& H, const std::vector<Vec3d>& frac, double& lo, double& hi )
  {
    lo = std::numeric_limits<double>::max(); hi = std::numeric_limits<double>::lowest();
    for(const auto& f : frac) { const double z = ( H * f ).z; lo = std::min(lo,z); hi = std::max(hi,z); }
  }

  // ------------------------------------------------------------------------------------------------------------------
  // grid of the domain, split in blocks over the MPI processes (as bulk_lattice)
  template<class GridT>
  inline void atom_crystal_init_grid( MPI_Comm comm, const Domain& domain, GridT& grid )
  {
    int rank=0, np=1;
    MPI_Comm_rank( comm, &rank ); MPI_Comm_size( comm, &np );
    const GridBlock in_block = { IJK{0,0,0} , domain.grid_dimension() };
    const GridBlock out_block = simple_block_rcb( in_block, np, rank );
    grid.clear_particles();
    grid.set_offset( out_block.start );
    grid.set_origin( domain.bounds().bmin );
    grid.set_cell_size( domain.cell_size() );
    grid.set_dimension( out_block.end - out_block.start );
    grid.rebuild_particle_offsets();
  }

  // box fractional range of the cells of this process (no ghost)
  template<class GridT>
  inline void atom_crystal_local_frac( const GridT& grid, const LatticeBox& box, Vec3d& fmin, Vec3d& fmax )
  {
    const AABB b = grid.grid_bounds_no_ghost();
    fmin = box.frac_of_grid( b.bmin );
    fmax = box.frac_of_grid( b.bmax );
  }

  // a new atom in the cell of this process that holds it (box fractional coordinates f, wrapped) : false if the cell
  // is not one of this process (or a ghost cell)
  template<class GridT>
  inline bool atom_crystal_push( GridT& grid, const LatticeBox& box, const Vec3d& f, unsigned int type, uint64_t id )
  {
    const Vec3d g = box.grid_of_frac( f );
    const IJK loc = grid.locate_cell( g );
    if( ! grid.contains(loc) ) return false;
    const size_t c = grid.cell_index( loc );
    if( grid.is_ghost_cell( c ) ) return false;
    using TupleT = onika::soatl::FieldTuple<field::_rx, field::_ry, field::_rz, field::_id, field::_type>;
    TupleT t( g.x, g.y, g.z, id, type );
    grid.cell(c).push_back( t , grid.cell_allocator() );
    return true;
  }

  // ids of the new atoms (id == marker, in [marker_base, marker_base + n_groups)) : dense, from first_id, group by
  // group, and in each group in the order of the global grid cells, then of the positions in the cell. The ids do
  // not depend on the number of processes. Returns the number of atoms of each group.
  template<class GridT>
  inline std::vector<uint64_t> atom_crystal_assign_ids( MPI_Comm comm, GridT& grid, uint64_t marker_base, size_t n_groups, uint64_t first_id )
  {
    struct Entry { int64_t cell; int64_t group; int64_t count; int64_t rank; };   // rank : grids that are whole on every process
    int rank = 0; MPI_Comm_rank( comm, &rank );
    const size_t ncells = grid.number_of_cells();
    auto cells = grid.cells();
    const IJK dims = grid.dimension(), offset = grid.offset();
    auto key = [](double v) -> int64_t { return int64_t( std::llround( v * 1.e5 ) ); };
    std::vector<Entry> mine;
    std::vector<std::vector<size_t>> order( ncells );
    std::vector<int64_t> cell_global( ncells, -1 );
    for(size_t c=0;c<ncells;c++)
    {
      const size_t n = cells[c].size();
      const uint64_t* id = cells[c][field::id];
      for(size_t p=0;p<n;p++) if( id[p] >= marker_base && id[p] < marker_base + n_groups ) order[c].push_back( p );
      if( order[c].empty() ) continue;
      const IJK loc = grid_index_to_ijk( dims, c );
      const IJK g = loc + offset;
      constexpr int64_t S = int64_t(1) << 20; // global cell order (k, j, i), whatever the grid size
      const int64_t gi = ( ( int64_t(g.k) + S/2 ) * S + ( int64_t(g.j) + S/2 ) ) * S + ( int64_t(g.i) + S/2 );
      cell_global[c] = gi;
      const double* rx = cells[c][field::rx]; const double* ry = cells[c][field::ry]; const double* rz = cells[c][field::rz];
      std::sort( order[c].begin(), order[c].end(), [&](size_t a, size_t b)
      {
        if( id[a] != id[b] ) return id[a] < id[b];
        const int64_t xa = key(rx[a]), xb = key(rx[b]); if( xa != xb ) return xa < xb;
        const int64_t ya = key(ry[a]), yb = key(ry[b]); if( ya != yb ) return ya < yb;
        return key(rz[a]) < key(rz[b]);
      } );
      size_t q = 0;
      while( q < order[c].size() )
      {
        const uint64_t grp = id[ order[c][q] ] - marker_base;
        size_t r = q; while( r < order[c].size() && id[ order[c][r] ] - marker_base == grp ) ++r;
        mine.push_back( Entry{ gi, int64_t(grp), int64_t(r-q), rank } );
        q = r;
      }
    }
    // all the (cell, group, count) entries
    int np = 1; MPI_Comm_size( comm, &np );
    int nmine = int( mine.size() * 4 );
    std::vector<int> sizes( np ), displ( np, 0 );
    MPI_Allgather( &nmine, 1, MPI_INT, sizes.data(), 1, MPI_INT, comm );
    for(int r=1;r<np;r++) displ[r] = displ[r-1] + sizes[r-1];
    std::vector<Entry> all( ( displ[np-1] + sizes[np-1] ) / 4 );
    MPI_Allgatherv( mine.data(), nmine, MPI_INT64_T, all.data(), sizes.data(), displ.data(), MPI_INT64_T, comm );
    auto entry_less = [](const Entry& a, const Entry& b) { return a.group != b.group ? a.group < b.group : ( a.cell != b.cell ? a.cell < b.cell : a.rank < b.rank ); };
    std::sort( all.begin(), all.end(), entry_less );
    std::vector<uint64_t> total( n_groups, 0 ), start( all.size() );
    uint64_t next = first_id;
    for(size_t e=0;e<all.size();e++) { start[e] = next; next += all[e].count; total[ all[e].group ] += all[e].count; }
    for(size_t c=0;c<ncells;c++)
    {
      if( order[c].empty() ) continue;
      uint64_t* id = cells[c][field::id];
      size_t q = 0;
      while( q < order[c].size() )
      {
        const int64_t grp = int64_t( id[ order[c][q] ] - marker_base );
        const Entry k = { cell_global[c], grp, 0, rank };
        const auto it = std::lower_bound( all.begin(), all.end(), k, entry_less );
        uint64_t v = start[ it - all.begin() ];
        while( q < order[c].size() && int64_t( id[ order[c][q] ] - marker_base ) == grp ) { id[ order[c][q] ] = v++; ++q; }
      }
    }
    grid.rebuild_particle_offsets();
    return total;
  }

  inline unsigned int atom_crystal_type_index( const ParticleSpecies& species, const std::string& name )
  {
    for(size_t s=0;s<species.size();s++) if( species[s].name() == name ) return s;
    std::string known;
    for(size_t s=0;s<species.size();s++) known += std::string(" ") + species[s].name();
    onika::fatal_error() << "lattice: unknown species '"<<name<<"', declared species are :"<<known << std::endl;
    return 0;
  }
}

namespace YAML
{
  template<> struct convert< exaStamp::AtomCrystalInput >
  {
    static inline bool decode(const Node& node, exaStamp::AtomCrystalInput& c)
    {
      if( ! node.IsMap() ) { onika::lerr << "crystal is a map : { structure, a, types }, { cell, positions, types } or { cif }" << std::endl; return false; }
      c.m_node = node;
      return true;
    }
  };
}

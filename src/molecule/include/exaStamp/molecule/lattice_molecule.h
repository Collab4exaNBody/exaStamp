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

// Helpers of the lattice_molecule operator : crystal cell, symmetry operations (CIF "x,y,z" strings and a table of
// common space groups of molecular crystals), molecule templates (inline YAML, MDL .mol V2000, Tripos .mol2) and
// covalent radii for automatic bonding.

#include <onika/math/basic_types.h>
#include <onika/math/basic_types_yaml.h>
#include <onika/physics/units.h>
#include <onika/log.h>
#include <yaml-cpp/yaml.h>
#include <exanb/defbox/deformation.h>
#include <exanb/defbox/deformation_math.h>
#include <exaStamp/molecule/molecule_numbering.h>
#include <exaStamp/molecule/polymer_state.h>

#include <string>
#include <vector>
#include <map>
#include <array>
#include <cmath>
#include <cctype>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <limits>
#include <deque>

namespace exaStamp
{
  using onika::math::Vec3d;
  using onika::math::Mat3d;

  // ---------------------------------------------------------------------------------------------------------------
  // YAML scalars : a plain number is taken in the default unit (ang for lengths, degree for angles), otherwise the
  // value carries its own unit and is converted to internal units.
  inline double lattice_molecule_length( const YAML::Node& node )
  {
    double v = 0.0;
    if( YAML::convert<double>::decode(node,v) ) return v; // ang = internal length unit
    return node.as<onika::physics::Quantity>().convert();
  }
  inline double lattice_molecule_angle_rad( const YAML::Node& node )
  {
    double v = 0.0;
    if( YAML::convert<double>::decode(node,v) ) return v * M_PI / 180.0;
    return node.as<onika::physics::Quantity>().convert(); // radians
  }

  // ---------------------------------------------------------------------------------------------------------------
  // crystal cell : a along x, b in the xy plane. Columns of the returned matrix are the cell vectors.
  struct LatticeMoleculeCell
  {
    double a = 0.0, b = 0.0, c = 0.0;            // ang
    double alpha = M_PI/2, beta = M_PI/2, gamma = M_PI/2; // radians

    inline Mat3d matrix() const
    {
      const double ca = std::cos(alpha), cb = std::cos(beta), cg = std::cos(gamma), sg = std::sin(gamma);
      const double v = 1.0 - ca*ca - cb*cb - cg*cg + 2.0*ca*cb*cg;
      if( v <= 0.0 || sg == 0.0 ) onika::fatal_error() << "lattice_molecule: cell angles do not define a cell" << std::endl;
      Mat3d H = { a  , b*cg , c*cb ,
                  0.0, b*sg , c*(ca-cb*cg)/sg ,
                  0.0, 0.0  , c*std::sqrt(v)/sg };
      return H;
    }
  };

  // ---------------------------------------------------------------------------------------------------------------
  // symmetry operation in fractional coordinates : r' = R r + t
  struct SymmetryOperation
  {
    std::array<std::array<double,3>,3> R = {};
    std::array<double,3> t = {0.,0.,0.};
    std::string text;

    inline Vec3d apply(const Vec3d& f) const
    {
      return Vec3d{ R[0][0]*f.x + R[0][1]*f.y + R[0][2]*f.z + t[0] ,
                    R[1][0]*f.x + R[1][1]*f.y + R[1][2]*f.z + t[1] ,
                    R[2][0]*f.x + R[2][1]*f.y + R[2][2]*f.z + t[2] };
    }
  };

  // parses one component, e.g. "-x+1/2", "1/2+y", "x-y", "0.25-z", "2*x"
  inline void parse_symmetry_component( const std::string& full, const std::string& comp, std::array<double,3>& row, double& t )
  {
    row = {0.,0.,0.}; t = 0.0;
    size_t i = 0;
    const size_t n = comp.size();
    if( n == 0 ) onika::fatal_error() << "lattice_molecule: empty component in symmetry operation '"<<full<<"'" << std::endl;
    while( i < n )
    {
      double sign = 1.0;
      if( comp[i]=='+' || comp[i]=='-' ) { if(comp[i]=='-') sign=-1.0; ++i; }
      // optional number, possibly a fraction
      double num = 1.0; bool has_num = false;
      size_t j = i;
      while( j<n && ( std::isdigit(comp[j]) || comp[j]=='.' ) ) ++j;
      if( j > i )
      {
        has_num = true;
        num = std::stod( comp.substr(i,j-i) );
        i = j;
        if( i<n && comp[i]=='/' )
        {
          ++i; j = i;
          while( j<n && ( std::isdigit(comp[j]) || comp[j]=='.' ) ) ++j;
          if( j == i ) onika::fatal_error() << "lattice_molecule: bad fraction in symmetry operation '"<<full<<"'" << std::endl;
          num /= std::stod( comp.substr(i,j-i) );
          i = j;
        }
      }
      if( i<n && comp[i]=='*' ) ++i;
      if( i<n && ( comp[i]=='x' || comp[i]=='y' || comp[i]=='z' ) )
      {
        row[ comp[i]-'x' ] += sign * num;
        ++i;
      }
      else
      {
        if( ! has_num ) onika::fatal_error() << "lattice_molecule: cannot parse symmetry operation '"<<full<<"'" << std::endl;
        t += sign * num;
      }
      if( i<n && comp[i]!='+' && comp[i]!='-' ) onika::fatal_error() << "lattice_molecule: unexpected character '"<<comp[i]<<"' in symmetry operation '"<<full<<"'" << std::endl;
    }
  }

  inline SymmetryOperation parse_symmetry_operation( const std::string& text )
  {
    std::string s;
    for(char ch : text) if( ! std::isspace(static_cast<unsigned char>(ch)) && ch!='\'' && ch!='"' ) s.push_back( std::tolower(static_cast<unsigned char>(ch)) );
    std::vector<std::string> comps;
    std::string cur;
    for(char ch : s) { if( ch==',' ) { comps.push_back(cur); cur.clear(); } else cur.push_back(ch); }
    comps.push_back(cur);
    if( comps.size() != 3 ) onika::fatal_error() << "lattice_molecule: symmetry operation '"<<text<<"' must have 3 components" << std::endl;
    SymmetryOperation op;
    op.text = text;
    for(int k=0;k<3;k++) parse_symmetry_component( text, comps[k], op.R[k], op.t[k] );
    return op;
  }

  inline double frac_mod1( double x ) { x = x - std::floor(x); if( x > 1.0 - 1.e-9 ) x = 0.0; return x; }

  inline bool same_symmetry_operation( const SymmetryOperation& a, const SymmetryOperation& b, double tol = 1.e-6 )
  {
    for(int i=0;i<3;i++)
    {
      for(int j=0;j<3;j++) if( std::fabs(a.R[i][j]-b.R[i][j]) > tol ) return false;
      double d = frac_mod1(a.t[i]) - frac_mod1(b.t[i]);
      d -= std::round(d);
      if( std::fabs(d) > tol ) return false;
    }
    return true;
  }

  // checks that the operations form a group modulo lattice translations (catches typos in user input and in the table)
  inline void check_symmetry_group( const std::vector<SymmetryOperation>& ops )
  {
    SymmetryOperation id = parse_symmetry_operation("x,y,z");
    if( std::none_of(ops.begin(),ops.end(),[&](const SymmetryOperation& o){ return same_symmetry_operation(o,id); }) )
    {
      onika::fatal_error() << "lattice_molecule: the symmetry operations must contain the identity x,y,z" << std::endl;
    }
    for(size_t i=0;i<ops.size();i++) for(size_t j=i+1;j<ops.size();j++)
    {
      if( same_symmetry_operation(ops[i],ops[j]) ) onika::fatal_error() << "lattice_molecule: symmetry operations '"<<ops[i].text<<"' and '"<<ops[j].text<<"' are identical" << std::endl;
    }
    for(const auto& a : ops) for(const auto& b : ops)
    {
      SymmetryOperation c;
      for(int i=0;i<3;i++)
      {
        for(int j=0;j<3;j++) { c.R[i][j]=0.; for(int k=0;k<3;k++) c.R[i][j] += a.R[i][k]*b.R[k][j]; }
        c.t[i] = a.t[i]; for(int k=0;k<3;k++) c.t[i] += a.R[i][k]*b.t[k];
      }
      if( std::none_of(ops.begin(),ops.end(),[&](const SymmetryOperation& o){ return same_symmetry_operation(o,c); }) )
      {
        onika::fatal_error() << "lattice_molecule: symmetry operations are not a group : '"<<a.text<<"' o '"<<b.text<<"' is not in the list" << std::endl;
      }
    }
  }

  // ---------------------------------------------------------------------------------------------------------------
  // space groups of molecular crystals, standard settings of the International Tables (unique axis b for monoclinic)
  // name normalisation : spaces and underscores removed, so "P 21/n", "P2_1/n" and "P 1 21/n 1" are all accepted.
  inline std::string normalize_space_group_name( const std::string& name )
  {
    std::string s;
    for(char ch : name) if( ! std::isspace(static_cast<unsigned char>(ch)) && ch!='_' ) s.push_back(ch);
    static const std::map<std::string,std::string> aliases = {
      {"P121/c1","P21/c"}, {"P121/n1","P21/n"}, {"P121/a1","P21/a"}, {"P1211","P21"}, {"C12/c1","C2/c"}, {"C1c1","Cc"}, {"P12/c1","P2/c"} };
    const auto it = aliases.find(s);
    return it!=aliases.end() ? it->second : s;
  }

  inline const std::map< std::string , std::vector<std::string> > & space_group_table()
  {
    static const std::map< std::string , std::vector<std::string> > table = {
      { "P1"     , { "x,y,z" } },
      { "P-1"    , { "x,y,z", "-x,-y,-z" } },
      { "P21"    , { "x,y,z", "-x,y+1/2,-z" } },
      { "Cc"     , { "x,y,z", "x,-y,z+1/2", "x+1/2,y+1/2,z", "x+1/2,-y+1/2,z+1/2" } },
      { "P2/c"   , { "x,y,z", "-x,y,-z+1/2", "-x,-y,-z", "x,-y,z+1/2" } },
      { "P21/c"  , { "x,y,z", "-x,y+1/2,-z+1/2", "-x,-y,-z", "x,-y+1/2,z+1/2" } },
      { "P21/n"  , { "x,y,z", "-x+1/2,y+1/2,-z+1/2", "-x,-y,-z", "x+1/2,-y+1/2,z+1/2" } },
      { "P21/a"  , { "x,y,z", "-x+1/2,y+1/2,-z", "-x,-y,-z", "x+1/2,-y+1/2,z" } },
      { "C2/c"   , { "x,y,z", "-x,y,-z+1/2", "-x,-y,-z", "x,-y,z+1/2",
                     "x+1/2,y+1/2,z", "-x+1/2,y+1/2,-z+1/2", "-x+1/2,-y+1/2,-z", "x+1/2,-y+1/2,z+1/2" } },
      { "P21212" , { "x,y,z", "-x,-y,z", "-x+1/2,y+1/2,-z", "x+1/2,-y+1/2,-z" } },
      { "P212121", { "x,y,z", "-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "x+1/2,-y+1/2,-z" } },
      { "Pca21"  , { "x,y,z", "-x,-y,z+1/2", "x+1/2,-y,z", "-x+1/2,y,z+1/2" } },
      { "Pna21"  , { "x,y,z", "-x,-y,z+1/2", "x+1/2,-y+1/2,z", "-x+1/2,y+1/2,z+1/2" } },
      { "Pbca"   , { "x,y,z", "-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "x+1/2,-y+1/2,-z",
                     "-x,-y,-z", "x+1/2,y,-z+1/2", "x,-y+1/2,z+1/2", "-x+1/2,y+1/2,z" } },
      { "Fdd2"   , { "x,y,z", "-x,-y,z", "x+1/4,-y+1/4,z+1/4", "-x+1/4,y+1/4,z+1/4",
                     "x,y+1/2,z+1/2", "-x,-y+1/2,z+1/2", "x+1/4,-y+3/4,z+3/4", "-x+1/4,y+3/4,z+3/4",
                     "x+1/2,y,z+1/2", "-x+1/2,-y,z+1/2", "x+3/4,-y+1/4,z+3/4", "-x+3/4,y+1/4,z+3/4",
                     "x+1/2,y+1/2,z", "-x+1/2,-y+1/2,z", "x+3/4,-y+3/4,z+1/4", "-x+3/4,y+3/4,z+1/4" } },
      { "P-421c" , { "x,y,z", "-x,-y,z", "y,-x,-z", "-y,x,-z",
                     "-x+1/2,y+1/2,-z+1/2", "x+1/2,-y+1/2,-z+1/2", "-y+1/2,-x+1/2,z+1/2", "y+1/2,x+1/2,z+1/2" } }
    };
    return table;
  }

  inline std::vector<SymmetryOperation> space_group_operations( const std::string& name )
  {
    const auto& table = space_group_table();
    const auto it = table.find( normalize_space_group_name(name) );
    if( it == table.end() )
    {
      std::string known;
      for(const auto& p : table) known += " " + p.first;
      onika::fatal_error() << "lattice_molecule: unknown space group '"<<name<<"'. Known groups :"<<known
                           << ". Give the operations with symmetry_operations instead." << std::endl;
    }
    std::vector<SymmetryOperation> ops;
    for(const auto& s : it->second) ops.push_back( parse_symmetry_operation(s) );
    return ops;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // covalent radii (ang, Cordero et al. 2008) by atomic number, for automatic bonding. 0 = unknown
  inline double covalent_radius( unsigned int z )
  {
    static const double r[] = { 0.0,
      0.31, 0.28,                                                       // H He
      1.28, 0.96, 0.84, 0.76, 0.71, 0.66, 0.57, 0.58,                   // Li .. Ne
      1.66, 1.41, 1.21, 1.11, 1.07, 1.05, 1.02, 1.06,                   // Na .. Ar
      2.03, 1.76, 1.70, 1.60, 1.53, 1.39, 1.39, 1.32, 1.26, 1.24, 1.32, 1.22, // K .. Zn
      1.22, 1.20, 1.19, 1.20, 1.20, 1.16,                               // Ga .. Kr
      2.20, 1.95, 1.90, 1.75, 1.64, 1.54, 1.47, 1.46, 1.42, 1.39, 1.45, 1.44, // Rb .. Cd
      1.42, 1.39, 1.39, 1.38, 1.39, 1.40 };                             // In .. Xe
    return z < sizeof(r)/sizeof(double) ? r[z] : 0.0;
  }

  inline unsigned int element_atomic_number( std::string sym )
  {
    static const char* el[] = { "", "H","He","Li","Be","B","C","N","O","F","Ne","Na","Mg","Al","Si","P","S","Cl","Ar",
      "K","Ca","Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Se","Br","Kr",
      "Rb","Sr","Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn","Sb","Te","I","Xe" };
    // mol2 atom types are element.hybridisation (C.ar, N.pl3)
    const auto dot = sym.find('.');
    if( dot != std::string::npos ) sym = sym.substr(0,dot);
    for(unsigned int z=1; z<sizeof(el)/sizeof(char*); z++) if( sym == el[z] ) return z;
    return 0;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // molecule template, as read from YAML or from a file, before species resolution
  struct LatticeMoleculeTemplate
  {
    std::string m_name;
    std::vector<std::string> m_atom_key;      // species name, or key to map to a species
    std::vector<unsigned int> m_atom_z;       // atomic number from the file (0 = unknown)
    std::vector<Vec3d> m_atom_pos;            // as given (cartesian ang, or fractional)
    std::vector<double> m_atom_charge;        // template charges (mol2 / inline)
    bool m_has_charges = false;
    bool m_fractional = false;
    std::vector< std::pair<int,int> > m_bonds; // 0-based atom indices
    std::vector< std::array<int,4> > m_connectivity; // ordered neighbour lists (FAtomes Zmatrice), empty if none
    std::vector<int> m_reactivity;             // POLY_* codes (FAtomes Reactivite), empty if none
  };

  // MDL molfile V2000 : cartesian coordinates (ang), element symbols, bond table (1-based)
  inline void read_mdl_molfile( const std::string& file_name, LatticeMoleculeTemplate& tpl )
  {
    std::ifstream f( file_name );
    if( ! f ) onika::fatal_error() << "lattice_molecule: cannot open " << file_name << std::endl;
    std::string line;
    for(int i=0;i<3;i++) std::getline(f,line);
    std::getline(f,line);
    if( line.find("V3000") != std::string::npos ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : V3000 molfiles are not supported, save as V2000" << std::endl;
    if( line.size() < 6 ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bad counts line" << std::endl;
    const int natoms = std::stoi( line.substr(0,3) );
    const int nbonds = std::stoi( line.substr(3,3) );
    for(int i=0;i<natoms;i++)
    {
      std::getline(f,line);
      std::istringstream iss(line);
      double x,y,z; std::string sym;
      if( ! ( iss >> x >> y >> z >> sym ) ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bad atom line '"<<line<<"'" << std::endl;
      tpl.m_atom_key.push_back( sym );
      tpl.m_atom_z.push_back( element_atomic_number(sym) );
      tpl.m_atom_pos.push_back( Vec3d{x,y,z} );
      tpl.m_atom_charge.push_back( 0.0 );
    }
    for(int i=0;i<nbonds;i++)
    {
      std::getline(f,line);
      if( line.size() < 6 ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bad bond line '"<<line<<"'" << std::endl;
      const int a = std::stoi( line.substr(0,3) ), b = std::stoi( line.substr(3,3) );
      tpl.m_bonds.push_back( { a-1 , b-1 } );
    }
  }

  // Tripos mol2 : ATOM lines (id name x y z type [subst_id subst_name charge]), BOND lines (id a1 a2 type), 1-based.
  // species_key : name or type (or element, from the type) chooses the atom column mapped to a species
  inline void read_tripos_mol2( const std::string& file_name, const std::string& species_key, LatticeMoleculeTemplate& tpl )
  {
    std::ifstream f( file_name );
    if( ! f ) onika::fatal_error() << "lattice_molecule: cannot open " << file_name << std::endl;
    std::string line, section;
    std::map<long,int> id_index;
    bool all_charges = true;
    int n_molecules = 0;
    while( std::getline(f,line) )
    {
      if( line.empty() || line[0]=='#' ) continue;
      if( line[0]=='@' )
      {
        section = line;
        while( ! section.empty() && std::isspace(static_cast<unsigned char>(section.back())) ) section.pop_back();
        if( section == "@<TRIPOS>MOLECULE" && ++n_molecules > 1 ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" holds several molecules, one is expected" << std::endl;
        continue;
      }
      std::istringstream iss(line);
      if( section == "@<TRIPOS>ATOM" )
      {
        long id; std::string name, type; double x,y,z;
        if( ! ( iss >> id >> name >> x >> y >> z >> type ) ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bad ATOM line '"<<line<<"'" << std::endl;
        long subst_id; std::string subst_name; double q = 0.0;
        if( ! ( iss >> subst_id >> subst_name >> q ) ) all_charges = false;
        id_index[id] = tpl.m_atom_pos.size();
        std::string key;
        if( species_key == "name" ) key = name;
        else if( species_key == "type" ) key = type;
        else if( species_key == "element" ) { key = type.substr(0,type.find('.')); }
        else onika::fatal_error() << "lattice_molecule: species_key must be name, type or element" << std::endl;
        tpl.m_atom_key.push_back( key );
        tpl.m_atom_z.push_back( element_atomic_number(type) );
        tpl.m_atom_pos.push_back( Vec3d{x,y,z} );
        tpl.m_atom_charge.push_back( q );
      }
      else if( section == "@<TRIPOS>BOND" )
      {
        long id, a, b;
        if( ! ( iss >> id >> a >> b ) ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bad BOND line '"<<line<<"'" << std::endl;
        const auto ia = id_index.find(a), ib = id_index.find(b);
        if( ia==id_index.end() || ib==id_index.end() ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bond to an unknown atom '"<<line<<"'" << std::endl;
        tpl.m_bonds.push_back( { ia->second , ib->second } );
      }
    }
    tpl.m_has_charges = all_charges && ! tpl.m_atom_pos.empty();
  }


  // ---------------------------------------------------------------------------------------------------------------
  // CIF files (Crystallographic Information File, CIF 1.1 syntax) : data items and loops of one data block.
  // Tags are stored in lower case. Values keep their text (quotes removed).
  struct CifBlock
  {
    std::string m_name;
    std::map<std::string,std::string> m_items;
    std::map<std::string,std::vector<std::string>> m_loops;

    inline const std::string* item( std::initializer_list<const char*> tags ) const
    {
      for(const char* t : tags) { const auto it = m_items.find(t); if( it != m_items.end() ) return &it->second; }
      return nullptr;
    }
    inline const std::vector<std::string>* column( std::initializer_list<const char*> tags ) const
    {
      for(const char* t : tags) { const auto it = m_loops.find(t); if( it != m_loops.end() ) return &it->second; }
      return nullptr;
    }
  };

  inline std::string cif_lower( std::string s ) { for(auto& c : s) c = std::tolower(static_cast<unsigned char>(c)); return s; }

  // value is unknown ('?') or inapplicable ('.')
  inline bool cif_missing( const std::string& v ) { return v.empty() || v=="?" || v=="."; }

  // number with optional standard uncertainty, "8.900(2)" -> 8.9
  inline double cif_number( const std::string& v , const std::string& what )
  {
    if( cif_missing(v) ) onika::fatal_error() << "lattice_molecule: CIF value of "<<what<<" is missing" << std::endl;
    std::string s = v.substr( 0 , v.find('(') );
    try { size_t pos = 0; const double x = std::stod(s,&pos); if( pos == s.size() ) return x; } catch(...) {}
    onika::fatal_error() << "lattice_molecule: CIF value '"<<v<<"' of "<<what<<" is not a number" << std::endl;
    return 0.0;
  }

  inline std::vector<CifBlock> read_cif_file( const std::string& file_name )
  {
    std::ifstream f( file_name );
    if( ! f ) onika::fatal_error() << "lattice_molecule: cannot open " << file_name << std::endl;

    // tokens : (text, quoted). Text fields (lines between two lines starting with ';') are single quoted tokens
    std::vector< std::pair<std::string,bool> > tok;
    std::string line;
    while( std::getline(f,line) )
    {
      if( ! line.empty() && line.back()=='\r' ) line.pop_back();
      if( ! line.empty() && line[0]==';' )
      {
        std::string text = line.substr(1);
        bool closed = false;
        while( std::getline(f,line) )
        {
          if( ! line.empty() && line.back()=='\r' ) line.pop_back();
          if( ! line.empty() && line[0]==';' ) { closed = true; break; }
          text += "\n" + line;
        }
        if( ! closed ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : unterminated text field" << std::endl;
        tok.push_back( { text , true } );
        continue;
      }
      size_t i = 0;
      const size_t n = line.size();
      while( i < n )
      {
        while( i<n && std::isspace(static_cast<unsigned char>(line[i])) ) ++i;
        if( i>=n || line[i]=='#' ) break;
        if( line[i]=='\'' || line[i]=='"' )
        {
          const char q = line[i];
          size_t j = i+1;
          while( j<n && !( line[j]==q && ( j+1==n || std::isspace(static_cast<unsigned char>(line[j+1])) ) ) ) ++j;
          if( j>=n ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : unterminated quoted string in '"<<line<<"'" << std::endl;
          tok.push_back( { line.substr(i+1,j-i-1) , true } );
          i = j+1;
        }
        else
        {
          size_t j = i;
          while( j<n && ! std::isspace(static_cast<unsigned char>(line[j])) ) ++j;
          tok.push_back( { line.substr(i,j-i) , false } );
          i = j;
        }
      }
    }

    auto is_keyword = [](const std::pair<std::string,bool>& t) -> bool
    {
      if( t.second ) return false;
      const std::string l = cif_lower(t.first);
      return l[0]=='_' || l=="loop_" || l.compare(0,5,"data_")==0 || l.compare(0,5,"save_")==0 || l=="global_" || l=="stop_";
    };

    std::vector<CifBlock> blocks;
    size_t i = 0;
    while( i < tok.size() )
    {
      const auto& t = tok[i];
      const std::string l = t.second ? std::string() : cif_lower(t.first);
      if( ! t.second && l.compare(0,5,"data_")==0 ) { blocks.push_back( CifBlock{} ); blocks.back().m_name = t.first.substr(5); ++i; continue; }
      if( blocks.empty() ) { ++i; continue; }
      CifBlock& b = blocks.back();
      if( ! t.second && l == "loop_" )
      {
        ++i;
        std::vector<std::string> tags;
        while( i<tok.size() && ! tok[i].second && tok[i].first[0]=='_' ) { tags.push_back( cif_lower(tok[i].first) ); ++i; }
        std::vector<std::string> values;
        while( i<tok.size() && ! is_keyword(tok[i]) ) { values.push_back( tok[i].first ); ++i; }
        if( tags.empty() || values.size() % tags.size() != 0 )
        {
          onika::fatal_error() << "lattice_molecule: "<<file_name<<" : loop with "<<tags.size()<<" tags and "<<values.size()<<" values" << std::endl;
        }
        for(size_t k=0;k<tags.size();k++)
        {
          auto& col = b.m_loops[ tags[k] ];
          col.clear();
          for(size_t v=k; v<values.size(); v+=tags.size()) col.push_back( values[v] );
        }
        continue;
      }
      if( ! t.second && l[0]=='_' )
      {
        if( i+1>=tok.size() || is_keyword(tok[i+1]) ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : no value for "<<t.first << std::endl;
        b.m_items[ l ] = tok[i+1].first;
        i += 2;
        continue;
      }
      ++i;
    }
    if( blocks.empty() ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : no data_ block" << std::endl;
    return blocks;
  }

  // atom site of the asymmetric unit
  struct CifSite
  {
    std::string m_label;
    std::string m_symbol;   // element symbol (type_symbol without charge, or from the label)
    Vec3d m_frac;
  };

  // element symbol from a CIF type symbol ("O2-" -> "O") or label ("C12" -> "C", "Cl3" -> "Cl", "H1A" -> "H")
  inline std::string cif_element( const std::string& s )
  {
    std::string e;
    for(char c : s) { if( std::isalpha(static_cast<unsigned char>(c)) ) e.push_back(c); else break; }
    if( e.empty() ) return e;
    e[0] = std::toupper(static_cast<unsigned char>(e[0]));
    for(size_t k=1;k<e.size();k++) e[k] = std::tolower(static_cast<unsigned char>(e[k]));
    if( e.size() >= 2 && element_atomic_number(e.substr(0,2)) != 0 ) return e.substr(0,2);
    return e.substr(0,1);
  }

  inline LatticeMoleculeCell cif_cell( const CifBlock& b )
  {
    auto num = [&](const char* tag) -> double
    {
      const std::string* v = b.item({tag});
      if( v == nullptr ) onika::fatal_error() << "lattice_molecule: CIF block "<<b.m_name<<" has no "<<tag << std::endl;
      return cif_number( *v , tag );
    };
    LatticeMoleculeCell c;
    c.a = num("_cell_length_a"); c.b = num("_cell_length_b"); c.c = num("_cell_length_c");
    c.alpha = num("_cell_angle_alpha") * M_PI/180.0;
    c.beta  = num("_cell_angle_beta")  * M_PI/180.0;
    c.gamma = num("_cell_angle_gamma") * M_PI/180.0;
    return c;
  }

  // symmetry operations of the block, or of its space group name if the operations are not listed
  inline std::vector<SymmetryOperation> cif_symmetry_operations( const CifBlock& b , std::string& origin )
  {
    std::vector<SymmetryOperation> ops;
    if( const auto* col = b.column({"_space_group_symop_operation_xyz","_symmetry_equiv_pos_as_xyz"}) )
    {
      for(const auto& s : *col) ops.push_back( parse_symmetry_operation(s) );
      origin = std::to_string(ops.size()) + " operations listed in the CIF file";
      return ops;
    }
    if( const auto* v = b.item({"_space_group_symop_operation_xyz","_symmetry_equiv_pos_as_xyz"}) )
    {
      ops.push_back( parse_symmetry_operation(*v) );
      origin = "1 operation listed in the CIF file";
      return ops;
    }
    const std::string* hm = b.item({"_space_group_name_h-m_alt","_symmetry_space_group_name_h-m"});
    if( hm == nullptr || cif_missing(*hm) ) onika::fatal_error() << "lattice_molecule: CIF block "<<b.m_name<<" has neither symmetry operations nor space group name" << std::endl;
    origin = "space group " + *hm + " of the CIF file";
    return space_group_operations( *hm );
  }

  inline std::vector<CifSite> cif_sites( const CifBlock& b )
  {
    const auto* lab = b.column({"_atom_site_label"});
    const auto* fx = b.column({"_atom_site_fract_x"});
    const auto* fy = b.column({"_atom_site_fract_y"});
    const auto* fz = b.column({"_atom_site_fract_z"});
    if( lab==nullptr || fx==nullptr || fy==nullptr || fz==nullptr )
    {
      onika::fatal_error() << "lattice_molecule: CIF block "<<b.m_name<<" needs an atom_site loop with label and fract_x, fract_y, fract_z" << std::endl;
    }
    const auto* sym = b.column({"_atom_site_type_symbol"});
    const auto* occ = b.column({"_atom_site_occupancy"});
    const auto* dis = b.column({"_atom_site_disorder_group"});
    std::vector<CifSite> sites;
    for(size_t i=0;i<lab->size();i++)
    {
      const std::string& l = (*lab)[i];
      if( occ && ! cif_missing((*occ)[i]) && std::fabs( cif_number((*occ)[i],"occupancy of "+l) - 1.0 ) > 1.e-3 )
      {
        onika::fatal_error() << "lattice_molecule: CIF atom "<<l<<" has occupancy "<<(*occ)[i]<<" : disordered structures are not supported, keep one component with occupancy 1" << std::endl;
      }
      if( dis && ! cif_missing((*dis)[i]) )
      {
        onika::fatal_error() << "lattice_molecule: CIF atom "<<l<<" belongs to disorder group "<<(*dis)[i]<<" : disordered structures are not supported" << std::endl;
      }
      CifSite s;
      s.m_label = l;
      s.m_symbol = cif_element( ( sym && ! cif_missing((*sym)[i]) ) ? (*sym)[i] : l );
      s.m_frac = Vec3d{ cif_number((*fx)[i],"fract_x of "+l) , cif_number((*fy)[i],"fract_y of "+l) , cif_number((*fz)[i],"fract_z of "+l) };
      sites.push_back( s );
    }
    if( sites.empty() ) onika::fatal_error() << "lattice_molecule: CIF block "<<b.m_name<<" has no atom" << std::endl;
    return sites;
  }

  // atom of the unit cell, image of a site by a symmetry operation
  struct CifCellAtom
  {
    int m_site = 0;
    int m_op = 0;
    Vec3d m_frac;        // in [0,1)
  };

  inline Vec3d frac_min_image( Vec3d d ) { return d - Vec3d{ std::round(d.x) , std::round(d.y) , std::round(d.z) }; }

  // unit cell atoms : images of the sites, atoms closer than tol (ang) are the same atom (site on a special position)
  inline std::vector<CifCellAtom> cif_expand_sites( const Mat3d& H, const std::vector<CifSite>& sites, const std::vector<SymmetryOperation>& ops, double tol )
  {
    std::vector<CifCellAtom> atoms;
    for(size_t s=0;s<sites.size();s++)
    {
      for(size_t o=0;o<ops.size();o++)
      {
        Vec3d f = ops[o].apply( sites[s].m_frac );
        f = Vec3d{ frac_mod1(f.x) , frac_mod1(f.y) , frac_mod1(f.z) };
        bool dup = false;
        for(const auto& a : atoms)
        {
          if( norm( H * frac_min_image( f - a.m_frac ) ) < tol )
          {
            if( a.m_site != int(s) )
            {
              onika::fatal_error() << "lattice_molecule: CIF atoms "<<sites[s].m_label<<" (by '"<<ops[o].text<<"') and "<<sites[a.m_site].m_label
                                   <<" are closer than "<<tol<<" ang" << std::endl;
            }
            dup = true; break;
          }
        }
        if( ! dup ) atoms.push_back( CifCellAtom{ int(s) , int(o) , f } );
      }
    }
    return atoms;
  }

  // molecule of the unit cell built from bonded atoms
  struct CifMolecule
  {
    std::vector<int> m_atoms;                        // unit cell atom indices, increasing (site, then operation)
    std::vector<Vec3d> m_frac;                       // whole molecule, centre in the unit cell
    std::vector< std::array<int,4> > m_neighbors;    // local indices, increasing
  };

  // bonds : d < bond_tolerance * (r_cov_i + r_cov_j), across periodic boundaries. A molecule that is bonded to its own
  // periodic image (polymer, framework) is an error.
  inline std::vector<CifMolecule> cif_molecules( const Mat3d& H, const std::vector<CifCellAtom>& atoms, const std::vector<double>& rcov,
                                                 double bond_tolerance, const std::vector<std::string>& atom_names )
  {
    const size_t n = atoms.size();
    struct Bond { int j; IJK s; };                   // neighbour j at image shift s : r_j + s - r_i is the bond
    std::vector< std::vector<Bond> > bonds( n );
    for(size_t i=0;i<n;i++) for(size_t j=i;j<n;j++)
    {
      const double rmax = bond_tolerance * ( rcov[i] + rcov[j] );
      const Vec3d d0 = atoms[j].m_frac - atoms[i].m_frac;
      for(int x=-1;x<=1;x++) for(int y=-1;y<=1;y++) for(int z=-1;z<=1;z++)
      {
        if( i==j && x==0 && y==0 && z==0 ) continue;
        if( norm( H * ( d0 + Vec3d{double(x),double(y),double(z)} ) ) >= rmax ) continue;
        if( i==j ) onika::fatal_error() << "lattice_molecule: CIF atom "<<atom_names[i]<<" is bonded to its own periodic image : polymeric or framework crystals are not supported" << std::endl;
        bonds[i].push_back( Bond{ int(j) , IJK{x,y,z} } );
        bonds[j].push_back( Bond{ int(i) , IJK{-x,-y,-z} } );
      }
    }

    std::vector<CifMolecule> mols;
    std::vector<int> visited( n , 0 );
    std::vector<IJK> shift( n , IJK{0,0,0} );
    for(size_t start=0;start<n;start++)
    {
      if( visited[start] ) continue;
      CifMolecule m;
      std::deque<int> queue = { int(start) };
      visited[start] = 1;
      while( ! queue.empty() )
      {
        const int i = queue.front(); queue.pop_front();
        m.m_atoms.push_back( i );
        for(const auto& b : bonds[i])
        {
          const IJK sj = IJK{ shift[i].i + b.s.i , shift[i].j + b.s.j , shift[i].k + b.s.k };
          if( ! visited[b.j] ) { visited[b.j] = 1; shift[b.j] = sj; queue.push_back( b.j ); }
          else if( shift[b.j].i!=sj.i || shift[b.j].j!=sj.j || shift[b.j].k!=sj.k )
          {
            onika::fatal_error() << "lattice_molecule: the molecule of CIF atom "<<atom_names[start]<<" is bonded to its own periodic image : polymeric or framework crystals are not supported" << std::endl;
          }
        }
      }
      std::sort( m.m_atoms.begin() , m.m_atoms.end() );
      std::map<int,int> local;
      for(size_t k=0;k<m.m_atoms.size();k++) local[ m.m_atoms[k] ] = k;
      Vec3d centre = {0.,0.,0.};
      for(int i : m.m_atoms)
      {
        const Vec3d f = atoms[i].m_frac + Vec3d{ double(shift[i].i) , double(shift[i].j) , double(shift[i].k) };
        m.m_frac.push_back( f );
        centre = centre + f;
      }
      centre = centre / double( m.m_atoms.size() );
      const Vec3d cs = { std::floor(centre.x+1.e-9) , std::floor(centre.y+1.e-9) , std::floor(centre.z+1.e-9) };
      for(auto& f : m.m_frac) f = f - cs;
      for(int i : m.m_atoms)
      {
        std::vector<int> nb;
        for(const auto& b : bonds[i]) nb.push_back( local.at(b.j) );
        std::sort( nb.begin() , nb.end() );
        if( nb.size() > 4 ) onika::fatal_error() << "lattice_molecule: CIF atom "<<atom_names[i]<<" has "<<nb.size()<<" bonds, 4 at most (check bond_tolerance)" << std::endl;
        std::array<int,4> a = {-1,-1,-1,-1};
        for(size_t k=0;k<nb.size();k++) a[k] = nb[k];
        m.m_neighbors.push_back( a );
      }
      mols.push_back( std::move(m) );
    }
    return mols;
  }


  // ---------------------------------------------------------------------------------------------------------------
  // Stamp FAtomes file as a molecule template : atom type names (species names, the 'nom' of the atom types),
  // cartesian positions (PositionDesAtomesCart), individual charges (ModificationChargeDesAtomes, otherwise the charge
  // of the atom type), connectivity (Zmatrice, neighbour order kept) and reactivity (Reactivite). The molecules of the
  // file are numbered from the bonds in increasing order of their smallest atom id (as idmol in read_fatomes_mol);
  // molecule_index selects one (-1 : the file must hold a single molecule). The molecule is made whole with the
  // periodic cell of the file (maille_long, maille_angle).
  inline void read_fatomes_template( const std::string& file_name, long molecule_index, LatticeMoleculeTemplate& tpl )
  {
    std::ifstream f( file_name );
    if( ! f ) onika::fatal_error() << "lattice_molecule: cannot open " << file_name << std::endl;
    std::vector<std::string> lines;
    {
      std::string line;
      while( std::getline(f,line) )
      {
        const auto com = line.find('*');
        if( com != std::string::npos ) line = line.substr(0,com);
        while( ! line.empty() && std::isspace(static_cast<unsigned char>(line.back())) ) line.pop_back();
        size_t b = 0; while( b<line.size() && std::isspace(static_cast<unsigned char>(line[b])) ) ++b;
        if( b < line.size() ) lines.push_back( line.substr(b) );
      }
    }
    auto unit_name = [](std::string u) -> std::string
    {
      static const std::map<std::string,std::string> rep = { {"deg","degree"}, {"metre","m"} };
      const auto it = rep.find(u);
      return it!=rep.end() ? it->second : u;
    };

    std::map<std::string,double> type_charge;
    std::string cur_type;
    double La=0., Lb=0., Lc=0., an_a=90., an_b=90., an_c=90.;
    bool cell_read = false;
    std::vector<std::string> atype;
    std::vector<Vec3d> pos;
    std::vector<double> charge;
    std::vector< std::array<int64_t,4> > con;
    std::vector<int> react;
    bool has_con = false;

    auto count_after = [&](size_t& i, const std::string& kw) -> size_t
    {
      if( i+1 >= lines.size() ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : no count after "<<kw << std::endl;
      ++i;
      return std::stoul( lines[i] );
    };

    for(size_t i=0;i<lines.size();i++)
    {
      std::istringstream iss( lines[i] );
      std::string kw; iss >> kw;
      if( kw == "nom" ) { iss >> cur_type; }
      else if( kw == "charge" && ! cur_type.empty() )
      {
        double q; std::string u; iss >> q >> u;
        type_charge[cur_type] = onika::physics::make_quantity( q , u.empty() ? "e-" : u ).convert();
      }
      else if( kw == "maille_long" && ! cell_read ) { iss >> La >> Lb >> Lc; }
      else if( kw == "maille_angle" && ! cell_read ) { iss >> an_a >> an_b >> an_c; cell_read = true; }
      else if( kw == "PositionDesAtomesCart" )
      {
        std::string u; iss >> u; u = unit_name( u.empty() ? "ang" : u );
        const size_t n = count_after( i , kw );
        for(size_t k=0;k<n;k++)
        {
          std::istringstream l( lines.at(++i) );
          std::string t; double x,y,z;
          if( ! ( l >> t >> x >> y >> z ) ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bad position line '"<<lines[i]<<"'" << std::endl;
          atype.push_back( t );
          pos.push_back( Vec3d{ onika::physics::make_quantity(x,u).convert() , onika::physics::make_quantity(y,u).convert() , onika::physics::make_quantity(z,u).convert() } );
        }
        charge.assign( n , 0.0 );
        for(size_t k=0;k<n;k++)
        {
          const auto it = type_charge.find( atype[k] );
          if( it == type_charge.end() ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : atom type "<<atype[k]<<" has no description" << std::endl;
          charge[k] = it->second;
        }
        con.assign( n , std::array<int64_t,4>{-1,-1,-1,-1} );
      }
      else if( kw == "ModificationChargeDesAtomes" )
      {
        std::string u; iss >> u; u = unit_name( u.empty() ? "e-" : u );
        const size_t n = count_after( i , kw );
        for(size_t k=0;k<n;k++)
        {
          std::istringstream l( lines.at(++i) );
          int64_t id; double q; l >> id >> q;
          if( id < 0 || size_t(id) >= charge.size() ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bad atom id "<<id<<" in ModificationChargeDesAtomes" << std::endl;
          charge[id] = onika::physics::make_quantity(q,u).convert();
        }
      }
      else if( kw == "Zmatrice" )
      {
        const size_t n = count_after( i , kw );
        has_con = true;
        for(size_t k=0;k<n;k++)
        {
          std::istringstream l( lines.at(++i) );
          int64_t id, c[4] = {-1,-1,-1,-1};
          l >> id >> c[0] >> c[1] >> c[2] >> c[3];
          if( id < 0 || size_t(id) >= con.size() ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bad atom id "<<id<<" in Zmatrice" << std::endl;
          for(int m=0;m<4;m++) con[id][m] = c[m];
        }
      }
      else if( kw == "Reactivite" )
      {
        const size_t n = count_after( i , kw );
        react.assign( atype.size() , POLY_INERT );
        for(size_t k=0;k<n;k++)
        {
          std::istringstream l( lines.at(++i) );
          int64_t id; std::string rn; l >> id >> rn;
          int r = POLY_INERT;
          if( id < 0 || size_t(id) >= react.size() ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : bad atom id in Reactivite entry '"<<lines[i]<<"'" << std::endl;
          if( ! polymer_reactivity_from_name(rn,r) ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : Reactivite entry '"<<lines[i]<<"' : "<<polymer_reactivity_name_error(rn) << std::endl;
          react[id] = r;
        }
      }
    }
    const size_t n = atype.size();
    if( n == 0 ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : no PositionDesAtomesCart section" << std::endl;
    if( ! has_con ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : no Zmatrice section (bonds)" << std::endl;

    // molecules of the file, numbered as read_fatomes_mol does
    std::vector<uint64_t> ids( n ), mol_index;
    std::vector< std::array<uint64_t,4> > ucon( n );
    for(size_t k=0;k<n;k++) { ids[k] = k; for(int m=0;m<4;m++) ucon[k][m] = con[k][m] < 0 ? std::numeric_limits<uint64_t>::max() : uint64_t(con[k][m]); }
    const size_t nmol = number_molecules_by_connectivity( ids, ucon, mol_index );
    if( molecule_index < 0 )
    {
      if( nmol != 1 ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" holds "<<nmol<<" molecules : choose one with the template key molecule (0 to "<<nmol-1<<")" << std::endl;
      molecule_index = 0;
    }
    if( size_t(molecule_index) >= nmol ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" holds "<<nmol<<" molecules, molecule "<<molecule_index<<" does not exist" << std::endl;

    std::vector<int> local( n , -1 );
    std::vector<size_t> atoms;
    for(size_t k=0;k<n;k++) if( mol_index[k] == uint64_t(molecule_index) ) { local[k] = atoms.size(); atoms.push_back(k); }

    // whole molecule : each atom at the image closest to the neighbour it was reached from
    Mat3d H = onika::math::make_identity_matrix();
    const bool periodic = cell_read && La > 0.0 && Lb > 0.0 && Lc > 0.0;
    if( periodic )
    {
      if( an_a!=90 || an_b!=90 || an_c!=90 ) H = deformation_to_matrix( Deformation{ { an_a*M_PI/180, an_b*M_PI/180, an_c*M_PI/180 } , { La , Lb , Lc } } );
      else H = onika::math::make_diagonal_matrix( Vec3d{ La , Lb , Lc } );
    }
    const Mat3d inv_H = inverse(H);
    std::vector<Vec3d> wpos( n );
    std::vector<int> done( n , 0 );
    std::vector<size_t> stack = { atoms.front() };
    wpos[ atoms.front() ] = pos[ atoms.front() ];
    done[ atoms.front() ] = 1;
    while( ! stack.empty() )
    {
      const size_t a = stack.back(); stack.pop_back();
      for(int m=0;m<4;m++)
      {
        const int64_t b = con[a][m];
        if( b < 0 || done[b] ) continue;
        Vec3d d = pos[b] - pos[a];
        if( periodic ) d = H * frac_min_image( inv_H * d );
        wpos[b] = wpos[a] + d;
        done[b] = 1;
        stack.push_back( b );
      }
    }

    tpl.m_atom_key.clear(); tpl.m_atom_z.clear(); tpl.m_atom_pos.clear(); tpl.m_atom_charge.clear();
    tpl.m_connectivity.clear(); tpl.m_reactivity.clear(); tpl.m_bonds.clear();
    for(size_t a : atoms)
    {
      tpl.m_atom_key.push_back( atype[a] );
      tpl.m_atom_z.push_back( 0 );
      tpl.m_atom_pos.push_back( wpos[a] );
      tpl.m_atom_charge.push_back( charge[a] );
      std::array<int,4> nb = {-1,-1,-1,-1};
      for(int m=0;m<4;m++)
      {
        const int64_t b = con[a][m];
        if( b < 0 ) continue;
        if( local[b] < 0 ) onika::fatal_error() << "lattice_molecule: "<<file_name<<" : atom "<<a<<" is bonded to atom "<<b<<" of another molecule" << std::endl;
        nb[m] = local[b];
      }
      tpl.m_connectivity.push_back( nb );
      if( ! react.empty() ) tpl.m_reactivity.push_back( react[a] );
    }
    tpl.m_has_charges = true;
  }

}

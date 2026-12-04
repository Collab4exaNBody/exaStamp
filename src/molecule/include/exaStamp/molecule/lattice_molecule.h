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

#include <string>
#include <vector>
#include <map>
#include <array>
#include <cmath>
#include <cctype>
#include <fstream>
#include <sstream>
#include <algorithm>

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

}

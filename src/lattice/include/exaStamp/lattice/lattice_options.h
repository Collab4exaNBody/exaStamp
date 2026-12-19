// Licensed to the Apache Software Foundation (ASF) under one or more contributor license agreements. See the NOTICE
// file distributed with this work for additional information regarding copyright ownership. The ASF licenses this
// file to you under the Apache License, Version 2.0 (the "License"); you may not use this file except in compliance
// with the License. You may obtain a copy of the License at http://www.apache.org/licenses/LICENSE-2.0
// Unless required by applicable law or agreed to in writing, software distributed under the License is distributed
// on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the License for
// the specific language governing permissions and limitations under the License.
#pragma once

// Options shared by the crystal builders (oriented_lattice, polycrystal and the molecular crystal builder) : orientation, explicit
// supercell, bicrystal (common in-plane supercell of two crystals) and match, with their YAML decoders, and the
// bicrystal search.

#include <exaStamp/lattice/crystallography.h>
#include <exaStamp/lattice/lattice_orientation.h>
#include <onika/log.h>
#include <yaml-cpp/yaml.h>

#include <set>
#include <string>
#include <sstream>
#include <algorithm>

namespace exaStamp
{
  // orientation of the crystal : plane (hkl) normal to z, optional direction [uvw] of the plane along x
  struct LatticeOrientation
  {
    LatticeIVec3 m_plane = {0,0,1};
    LatticeIVec3 m_x_direction = {0,0,0};
    long m_max_index = 6;
    bool m_orthogonal = false;
  };
  // append : in-plane matching of the crystal to the domain (bicrystals)
  struct LatticeMatch
  {
    double m_max_strain = 0.02;
    long m_max_index = 12;
    bool m_free_twist = true;
    double m_twist = 0.0;        // radians, if not free
    bool m_has_directions = false;             // p, q given as directions of the crystal
    LatticeIVec3 m_directions[2] = { {0,0,0} , {0,0,0} };
    long m_directions_den = 1;                 // directions = m_directions / m_directions_den (fractions, centred cells)
  };
  // bicrystal : the in-plane supercell is chosen so that a second crystal (cell, plane) fits it
  struct LatticeBicrystal
  {
    CrystalCell m_cell;
    bool m_has_cell = false;
    YAML::Node m_crystal;                      // oriented_lattice : the second crystal (default : the same crystal)
    LatticeIVec3 m_plane = {0,0,1};
    LatticeIVec3 m_x_direction = {0,0,0};
    long m_max_index = 6;
    double m_max_strain = 0.02;
    double m_min_length = 25.0;
    double m_max_length = 60.0;
    LatticeIVec3 m_parallel_first = {0,0,0};   // direction of the first crystal along B1 (x), 0 : free
    LatticeIVec3 m_parallel_second = {0,0,0};  // direction of the second crystal along B1, 0 : free
    bool m_fixed_misorientation = false;
    double m_misorientation = 0.0;             // radians
    double m_misorientation_tolerance = 0.5*M_PI/180.0;
    int m_objective = LATTICE_SMALLEST_BOX;
    long m_candidates = 5;
    bool m_has_directions = false;             // box vectors B1, B2 given as directions of the first crystal
    LatticeIVec3 m_directions[2] = { {0,0,0} , {0,0,0} };
    long m_directions_den = 1;
    bool m_orthogonal = false;                 // A3 of the second crystal along the normal (as its orientation: orthogonal)
    bool m_rectangular = false;                // B2 normal to B1 (set by the builder with orientation: orthogonal)
    long m_layers = 0;                         // layers of the second crystal : the extension is computed
    double m_gap = 3.0;                        // ang, both faces
    std::string m_termination = "auto";        // of the second crystal
  };
  // explicit supercell : the three new cell vectors in the basis (a, b, c)
  struct LatticeSupercell
  {
    LatticeIMat3 m_vectors = { LatticeIVec3{1,0,0} , LatticeIVec3{0,1,0} , LatticeIVec3{0,0,1} };
  };
}

namespace YAML
{
  inline bool lattice_ivec( const Node& n, exaStamp::LatticeIVec3& v, const char* what )
  {
    if( ! n.IsSequence() || n.size() != 3 ) { onika::lerr << "lattice: "<<what<<" needs 3 integers [u,v,w]" << std::endl; return false; }
    for(int k=0;k<3;k++) v[k] = n[k].as<long>();
    return true;
  }
  // two directions, with integer or fractional components ("1/2") : v = num / den, den the common denominator
  inline bool lattice_two_rvec( const Node& n, exaStamp::LatticeIVec3 v[2], long& den, const char* what )
  {
    if( ! n.IsSequence() || n.size() != 2 || ! n[0].IsSequence() || ! n[1].IsSequence() || n[0].size() != 3 || n[1].size() != 3 )
    { onika::lerr << "lattice: "<<what<<" needs 2 directions [ [u,v,w], [u,v,w] ]" << std::endl; return false; }
    long num[2][3], dn[2][3];
    den = 1;
    for(int d=0;d<2;d++) for(int k=0;k<3;k++)
    {
      const std::string t = n[d][k].as<std::string>();
      const auto sl = t.find('/');
      try
      {
        if( sl == std::string::npos ) { num[d][k] = std::stol(t); dn[d][k] = 1; }
        else { num[d][k] = std::stol(t.substr(0,sl)); dn[d][k] = std::stol(t.substr(sl+1)); }
      }
      catch(...) { onika::lerr << "lattice: "<<what<<" : '"<<t<<"' is not an integer or a fraction p/q" << std::endl; return false; }
      if( dn[d][k] <= 0 ) { onika::lerr << "lattice: "<<what<<" : bad denominator in '"<<t<<"'" << std::endl; return false; }
      den = den / exaStamp::lattice_gcd(den,dn[d][k]) * dn[d][k];
    }
    for(int d=0;d<2;d++) for(int k=0;k<3;k++) v[d][k] = num[d][k] * ( den / dn[d][k] );
    return true;
  }
  inline bool lattice_two_ivec( const Node& n, exaStamp::LatticeIVec3 v[2], const char* what )
  {
    if( ! n.IsSequence() || n.size() != 2 ) { onika::lerr << "lattice: "<<what<<" needs 2 directions [ [u,v,w], [u,v,w] ]" << std::endl; return false; }
    return lattice_ivec( n[0], v[0], what ) && lattice_ivec( n[1], v[1], what );
  }
  template<> struct convert< exaStamp::CrystalCell >
  {
    static inline bool decode(const Node& node, exaStamp::CrystalCell& c)
    {
      if( ! node.IsMap() ) return false;
      for(const char* k : {"a","b","c"}) if( ! node[k] ) { onika::lerr << "lattice: cell needs a, b and c" << std::endl; return false; }
      c.a = exaStamp::lattice_length( node["a"] );
      c.b = exaStamp::lattice_length( node["b"] );
      c.c = exaStamp::lattice_length( node["c"] );
      if( node["alpha"] ) c.alpha = exaStamp::lattice_angle_rad( node["alpha"] );
      if( node["beta"]  ) c.beta  = exaStamp::lattice_angle_rad( node["beta"] );
      if( node["gamma"] ) c.gamma = exaStamp::lattice_angle_rad( node["gamma"] );
      return true;
    }
  };
  template<> struct convert< exaStamp::LatticeOrientation >
  {
    static inline bool ivec( const Node& n, exaStamp::LatticeIVec3& v, const char* what )
    {
      if( ! n.IsSequence() || n.size() != 3 ) { onika::lerr << "lattice: orientation "<<what<<" needs 3 integers" << std::endl; return false; }
      for(int k=0;k<3;k++) v[k] = n[k].as<long>();
      return true;
    }
    static inline bool decode(const Node& node, exaStamp::LatticeOrientation& o)
    {
      if( ! node.IsMap() || ! node["plane"] ) { onika::lerr << "lattice: orientation needs plane: [h,k,l]" << std::endl; return false; }
      for(const auto& kv : node)
      {
        const std::string k = kv.first.as<std::string>();
        if( k!="plane" && k!="x_direction" && k!="max_index" && k!="orthogonal" ) { onika::lerr << "lattice: unknown orientation key '"<<k<<"' (plane, x_direction, max_index, orthogonal)" << std::endl; return false; }
      }
      if( ! ivec( node["plane"], o.m_plane, "plane" ) ) return false;
      if( node["x_direction"] && ! ivec( node["x_direction"], o.m_x_direction, "x_direction" ) ) return false;
      if( node["max_index"] ) o.m_max_index = node["max_index"].as<long>();
      if( node["orthogonal"] ) o.m_orthogonal = node["orthogonal"].as<bool>();
      return true;
    }
  };
  template<> struct convert< exaStamp::LatticeMatch >
  {
    static inline bool decode(const Node& node, exaStamp::LatticeMatch& m)
    {
      if( node.IsScalar() && node.as<std::string>() == "true" ) return true;
      if( ! node.IsMap() ) { onika::lerr << "lattice: match is true or { max_strain, max_index, twist }" << std::endl; return false; }
      for(const auto& kv : node)
      {
        const std::string k = kv.first.as<std::string>();
        if( k!="max_strain" && k!="max_index" && k!="twist" && k!="directions" ) { onika::lerr << "lattice: unknown match key '"<<k<<"' (max_strain, max_index, twist, directions)" << std::endl; return false; }
      }
      if( node["directions"] ) { if( ! lattice_two_rvec( node["directions"], m.m_directions, m.m_directions_den, "match directions" ) ) return false; m.m_has_directions = true; }
      if( node["max_strain"] ) m.m_max_strain = node["max_strain"].as<double>();
      if( node["max_index"] ) m.m_max_index = node["max_index"].as<long>();
      if( node["twist"] )
      {
        if( node["twist"].IsScalar() && node["twist"].as<std::string>() == "free" ) m.m_free_twist = true;
        else { m.m_free_twist = false; m.m_twist = exaStamp::lattice_angle_rad( node["twist"] ); }
      }
      return true;
    }
  };
  template<> struct convert< exaStamp::LatticeBicrystal >
  {
    static inline bool decode(const Node& node, exaStamp::LatticeBicrystal& b)
    {
      if( ! node.IsMap() || ! node["plane"] ) { onika::lerr << "lattice: bicrystal needs the plane of the second crystal" << std::endl; return false; }
      for(const auto& kv : node)
      {
        const std::string k = kv.first.as<std::string>();
        static const std::set<std::string> keys = { "cell","crystal","plane","x_direction","max_index","max_strain","min_length","max_length",
                                                    "parallel","misorientation","misorientation_tolerance","objective","candidates","directions",
                                                    "layers","gap","termination","orthogonal" };
        if( keys.find(k) == keys.end() )
        { onika::lerr << "lattice: unknown bicrystal key '"<<k<<"' (cell, crystal, plane, x_direction, max_index, max_strain, min_length, max_length, parallel, misorientation, misorientation_tolerance, objective, candidates, directions, layers, gap, termination, orthogonal)" << std::endl; return false; }
      }
      if( node["parallel"] )
      {
        const Node pn = node["parallel"];
        if( ! pn.IsMap() ) { onika::lerr << "lattice: bicrystal parallel is { first: [u,v,w], second: [u,v,w] }" << std::endl; return false; }
        for(const auto& kv : pn) { const std::string k = kv.first.as<std::string>(); if( k!="first" && k!="second" ) { onika::lerr << "lattice: bicrystal parallel keys are first and second" << std::endl; return false; } }
        if( pn["first"] && ! lattice_ivec( pn["first"], b.m_parallel_first, "bicrystal parallel first" ) ) return false;
        if( pn["second"] && ! lattice_ivec( pn["second"], b.m_parallel_second, "bicrystal parallel second" ) ) return false;
      }
      if( node["misorientation"] )
      {
        if( node["misorientation"].IsScalar() && node["misorientation"].as<std::string>() == "free" ) b.m_fixed_misorientation = false;
        else { b.m_fixed_misorientation = true; b.m_misorientation = exaStamp::lattice_angle_rad( node["misorientation"] ); }
      }
      if( node["misorientation_tolerance"] ) b.m_misorientation_tolerance = exaStamp::lattice_angle_rad( node["misorientation_tolerance"] );
      if( node["objective"] )
      {
        const std::string o = node["objective"].as<std::string>();
        if( o == "smallest_box" ) b.m_objective = exaStamp::LATTICE_SMALLEST_BOX;
        else if( o == "smallest_strain" ) b.m_objective = exaStamp::LATTICE_SMALLEST_STRAIN;
        else if( o == "smallest_misorientation" ) b.m_objective = exaStamp::LATTICE_SMALLEST_TWIST;
        else { onika::lerr << "lattice: bicrystal objective is smallest_box, smallest_strain or smallest_misorientation" << std::endl; return false; }
      }
      if( node["candidates"] ) b.m_candidates = node["candidates"].as<long>();
      if( node["layers"] ) b.m_layers = node["layers"].as<long>();
      if( node["gap"] ) b.m_gap = exaStamp::lattice_length( node["gap"] );
      if( node["termination"] ) b.m_termination = node["termination"].as<std::string>();
      if( node["orthogonal"] ) b.m_orthogonal = node["orthogonal"].as<bool>();
      if( node["directions"] ) { if( ! lattice_two_rvec( node["directions"], b.m_directions, b.m_directions_den, "bicrystal directions" ) ) return false; b.m_has_directions = true; }
      if( node["cell"] ) { if( ! convert<exaStamp::CrystalCell>::decode( node["cell"], b.m_cell ) ) return false; b.m_has_cell = true; }
      if( node["crystal"] ) b.m_crystal = node["crystal"];
      exaStamp::LatticeOrientation o;
      Node on; on["plane"] = node["plane"]; if( node["x_direction"] ) on["x_direction"] = node["x_direction"]; if( node["max_index"] ) on["max_index"] = node["max_index"];
      if( ! convert<exaStamp::LatticeOrientation>::decode( on, o ) ) return false;
      b.m_plane = o.m_plane; b.m_x_direction = o.m_x_direction; b.m_max_index = o.m_max_index;
      if( node["max_strain"] ) b.m_max_strain = node["max_strain"].as<double>();
      if( node["min_length"] ) b.m_min_length = exaStamp::lattice_length( node["min_length"] );
      if( node["max_length"] ) b.m_max_length = exaStamp::lattice_length( node["max_length"] );
      return true;
    }
  };
  template<> struct convert< exaStamp::LatticeSupercell >
  {
    static inline bool decode(const Node& node, exaStamp::LatticeSupercell& s)
    {
      if( ! node.IsSequence() || node.size() != 3 ) { onika::lerr << "lattice: supercell is 3 vectors [ [n1,n2,n3], [..], [..] ]" << std::endl; return false; }
      for(int i=0;i<3;i++)
      {
        if( ! node[i].IsSequence() || node[i].size() != 3 ) { onika::lerr << "lattice: supercell vector "<<i+1<<" needs 3 integers" << std::endl; return false; }
        for(int k=0;k<3;k++) s.m_vectors[i][k] = node[i][k].as<long>();
      }
      return true;
    }
  };
}


namespace exaStamp
{
  // cell parameters (a along x, b in the xy plane) of the cell vectors Hs
  inline CrystalCell lattice_cell_of( const Mat3d& Hs )
  {
    using namespace onika::math;
    const Vec3d A1 = column1(Hs), A2 = column2(Hs), A3 = column3(Hs);
    CrystalCell c;
    c.a = norm(A1); c.b = norm(A2); c.c = norm(A3);
    c.alpha = std::acos( dot(A2,A3) / (c.b*c.c) );
    c.beta  = std::acos( dot(A1,A3) / (c.a*c.c) );
    c.gamma = std::acos( dot(A1,A2) / (c.a*c.b) );
    return c;
  }

  struct LatticeBicrystalSearch
  {
    LatticeIMat3 m_N2;                 // oriented supercell of the second crystal
    LatticeCommonSupercell m_choice;   // in-plane supercell chosen
    std::string m_report;
  };

  // bicrystal : common in-plane supercell of the first crystal (cell H, current supercell N, updated : N <- N M)
  // and of the second one (bc)
  inline LatticeBicrystalSearch lattice_bicrystal_search( const Mat3d& H, LatticeIMat3& N, const LatticeBicrystal& bc, const Mat3d& H2,
                                                          const LatticeIndexing& ix1 = LatticeIndexing{}, const LatticeIndexing& ix2 = LatticeIndexing{} )
  {
    using namespace onika::math;
    LatticeBicrystalSearch res;
      // plane lattices of both crystals, in their oriented frames (normal along z)
      const Mat3d H1o = lattice_cell_of( H * lattice_imat_to_mat(N) ).matrix();
      const auto o2 = lattice_oriented_supercell( H2, bc.m_plane, bc.m_x_direction, bc.m_max_index, ix2 );
      const LatticeIMat3& N2 = o2.m_supercell;
      const Mat3d H2o = lattice_cell_of( H2 * lattice_imat_to_mat(N2) ).matrix();
      LatticeCommonOptions opt;
      opt.min_len = bc.m_min_length; opt.max_len = bc.m_max_length; opt.max_strain = bc.m_max_strain;
      opt.objective = bc.m_objective; opt.keep = std::max( 1L , bc.m_candidates );
      const LatticeIMat3 N1 = N;
      const LatticeIVec3 zero = {0,0,0};
      if( bc.m_parallel_first != zero && std::fabs( ( inverse( lattice_imat_to_mat(N1) ) * lattice_dvec(bc.m_parallel_first) ).z ) > 1.e-6 )
      {
        onika::fatal_error() << "lattice: bicrystal parallel first "<<ix1.dir(bc.m_parallel_first)<<" is not in the plane of the first crystal" << std::endl;
      }
      if( bc.m_parallel_second != zero && lattice_idot( bc.m_parallel_second, lattice_reduce(bc.m_plane) ) != 0 )
      {
        onika::fatal_error() << "lattice: bicrystal parallel second "<<ix2.dir(bc.m_parallel_second)<<" is not in the plane "<<ix2.plane(bc.m_plane)<<" of the second crystal" << std::endl;
      }
      long fi=0,fj=0,fk=0,fl=0;
      if( bc.m_has_directions )
      {
        if( bc.m_directions_den != 1 ) onika::fatal_error() << "lattice: bicrystal directions with fractions : only for a crystal given in a centred conventional cell" << std::endl;
        if( ! lattice_plane_coords( N1, bc.m_directions[0], fi, fj ) || ! lattice_plane_coords( N1, bc.m_directions[1], fk, fl ) )
        {
          onika::fatal_error() << "lattice: bicrystal directions "<<ix1.dir(bc.m_directions[0])<<" , "<<ix1.dir(bc.m_directions[1])<<" are not lattice vectors of the plane of the first crystal" << std::endl;
        }
        opt.min_len = 0.0; opt.max_len = std::max( norm( H1o * Vec3d{double(fi),double(fj),0.} ) , norm( H1o * Vec3d{double(fk),double(fl),0.} ) ) * 1.0001;
      }
      opt.box_filter = [&](long i, long j, long k, long l) -> bool
      {
        if( bc.m_has_directions ) return i==fi && j==fj && k==fk && l==fl;
        if( bc.m_rectangular )
        {
          const Vec3d b1 = H1o * Vec3d{ double(i), double(j), 0. }, b2 = H1o * Vec3d{ double(k), double(l), 0. };
          if( std::fabs( dot(b1,b2) ) > 1.e-6 * norm(b1) * norm(b2) ) return false;
        }
        if( bc.m_parallel_first != zero && ! lattice_parallel( lattice_plane_uvw(N1,i,j) , bc.m_parallel_first ) ) return false;
        return true;
      };
      opt.second_filter = [&](long i, long j, long k, long l, double mis) -> bool
      {
        (void) k; (void) l;
        if( bc.m_parallel_second != zero && ! lattice_parallel( lattice_plane_uvw(N2,i,j) , bc.m_parallel_second ) ) return false;
        if( bc.m_fixed_misorientation && std::fabs( lattice_wrap_angle( mis - bc.m_misorientation ) ) > bc.m_misorientation_tolerance ) return false;
        return true;
      };
      LatticeCommonSupercell closest;
      const auto cands = lattice_common_supercells( column1(H1o), column2(H1o), column1(H2o), column2(H2o), opt, closest );
      auto describe = [&](const LatticeCommonSupercell& c, bool yaml) -> std::string
      {
        std::ostringstream o;
        const auto u1 = lattice_plane_uvw(N1,c.i,c.j), u2 = lattice_plane_uvw(N1,c.k,c.l);
        const auto w1 = lattice_plane_uvw(N2,c.m.i,c.m.j), w2 = lattice_plane_uvw(N2,c.m.k,c.m.l);
        const double l1 = norm( H1o * Vec3d{double(c.i),double(c.j),0.} ), l2 = norm( H1o * Vec3d{double(c.k),double(c.l),0.} );
        o << "box "<<l1<<" x "<<l2<<" ang ("<<c.area<<" ang^2, plane cells "<<std::labs(c.i*c.l-c.j*c.k)<<" x "<<std::labs(c.m.i*c.m.l-c.m.j*c.m.k)<<"), strain "<<c.m.max_strain()*100<<" % ("<<c.m.strain1*100<<" , "<<c.m.strain2*100<<"), misorientation "<<c.misorientation*180/M_PI<<" degree"
          << "\n                     B1 = "<<ix1.dir(u1)<<" (first) || "<<ix2.dir(w1)<<" (second) , B2 = "<<ix1.dir(u2)<<" (first) ~ "<<ix2.dir(w2)<<" (second)";
        if( yaml ) o << "\n                     bicrystal: { directions: [ "<<ix1.dir(u1)<<", "<<ix1.dir(u2)<<" ] }  match: { directions: [ "<<ix2.dir(w1)<<", "<<ix2.dir(w2)<<" ] }";
        return o.str();
      };
      if( cands.empty() )
      {
        if( closest.found ) onika::fatal_error() << "lattice: bicrystal : no in-plane supercell within max_strain "<<bc.m_max_strain*100<<" % and the constraints. Closest : "<<describe(closest,false)<<" : raise max_length or max_strain" << std::endl;
        onika::fatal_error() << "lattice: bicrystal : no in-plane supercell with lengths in ["<<opt.min_len<<", "<<opt.max_len<<"] ang meets the constraints within 3 x max_strain" << std::endl;
      }
      static const char* objname[] = { "smallest box", "smallest strain", "smallest misorientation" };
      std::ostringstream o;
      o << "second crystal plane "<<ix2.plane(bc.m_plane)<<" : "<<o2.m_report << std::endl
        << "                   misorientation : angle about z from A1 of the first crystal "<<ix1.dir(N1[0])<<" to A1' of the second "<<ix2.dir(N2[0]) << std::endl
        << "                   "<<cands.size()<<" candidate(s), "<<objname[bc.m_objective]<<" first :";
      for(size_t c=0;c<cands.size();c++) o << std::endl << "                   "<<(c==0?"* ":"  ")<<c+1<<". "<<describe(cands[c],true);
      res.m_report = o.str();
      res.m_N2 = N2;
      const auto& cs = cands.front();
      res.m_choice = cs;
      // N <- N M, M columns (i,j,0), (k,l,0), (0,0,1)
      const LatticeIMat3 N0 = N;
      for(int r=0;r<3;r++)
      {
        N[0][r] = cs.i*N0[0][r] + cs.j*N0[1][r];
        N[1][r] = cs.k*N0[0][r] + cs.l*N0[1][r];
      }
    return res;
  }
}

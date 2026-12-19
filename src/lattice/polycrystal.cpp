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

#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <onika/math/basic_types_stream.h>
#include <onika/math/basic_types_operators.h>
#include <onika/math/basic_types_yaml.h>
#include <onika/math/basic_types_accessors.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/lattice/atom_crystal.h>
#include <exanb/grid_cell_particles/particle_region.h>

#include <vector>
#include <string>
#include <sstream>
#include <fstream>
#include <iomanip>
#include <limits>
#include <random>
#include <set>
#include <algorithm>
#include <mpi.h>

namespace exaStamp
{
  struct PolycrystalTessellationInput { YAML::Node m_node; };
  struct PolycrystalOrientationsInput { YAML::Node m_node; };
}

namespace YAML
{
  template<> struct convert< exaStamp::PolycrystalTessellationInput >
  {
    static inline bool decode(const Node& node, exaStamp::PolycrystalTessellationInput& t)
    {
      if( ! node.IsMap() ) { onika::lerr << "tessellation is a map : { type: voronoi|laguerre|regular|explicit, grains or grain_size, ... }" << std::endl; return false; }
      t.m_node = node; return true;
    }
  };
  template<> struct convert< exaStamp::PolycrystalOrientationsInput >
  {
    static inline bool decode(const Node& node, exaStamp::PolycrystalOrientationsInput& o)
    {
      if( ! node.IsMap() && ! node.IsScalar() ) { onika::lerr << "orientations is random or a map : { type: random|fiber|near|list, ... }" << std::endl; return false; }
      o.m_node = node; return true;
    }
  };
}

namespace exaStamp
{
  using namespace exanb;

  // ------------------------------------------------------------------------------------------------------------------
  // deterministic random numbers (the same on every process and every platform)
  struct PolyRandom
  {
    std::mt19937_64 m_gen;
    explicit PolyRandom( uint64_t seed ) : m_gen( seed ) {}
    inline double uniform() { return double( m_gen() >> 11 ) * ( 1.0 / 9007199254740992.0 ); }
    inline double normal() { double u = uniform(); while( u <= 0.0 ) u = uniform(); return std::sqrt( -2.0 * std::log(u) ) * std::cos( 2.0 * M_PI * uniform() ); }
    inline Vec3d unit_vector() { const double z = 2.0*uniform()-1.0, p = 2.0*M_PI*uniform(), r = std::sqrt(std::max(0.0,1.0-z*z)); return Vec3d{ r*std::cos(p), r*std::sin(p), z }; }
  };

  // rotations (active : a vector of the crystal frame -> the sample frame)
  inline Mat3d poly_rows( const Vec3d& a, const Vec3d& b, const Vec3d& c ) { return Mat3d{ a.x,a.y,a.z, b.x,b.y,b.z, c.x,c.y,c.z }; }
  inline Mat3d poly_transpose( const Mat3d& m ) { return Mat3d{ m.m11,m.m21,m.m31, m.m12,m.m22,m.m32, m.m13,m.m23,m.m33 }; }
  inline Mat3d poly_axis_angle( Vec3d u, double a )
  {
    u = u / norm(u);
    const double c = std::cos(a), s = std::sin(a), t = 1.0 - c;
    return Mat3d{ t*u.x*u.x+c,     t*u.x*u.y-s*u.z, t*u.x*u.z+s*u.y,
                  t*u.x*u.y+s*u.z, t*u.y*u.y+c,     t*u.y*u.z-s*u.x,
                  t*u.x*u.z-s*u.y, t*u.y*u.z+s*u.x, t*u.z*u.z+c };
  }
  inline Mat3d poly_euler( double p1, double P, double p2 ) // Bunge : O = Rz(phi1) Rx(Phi) Rz(phi2)
  {
    return poly_axis_angle( Vec3d{0,0,1}, p1 ) * poly_axis_angle( Vec3d{1,0,0}, P ) * poly_axis_angle( Vec3d{0,0,1}, p2 );
  }
  inline void poly_to_euler( const Mat3d& O, double& p1, double& P, double& p2 )
  {
    P = std::acos( std::max( -1.0, std::min( 1.0, O.m33 ) ) );
    if( std::fabs( std::sin(P) ) > 1.e-6 ) { p1 = std::atan2( O.m13, -O.m23 ); p2 = std::atan2( O.m31, O.m32 ); }
    else { p1 = std::atan2( O.m21, O.m11 ); p2 = 0.0; }
    if( p1 < 0.0 ) p1 += 2.0*M_PI;
    if( p2 < 0.0 ) p2 += 2.0*M_PI;
  }
  inline Mat3d poly_random_rotation( PolyRandom& r ) // uniform (Shoemake)
  {
    const double u1 = r.uniform(), u2 = r.uniform(), u3 = r.uniform();
    const double a = std::sqrt(1.0-u1), b = std::sqrt(u1);
    const double x = a*std::sin(2*M_PI*u2), y = a*std::cos(2*M_PI*u2), z = b*std::sin(2*M_PI*u3), w = b*std::cos(2*M_PI*u3);
    return Mat3d{ 1-2*(y*y+z*z), 2*(x*y-z*w),   2*(x*z+y*w),
                  2*(x*y+z*w),   1-2*(x*x+z*z), 2*(y*z-x*w),
                  2*(x*z-y*w),   2*(y*z+x*w),   1-2*(x*x+y*y) };
  }
  inline Mat3d poly_align( Vec3d a, Vec3d b ) // rotation taking the direction a to b
  {
    a = a / norm(a); b = b / norm(b);
    const Vec3d c = cross( a, b );
    const double s = norm(c), d = dot( a, b );
    if( s < 1.e-12 )
    {
      if( d > 0.0 ) return onika::math::make_identity_matrix();
      Vec3d p = cross( a, std::fabs(a.x) < 0.9 ? Vec3d{1,0,0} : Vec3d{0,1,0} );
      return poly_axis_angle( p, M_PI );
    }
    return poly_axis_angle( c, std::atan2( s, d ) );
  }
  // spread : rotation by |N(0,spread)| about a random axis
  inline Mat3d poly_spread( PolyRandom& r, double spread )
  {
    if( spread <= 0.0 ) return onika::math::make_identity_matrix();
    const Vec3d u = r.unit_vector();
    return poly_axis_angle( u, std::fabs( r.normal() ) * spread );
  }

  inline Vec3d poly_vec3( const YAML::Node& n, const char* what )
  {
    if( ! n.IsSequence() || n.size() != 3 ) onika::fatal_error() << "polycrystal: "<<what<<" is a list of 3 numbers" << std::endl;
    return Vec3d{ n[0].as<double>(), n[1].as<double>(), n[2].as<double>() };
  }
  inline Vec3d poly_length3( const YAML::Node& n, const char* what )
  {
    if( ! n.IsSequence() || n.size() < 2 || n.size() > 3 ) onika::fatal_error() << "polycrystal: "<<what<<" is a list of 2 or 3 lengths" << std::endl;
    return Vec3d{ lattice_length(n[0]), lattice_length(n[1]), n.size()==3 ? lattice_length(n[2]) : 0.0 };
  }
  inline void poly_check_keys( const YAML::Node& n, const std::set<std::string>& keys, const char* what )
  {
    for(const auto& kv : n)
    {
      const std::string k = kv.first.as<std::string>();
      if( keys.find(k) == keys.end() )
      {
        std::string l; for(const auto& s : keys) l += ( l.empty() ? "" : ", " ) + s;
        onika::fatal_error() << "polycrystal: unknown "<<what<<" key '"<<k<<"' ("<<l<<")" << std::endl;
      }
    }
  }

  // ------------------------------------------------------------------------------------------------------------------
  template<typename GridT>
  class Polycrystal : public OperatorNode
  {
    static constexpr uint64_t MARK = uint64_t(1) << 62;

    ADD_SLOT( MPI_Comm              , mpi                 , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( Domain                , domain              , INPUT_OUTPUT );
    ADD_SLOT( GridT                 , grid                , INPUT_OUTPUT );
    ADD_SLOT( ParticleSpecies       , species             , INPUT , REQUIRED , DocString{"Declared species"} );
    ADD_SLOT( AtomCrystalInput      , crystal             , INPUT , REQUIRED , DocString{"Crystal of the grains, as oriented_lattice : { structure: FCC, a: 3.615 ang, types: [Cu] }, { cell, positions, types, space_group } or { cif }"} );
    ADD_SLOT( Vec3d                 , size                , INPUT , REQUIRED , DocString{"Box lengths (ang), orthorhombic box from the origin"} );
    ADD_SLOT( PolycrystalTessellationInput , tessellation , INPUT , REQUIRED , DocString{"Grains : { type: voronoi | laguerre | regular | explicit, grains: N or grain_size: d, columnar: false, min_seed_distance, radius_sigma (laguerre), arrangement and grid and jitter (regular), seeds and weights or radii (explicit) }"} );
    ADD_SLOT( PolycrystalOrientationsInput , orientations , INPUT , OPTIONAL , DocString{"Orientations of the grains : random (default), { type: fiber, axis: [u,v,w] or plane: [h,k,l], direction: [0,0,1], spread }, { type: near, euler: [phi1,Phi,phi2] or plane and x_direction, spread }, { type: list, grains: [ {euler} or {plane, x_direction} , ... ], spread }. Angles in degree, Bunge convention"} );
    ADD_SLOT( long                  , seed                , INPUT , 0 , DocString{"Seed of the random numbers (seeds, radii, orientations)"} );
    ADD_SLOT( double                , min_distance        , INPUT , 0.0 , DocString{"Grain boundaries : of two atoms of different grains closer than this distance (ang), the one of the higher grain index is not created"} );
    ADD_SLOT( bool                  , merge               , INPUT , false , DocString{"With min_distance : the atom that is kept moves to the middle of the pair (or to the mean of the atoms removed for it)"} );
    ADD_SLOT( std::string           , grain_file          , INPUT , std::string("") , DocString{"CSV file with one line per grain : seed, weight, Bunge angles, orientation matrix, atoms, first and last id, equivalent diameter"} );
    ADD_SLOT( ParticleRegions       , particle_regions    , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG     , region              , INPUT , OPTIONAL , DocString{"Only the atoms inside this region (or boolean expression of regions) are created"} );

    struct Seed { Vec3d p; double w = 0.0; };
    struct Grain { Vec3d s; double w = 0.0; Mat3d O, M, Minv; };
    struct Cand { Vec3d p; double w; uint32_t grain; uint32_t image; };
    struct Pt { Vec3d x; uint32_t grain; uint32_t image; uint32_t type; bool own; };

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(
Polycrystal generator. The box (size, orthorhombic, periodic as the domain says) is split into grains by a tessellation
of seeds, and each grain is filled with the crystal (as oriented_lattice : built-in structure, cell and positions, CIF)
in its own orientation, with its lattice anchored at its seed. Grains that cross a periodic face are whole crystals.

Tessellations (tessellation: { type }) :
  voronoi  : random seeds (grains: N or grain_size: d, the equivalent sphere diameter), optional min_seed_distance.
  laguerre : power diagram, random seeds with weights w = r^2, r lognormal (radius_sigma, default 0.3) : a spread
             of grain sizes. Grains whose power cell is empty are reported.
  regular  : seeds on an arrangement of grid: [nx,ny,nz] cells : sc (cubes), bcc (truncated octahedra), fcc (rhombic
             dodecahedra), hex (columnar hexagons, grid [nx,ny] of centred rectangular cells), with jitter (fraction of
             the spacing).
  explicit : seeds: [[x,y,z], ...] (ang), with optional weights (ang^2) or radii (ang) : a Laguerre diagram.
  columnar: true : distances in the xy plane only (columnar grains along z). Make the box height a multiple of the
             lattice period along z of the grains (fiber texture along z) : the grains are not periodic along z
             otherwise (a warning tells how many).

Orientations (Bunge Euler angles in degree, O = Rz(phi1) Rx(Phi) Rz(phi2) maps the crystal frame to the box frame) :
  random : uniform. fiber : the crystal direction axis (or the normal of plane) along the box direction (default z),
  random rotation about it. near : around one orientation (euler, or plane normal to z with x_direction along x).
  list : one orientation per grain. spread (degree) : rotation by |N(0,spread)| about a random axis for each grain.

min_distance removes, of two atoms of different grains closer than it, the one of the higher grain index (merge: the
kept atom moves to the middle). Ids are dense and grain by grain : grain k has the ids after those of grains < k;
grain_file lists the grains with their id ranges.
)EOF";
    }

    inline void execute() override final
    {
      int rank=0, np=1;
      MPI_Comm_rank(*mpi, &rank);
      MPI_Comm_size(*mpi, &np);
      lout << "========= polycrystal ===========" << std::endl;

      const AtomCrystal X = atom_crystal_from_yaml( crystal->m_node );
      const Vec3d L = *size;
      if( L.x <= 0.0 || L.y <= 0.0 || L.z <= 0.0 ) fatal_error() << "polycrystal: size must be positive" << std::endl;
      const bool per[3] = { domain->periodic_boundary_x(), domain->periodic_boundary_y(), domain->periodic_boundary_z() };
      const double dmin = *min_distance;
      if( dmin < 0.0 ) fatal_error() << "polycrystal: min_distance must be positive" << std::endl;
      if( *merge && dmin <= 0.0 ) fatal_error() << "polycrystal: merge needs min_distance" << std::endl;
      PolyRandom rng( uint64_t( *seed ) * 0x9E3779B97F4A7C15ull + 12345 );

      // ---------------- seeds
      const YAML::Node& T = tessellation->m_node;
      poly_check_keys( T, { "type","grains","grain_size","columnar","min_seed_distance","radius_sigma","arrangement","grid","jitter","seeds","weights","radii" }, "tessellation" );
      const std::string ttype = T["type"] ? T["type"].as<std::string>() : std::string("voronoi");
      const bool columnar = T["columnar"] ? T["columnar"].as<bool>() : false;
      const double vol = columnar ? L.x*L.y : L.x*L.y*L.z;
      std::vector<Seed> seeds;
      std::string tess_report;
      auto n_from = [&]() -> long
      {
        if( T["grains"] && T["grain_size"] ) fatal_error() << "polycrystal: give grains or grain_size, not both" << std::endl;
        if( T["grains"] ) return T["grains"].as<long>();
        if( T["grain_size"] )
        {
          const double d = lattice_length( T["grain_size"] );
          const double v1 = columnar ? M_PI*d*d/4.0 : M_PI*d*d*d/6.0;
          return std::max( 1L, std::lround( vol / v1 ) );
        }
        fatal_error() << "polycrystal: tessellation "<<ttype<<" needs grains or grain_size" << std::endl;
        return 0;
      };
      // squared distance with the metric of the tessellation (xy only when columnar), minimum image
      auto dist2_min_image = [&](const Vec3d& a, const Vec3d& b) -> double
      {
        double d[3] = { a.x-b.x, a.y-b.y, a.z-b.z };
        const double l[3] = { L.x, L.y, L.z };
        for(int k=0;k<3;k++) if( per[k] ) d[k] -= l[k] * std::round( d[k] / l[k] );
        if( columnar ) d[2] = 0.0;
        return d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
      };
      auto random_point = [&]() -> Vec3d { return Vec3d{ rng.uniform()*L.x, rng.uniform()*L.y, columnar ? 0.0 : rng.uniform()*L.z }; };

      if( ttype == "voronoi" || ttype == "laguerre" )
      {
        const long n = n_from();
        if( n < 1 ) fatal_error() << "polycrystal: grains must be at least 1" << std::endl;
        const double dseed = T["min_seed_distance"] ? lattice_length( T["min_seed_distance"] ) : 0.0;
        for(long i=0;i<n;i++)
        {
          Vec3d p = random_point();
          long tries = 0;
          while( dseed > 0.0 )
          {
            bool ok = true;
            for(const auto& s : seeds) if( dist2_min_image( p, s.p ) < dseed*dseed ) { ok = false; break; }
            if( ok ) break;
            if( ++tries > 10000 ) fatal_error() << "polycrystal: cannot place "<<n<<" seeds at least "<<dseed<<" ang apart (placed "<<i<<") : lower min_seed_distance" << std::endl;
            p = random_point();
          }
          seeds.push_back( Seed{ p, 0.0 } );
        }
        std::ostringstream o;
        o << ttype << ", "<<n<<" random seeds";
        if( dseed > 0.0 ) o << " at least "<<dseed<<" ang apart";
        if( ttype == "laguerre" )
        {
          const double sigma = T["radius_sigma"] ? T["radius_sigma"].as<double>() : 0.3;
          const double r0 = 0.5 * ( columnar ? std::sqrt( vol / n ) : std::cbrt( vol / n ) );
          for(auto& s : seeds) { const double r = r0 * std::exp( sigma * rng.normal() - 0.5*sigma*sigma ); s.w = r*r; }
          o << ", lognormal radii (sigma "<<sigma<<", mean "<<r0<<" ang), weights r^2";
        }
        tess_report = o.str();
      }
      else if( ttype == "regular" )
      {
        const std::string arr = T["arrangement"] ? T["arrangement"].as<std::string>() : std::string("bcc");
        if( ! T["grid"] || ! T["grid"].IsSequence() ) fatal_error() << "polycrystal: regular tessellation needs grid: [nx,ny,nz] (or [nx,ny] for hex)" << std::endl;
        std::vector<long> g; for(const auto& v : T["grid"]) g.push_back( v.as<long>() );
        while( g.size() < 3 ) g.push_back( 1 );
        std::vector<Vec3d> basis;
        if( arr == "sc" ) basis = { {0,0,0} };
        else if( arr == "bcc" ) basis = { {0,0,0}, {0.5,0.5,0.5} };
        else if( arr == "fcc" ) basis = { {0,0,0}, {0.5,0.5,0}, {0.5,0,0.5}, {0,0.5,0.5} };
        else if( arr == "hex" ) { basis = { {0,0,0}, {0.5,0.5,0} }; g[2] = 1; }
        else fatal_error() << "polycrystal: unknown arrangement '"<<arr<<"' (sc, bcc, fcc, hex)" << std::endl;
        if( arr == "hex" && ! columnar ) fatal_error() << "polycrystal: arrangement hex needs columnar: true" << std::endl;
        const double jitter = T["jitter"] ? T["jitter"].as<double>() : 0.0;
        const Vec3d sp = { L.x/g[0], L.y/g[1], L.z/g[2] };
        for(long i=0;i<g[0];i++) for(long j=0;j<g[1];j++) for(long k=0;k<g[2];k++) for(const auto& b : basis)
        {
          Vec3d p = { (i+b.x+0.25)*sp.x, (j+b.y+0.25)*sp.y, columnar ? 0.0 : (k+b.z+0.25)*sp.z };
          if( jitter > 0.0 ) { p.x += jitter*sp.x*(rng.uniform()-0.5); p.y += jitter*sp.y*(rng.uniform()-0.5); if( ! columnar ) p.z += jitter*sp.z*(rng.uniform()-0.5); }
          seeds.push_back( Seed{ p, 0.0 } );
        }
        std::ostringstream o;
        o << "regular "<<arr<<", grid "<<g[0]<<" x "<<g[1]; if( arr != "hex" ) o << " x "<<g[2];
        o << " ("<<seeds.size()<<" seeds)"; if( jitter > 0.0 ) o << ", jitter "<<jitter;
        if( arr == "hex" ) o << ", regular hexagons for L.y / ny = sqrt(3) L.x / nx (now "<<sp.y/sp.x<<", ideal "<<std::sqrt(3.0)<<")";
        tess_report = o.str();
      }
      else if( ttype == "explicit" )
      {
        if( ! T["seeds"] || ! T["seeds"].IsSequence() ) fatal_error() << "polycrystal: explicit tessellation needs seeds: [[x,y,z], ...]" << std::endl;
        for(const auto& s : T["seeds"]) { Vec3d p = poly_length3( s, "a seed" ); if( columnar ) p.z = 0.0; seeds.push_back( Seed{ p, 0.0 } ); }
        if( T["weights"] && T["radii"] ) fatal_error() << "polycrystal: give weights or radii, not both" << std::endl;
        const YAML::Node wn = T["weights"] ? T["weights"] : T["radii"];
        if( wn )
        {
          if( ! wn.IsSequence() || wn.size() != seeds.size() ) fatal_error() << "polycrystal: one weight (or radius) per seed" << std::endl;
          for(size_t i=0;i<seeds.size();i++) { const double v = wn[i].as<double>(); seeds[i].w = T["radii"] ? v*v : v; }
        }
        std::ostringstream o; o << "explicit, "<<seeds.size()<<" seeds"<<( wn ? " with weights (Laguerre)" : "" );
        tess_report = o.str();
      }
      else fatal_error() << "polycrystal: unknown tessellation type '"<<ttype<<"' (voronoi, laguerre, regular, explicit)" << std::endl;
      if( columnar ) tess_report += ", columnar along z";
      const size_t ng = seeds.size();
      if( ng == 0 ) fatal_error() << "polycrystal: no seed" << std::endl;

      // ---------------- orientations
      std::vector<Mat3d> orient( ng );
      std::string orient_report;
      {
        const Mat3d Hc = X.m_H;
        const Mat3d Hinv_t = poly_transpose( inverse( Hc ) );
        auto plane_frame = [&](const YAML::Node& n) -> Mat3d
        {
          const Vec3d hkl = poly_vec3( n["plane"], "plane" );
          Vec3d nz = Hinv_t * hkl; nz = nz / norm(nz);
          Vec3d x;
          if( n["x_direction"] )
          {
            x = Hc * poly_vec3( n["x_direction"], "x_direction" );
            if( std::fabs( dot(x,nz) ) > 1.e-6 * norm(x) ) fatal_error() << "polycrystal: x_direction is not in the plane" << std::endl;
          }
          else x = cross( nz, std::fabs(nz.x) < 0.9 ? Vec3d{1,0,0} : Vec3d{0,1,0} );
          x = x / norm(x);
          return poly_rows( x, cross( nz, x ), nz );
        };
        auto one = [&](const YAML::Node& n, const char* what) -> Mat3d
        {
          if( what != nullptr ) poly_check_keys( n, { "euler","plane","x_direction" }, what );
          if( n["euler"] ) { const Vec3d e = poly_vec3( n["euler"], "euler" ) * ( M_PI/180.0 ); return poly_euler( e.x, e.y, e.z ); }
          if( n["plane"] ) return plane_frame( n );
          fatal_error() << "polycrystal: an orientation is { euler: [phi1,Phi,phi2] } or { plane: [h,k,l], x_direction: [u,v,w] }" << std::endl;
          return Mat3d{};
        };
        std::string otype = "random";
        YAML::Node on;
        if( orientations.has_value() )
        {
          on = orientations->m_node;
          if( on.IsScalar() ) otype = on.as<std::string>();
          else { poly_check_keys( on, { "type","axis","plane","direction","spread","euler","x_direction","grains" }, "orientations" ); otype = on["type"] ? on["type"].as<std::string>() : std::string("random"); }
        }
        const double spread = ( on.IsMap() && on["spread"] ) ? on["spread"].as<double>() * M_PI/180.0 : 0.0;
        std::ostringstream o;
        if( otype == "random" )
        {
          for(auto& O : orient) O = poly_random_rotation( rng );
          o << "random (uniform)";
        }
        else if( otype == "fiber" )
        {
          if( on["axis"] && on["plane"] ) fatal_error() << "polycrystal: fiber : give axis or plane, not both" << std::endl;
          Vec3d a;
          if( on["axis"] ) { a = Hc * poly_vec3( on["axis"], "axis" ); o << "fiber, crystal direction "<<poly_vec3(on["axis"],"axis"); }
          else if( on["plane"] ) { a = Hinv_t * poly_vec3( on["plane"], "plane" ); o << "fiber, normal of the plane "<<poly_vec3(on["plane"],"plane"); }
          else fatal_error() << "polycrystal: fiber needs axis: [u,v,w] or plane: [h,k,l]" << std::endl;
          const Vec3d d = on["direction"] ? poly_vec3( on["direction"], "direction" ) : Vec3d{0,0,1};
          const Mat3d A = poly_align( a, d );
          for(auto& O : orient) O = poly_spread( rng, spread ) * poly_axis_angle( d, 2.0*M_PI*rng.uniform() ) * A;
          o << " along "<<d;
        }
        else if( otype == "near" )
        {
          const Mat3d O0 = one( on, nullptr );
          for(auto& O : orient) O = poly_spread( rng, spread ) * O0;
          o << "near one orientation";
        }
        else if( otype == "list" )
        {
          if( ! on["grains"] || ! on["grains"].IsSequence() ) fatal_error() << "polycrystal: orientations list needs grains: [ {euler: [..]} or {plane, x_direction}, ... ]" << std::endl;
          if( on["grains"].size() < ng ) fatal_error() << "polycrystal: orientations list has "<<on["grains"].size()<<" orientation(s) for "<<ng<<" grains" << std::endl;
          for(size_t g=0;g<ng;g++) orient[g] = poly_spread( rng, spread ) * one( on["grains"][g], "orientation" );
          o << "list";
        }
        else fatal_error() << "polycrystal: unknown orientations type '"<<otype<<"' (random, fiber, near, list)" << std::endl;
        if( spread > 0.0 ) o << ", spread "<<spread*180/M_PI<<" degree";
        orient_report = o.str();
      }

      // ---------------- grains : lattice of the primitive cell in the box frame, anchored at the seed
      std::vector<Grain> grains( ng );
      for(size_t g=0;g<ng;g++)
      {
        grains[g].s = seeds[g].p; grains[g].w = seeds[g].w; grains[g].O = orient[g];
        grains[g].M = orient[g] * X.m_Hp; grains[g].Minv = inverse( grains[g].M );
      }
      std::vector<unsigned int> tid( X.m_ptype.size() );
      for(size_t a=0;a<tid.size();a++) tid[a] = atom_crystal_type_index( *species, X.m_ptype[a] );

      // columnar : grains periodic along z ?
      size_t non_periodic_z = 0;
      if( columnar && per[2] )
      {
        for(const auto& gr : grains)
        {
          const Vec3d n = gr.Minv * Vec3d{0,0,L.z};
          if( std::fabs(n.x-std::round(n.x)) > 1.e-4 || std::fabs(n.y-std::round(n.y)) > 1.e-4 || std::fabs(n.z-std::round(n.z)) > 1.e-4 ) ++ non_periodic_z;
        }
      }

      // ---------------- domain and grid
      const double cell_size = domain->cell_size() > 0.0 ? domain->cell_size() : 8.0;
      domain->set_cell_size( cell_size );
      const IJK dims = { static_cast<ssize_t>(std::ceil(L.x/cell_size)) , static_cast<ssize_t>(std::ceil(L.y/cell_size)) , static_cast<ssize_t>(std::ceil(L.z/cell_size)) };
      domain->set_grid_dimension( dims );
      const Vec3d dom_size = dims * cell_size;
      domain->set_bounds( { {0.0,0.0,0.0} , dom_size } );
      domain->set_xform( Mat3d{ L.x/dom_size.x,0.,0., 0.,L.y/dom_size.y,0., 0.,0.,L.z/dom_size.z } );
      domain->set_expandable( false );
      atom_crystal_init_grid( *mpi, *domain, *grid );
      LatticeBox box; box.init( *domain );
      Vec3d fmin, fmax; atom_crystal_local_frac( *grid, box, fmin, fmax );

      // ---------------- seed images
      std::vector<Cand> images;
      {
        const int r[3] = { per[0] ? 1 : 0, per[1] ? 1 : 0, ( per[2] && ! columnar ) ? 1 : 0 };
        for(size_t g=0;g<ng;g++)
        {
          uint32_t im = 0;
          for(int i=-r[0];i<=r[0];i++) for(int j=-r[1];j<=r[1];j++) for(int k=-r[2];k<=r[2];k++)
          {
            images.push_back( Cand{ seeds[g].p + Vec3d{ i*L.x, j*L.y, k*L.z }, seeds[g].w, uint32_t(g), im++ } );
          }
        }
      }

      // region of this process, with a halo for min_distance (atoms of the halo are periodic images, unwrapped)
      // merge : an atom, the atoms removed for it (dmin) and their own neighbours (dmin) : the moved position is known in the halo
      const double halo = dmin > 0.0 ? ( *merge ? 3.0 : 1.0 ) * dmin : 0.0;
      if( halo > 0.0 && ( halo > 0.5*L.x || halo > 0.5*L.y || halo > 0.5*L.z ) ) fatal_error() << "polycrystal: min_distance is too large for the box" << std::endl;
      const double own_lo[3] = { fmin.x*L.x, fmin.y*L.y, fmin.z*L.z }, own_hi[3] = { fmax.x*L.x, fmax.y*L.y, fmax.z*L.z };
      const double lv[3] = { L.x, L.y, L.z };
      double ex_lo[3], ex_hi[3];
      for(int k=0;k<3;k++)
      {
        ex_lo[k] = own_lo[k] - halo; ex_hi[k] = own_hi[k] + halo;
        if( ! per[k] ) { ex_lo[k] = std::max( ex_lo[k], 0.0 ); ex_hi[k] = std::min( ex_hi[k], lv[k] ); }
      }

      ParticleRegionCSGShallowCopy reg_copy;
      const ParticleRegionCSGShallowCopy* reg = nullptr;
      if( region.has_value() )
      {
        if( ! particle_regions.has_value() ) fatal_error() << "polycrystal: region is given, but particle_regions has no value" << std::endl;
        if( region->m_nb_operands == 0 ) region->build_from_expression_string( particle_regions->data() , particle_regions->size() );
        reg_copy = *region;
        reg = &reg_copy;
      }

      // power distance of x to a candidate, with the metric of the tessellation
      auto pdist = [&](const Vec3d& x, const Cand& c) -> double
      {
        const double dx = x.x-c.p.x, dy = x.y-c.p.y, dz = columnar ? 0.0 : x.z-c.p.z;
        return dx*dx + dy*dy + dz*dz - c.w;
      };
      // candidates whose power cell can meet the box [lo,hi)
      auto prune = [&](const double lo[3], const double hi[3], const std::vector<Cand>& in, std::vector<Cand>& out)
      {
        out.clear();
        double upper = std::numeric_limits<double>::max();
        std::vector<double> dmn( in.size() );
        for(size_t c=0;c<in.size();c++)
        {
          const double p[3] = { in[c].p.x, in[c].p.y, in[c].p.z };
          double a = 0.0, b = 0.0;
          for(int k=0;k<3;k++)
          {
            if( columnar && k==2 ) continue;
            const double d1 = p[k] < lo[k] ? lo[k]-p[k] : ( p[k] > hi[k] ? p[k]-hi[k] : 0.0 );
            const double d2 = std::max( std::fabs(p[k]-lo[k]), std::fabs(p[k]-hi[k]) );
            a += d1*d1; b += d2*d2;
          }
          dmn[c] = a - in[c].w;
          upper = std::min( upper, b - in[c].w );
        }
        const double tol = 1.e-9 * ( 1.0 + std::fabs(upper) );
        for(size_t c=0;c<in.size();c++) if( dmn[c] <= upper + tol ) out.push_back( in[c] );
      };

      // ---------------- generation over blocks of the extended region
      std::vector<Pt> pts;
      std::vector<Cand> region_c, super_c, block_c;
      prune( ex_lo, ex_hi, images, region_c );
      const double bs = 10.0;
      const int sb = 8;
      long nb[3];
      for(int k=0;k<3;k++) nb[k] = std::max( 1L, long( std::ceil( ( ex_hi[k] - ex_lo[k] ) / bs ) ) );
      auto edge = [&](int k, long i) -> double { return i >= nb[k] ? ex_hi[k] : ex_lo[k] + ( ex_hi[k] - ex_lo[k] ) * double(i) / double(nb[k]); };
      auto snap = [&](double x, double l) -> double { const double f = x / l, r = std::round(f); return std::fabs(f-r) < 1.e-9 ? r*l : x; };
      const Vec3d* fr = X.m_pfrac.data();
      const size_t nbasis = X.m_pfrac.size();

      for(long SI=0; SI<nb[0]; SI+=sb) for(long SJ=0; SJ<nb[1]; SJ+=sb) for(long SK=0; SK<nb[2]; SK+=sb)
      {
        const double slo[3] = { edge(0,SI), edge(1,SJ), edge(2,SK) };
        const double shi[3] = { edge(0,std::min(SI+sb,nb[0])), edge(1,std::min(SJ+sb,nb[1])), edge(2,std::min(SK+sb,nb[2])) };
        prune( slo, shi, region_c, super_c );
        for(long bi=SI; bi<std::min(SI+sb,nb[0]); bi++) for(long bj=SJ; bj<std::min(SJ+sb,nb[1]); bj++) for(long bk=SK; bk<std::min(SK+sb,nb[2]); bk++)
        {
          const double blo[3] = { edge(0,bi), edge(1,bj), edge(2,bk) };
          const double bhi[3] = { edge(0,bi+1), edge(1,bj+1), edge(2,bk+1) };
          prune( blo, bhi, super_c, block_c );
          for(const auto& c : block_c)
          {
            const Grain& gr = grains[ c.grain ];
            // lattice translations that cover the block
            long lo[3] = { std::numeric_limits<long>::max(), std::numeric_limits<long>::max(), std::numeric_limits<long>::max() };
            long hi[3] = { std::numeric_limits<long>::min(), std::numeric_limits<long>::min(), std::numeric_limits<long>::min() };
            for(int q=0;q<8;q++)
            {
              const Vec3d corner = { (q&1) ? bhi[0] : blo[0], (q&2) ? bhi[1] : blo[1], (q&4) ? bhi[2] : blo[2] };
              const Vec3d n = gr.Minv * ( corner - c.p );
              const double nn[3] = { n.x, n.y, n.z };
              for(int k=0;k<3;k++) { lo[k] = std::min( lo[k], long(std::floor(nn[k]))-1 ); hi[k] = std::max( hi[k], long(std::ceil(nn[k]))+1 ); }
            }
            for(long i=lo[0];i<=hi[0];i++) for(long j=lo[1];j<=hi[1];j++) for(long k=lo[2];k<=hi[2];k++) for(size_t a=0;a<nbasis;a++)
            {
              Vec3d x = c.p + gr.M * ( fr[a] + Vec3d{ double(i), double(j), double(k) } );
              x = Vec3d{ snap(x.x,L.x), snap(x.y,L.y), snap(x.z,L.z) };
              const double xx[3] = { x.x, x.y, x.z };
              bool in = true;
              for(int d=0;d<3;d++) if( xx[d] < blo[d] || xx[d] >= bhi[d] ) { in = false; break; }
              if( ! in ) continue;
              // owner : the candidate of smallest power distance (ties : the first, grains then images in order)
              const double pd = pdist( x, c );
              bool mine = true;
              for(const auto& o : block_c)
              {
                if( o.grain == c.grain && o.image == c.image ) continue;
                const double po = pdist( x, o );
                if( po < pd || ( po == pd && ( o.grain < c.grain || ( o.grain == c.grain && o.image < c.image ) ) ) ) { mine = false; break; }
              }
              if( ! mine ) continue;
              bool own = true;
              for(int d=0;d<3;d++) if( xx[d] < own_lo[d] || xx[d] >= own_hi[d] ) { own = false; break; }
              // the region is tested on the wrapped position
              Vec3d w = x;
              if( per[0] ) w.x -= L.x * std::floor( w.x / L.x );
              if( per[1] ) w.y -= L.y * std::floor( w.y / L.y );
              if( per[2] ) w.z -= L.z * std::floor( w.z / L.z );
              if( reg != nullptr && ! lattice_in_region( reg , w ) ) continue;
              pts.push_back( Pt{ x, c.grain, c.image, tid[a], own } );
            }
          }
        }
      }

      // ---------------- grain boundaries : too close pairs
      std::vector<char> removed( pts.size(), 0 );
      std::vector<Vec3d> moved( pts.size() );
      unsigned long long n_removed = 0, n_merged = 0, n_self = 0;
      if( dmin > 0.0 && ! pts.empty() )
      {
        long hd[3]; for(int k=0;k<3;k++) hd[k] = std::max( 1L, long( std::floor( ( ex_hi[k] - ex_lo[k] ) / dmin ) ) );
        auto cell_of = [&](const Vec3d& x, long c[3])
        {
          const double xx[3] = { x.x, x.y, x.z };
          for(int k=0;k<3;k++) c[k] = std::min( hd[k]-1, std::max( 0L, long( ( xx[k] - ex_lo[k] ) / ( ex_hi[k] - ex_lo[k] ) * hd[k] ) ) );
        };
        std::vector<long> head( hd[0]*hd[1]*hd[2], -1 ), next( pts.size(), -1 );
        for(size_t p=0;p<pts.size();p++) { long c[3]; cell_of( pts[p].x, c ); const long ci = ( c[0]*hd[1] + c[1] )*hd[2] + c[2]; next[p] = head[ci]; head[ci] = p; }
        auto neighbours = [&](size_t p, auto&& f)
        {
          long c[3]; cell_of( pts[p].x, c );
          for(long i=std::max(0L,c[0]-1);i<=std::min(hd[0]-1,c[0]+1);i++) for(long j=std::max(0L,c[1]-1);j<=std::min(hd[1]-1,c[1]+1);j++) for(long k=std::max(0L,c[2]-1);k<=std::min(hd[2]-1,c[2]+1);k++)
          {
            for(long q=head[(i*hd[1]+j)*hd[2]+k]; q>=0; q=next[q]) if( size_t(q) != p ) { const Vec3d dd = pts[q].x - pts[p].x; const double r2 = dot( dd, dd ); if( r2 < dmin*dmin ) f( size_t(q), r2 ); }
          }
        };
        // an atom with a neighbour of a lower grain closer than dmin is removed
        std::vector<long> partner( pts.size(), -1 );
        for(size_t p=0;p<pts.size();p++)
        {
          double best = std::numeric_limits<double>::max();
          neighbours( p, [&](size_t q, double r2)
          {
            // lower : a lower grain, or the same grain from a lower periodic image of its seed (a grain that meets its
            // own image : the box is not a lattice vector of the grain). The order of the image offsets does not change
            // under a box translation : every copy of the pair decides the same way.
            const bool lower = pts[q].grain < pts[p].grain || ( pts[q].grain == pts[p].grain && pts[q].image < pts[p].image );
            if( lower && ( r2 < best || ( r2 == best && q < size_t(partner[p]) ) ) ) { best = r2; partner[p] = q; }
          } );
          if( partner[p] >= 0 ) { removed[p] = 1; if( pts[p].own && pts[partner[p]].grain == pts[p].grain ) ++ n_self; }
        }
        for(size_t p=0;p<pts.size();p++)
        {
          moved[p] = pts[p].x;
          if( removed[p] ) { if( pts[p].own ) ++ n_removed; continue; }
          if( *merge )
          {
            Vec3d s = pts[p].x; int n = 1;
            neighbours( p, [&](size_t q, double) { if( partner[q] == long(p) ) { s = s + pts[q].x; ++n; } } );
            if( n > 1 )
            {
              moved[p] = s / double(n);
              // the process of the moved position holds the atom
              const double xx[3] = { snap(moved[p].x,L.x), snap(moved[p].y,L.y), snap(moved[p].z,L.z) };
              moved[p] = Vec3d{ xx[0], xx[1], xx[2] };
              bool own = true;
              for(int d=0;d<3;d++) if( xx[d] < own_lo[d] || xx[d] >= own_hi[d] ) { own = false; break; }
              pts[p].own = own;
              if( own ) ++ n_merged;
            }
          }
        }
      }

      // ---------------- atoms of this process
      unsigned long long n_own = 0;
      for(size_t p=0;p<pts.size();p++)
      {
        if( ! pts[p].own || removed[p] ) continue;
        Vec3d f = box.frac_of_phys( dmin > 0.0 ? moved[p] : pts[p].x );
        for(double* v : { &f.x, &f.y, &f.z } ) { *v -= std::floor(*v); if( *v >= 1.0 ) *v = 0.0; }
        if( atom_crystal_push( *grid, box, f, pts[p].type, MARK + pts[p].grain ) ) ++ n_own;
        else fatal_error() << "polycrystal: internal error, an atom at "<<pts[p].x<<" is outside the cells of its process" << std::endl;
      }
      const auto counts = atom_crystal_assign_ids( *mpi, *grid, MARK, ng, 0 );
      unsigned long long red[3] = { n_removed, n_merged, n_self };
      MPI_Allreduce( MPI_IN_PLACE, red, 3, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );
      uint64_t total = 0; for(auto c : counts) total += c;

      // ---------------- report
      const double atom_vol = std::fabs( onika::math::determinant( X.m_Hp ) ) / double( nbasis );
      auto eq_diam = [&](uint64_t n) -> double { const double v = n * atom_vol; return columnar ? std::sqrt( 4.0*v/(M_PI*L.z) ) : std::cbrt( 6.0*v/M_PI ); };
      size_t n_empty = 0; uint64_t cmin = std::numeric_limits<uint64_t>::max(), cmax = 0;
      double dsum = 0.0, d2sum = 0.0;
      for(auto c : counts) { if( c == 0 ) ++ n_empty; cmin = std::min( cmin, c ); cmax = std::max( cmax, c ); const double d = eq_diam(c); dsum += d; d2sum += d*d; }
      const double dmean = dsum / ng, dsd = std::sqrt( std::max( 0.0, d2sum/ng - dmean*dmean ) );
      lout << "Crystal          = "<<atom_crystal_report( X ) << std::endl;
      lout << "Box              = "<<L.x<<" x "<<L.y<<" x "<<L.z<<" ang, periodic "<<per[0]<<","<<per[1]<<","<<per[2] << std::endl;
      lout << "Tessellation     = "<<tess_report << std::endl;
      lout << "Orientations     = "<<orient_report<<" (seed "<<*seed<<")" << std::endl;
      lout << "Grains           = "<<ng<<", atoms per grain "<<cmin<<" to "<<cmax<<", equivalent "<<( columnar ? "circle" : "sphere" )<<" diameter "<<dmean<<" +/- "<<dsd<<" ang" << std::endl;
      if( n_empty > 0 ) lout << "polycrystal: WARNING, "<<n_empty<<" grain(s) have no atom (their power cell is empty or outside the region)" << std::endl;
      if( dmin > 0.0 ) lout << "Boundaries       = "<<red[0]<<" atom(s) closer than "<<dmin<<" ang to an atom of a lower grain, not created"<<( *merge ? ", " + std::to_string(red[1]) + " atom(s) moved to the middle" : std::string("") ) << std::endl;
      if( red[2] > 0 ) lout << "polycrystal: "<<red[2]<<" of these atoms are where a grain meets its own periodic image (grains as large as half the box) : more grains or a larger box avoid these boundaries" << std::endl;
      if( non_periodic_z > 0 ) lout << "polycrystal: WARNING, "<<non_periodic_z<<" of "<<ng<<" columnar grain(s) are not periodic along z (the box height "<<L.z<<" ang is not a lattice vector of their crystal) : a planar defect at z = 0" << std::endl;
      lout << "Atoms            = "<<total << std::endl;
      {
        const size_t show = std::min( ng, size_t(12) );
        lout << "grain   seed (ang)                         phi1    Phi   phi2   atoms" << std::endl;
        uint64_t first = 0;
        for(size_t g=0;g<ng;g++)
        {
          if( g < show )
          {
            double p1, P, p2; poly_to_euler( grains[g].O, p1, P, p2 );
            std::ostringstream o;
            o << std::setw(5) << g << "  " << std::fixed << std::setprecision(2) << std::setw(9) << seeds[g].p.x << std::setw(9) << seeds[g].p.y << std::setw(9) << seeds[g].p.z
              << "        " << std::setprecision(1) << std::setw(6) << p1*180/M_PI << std::setw(7) << P*180/M_PI << std::setw(7) << p2*180/M_PI << std::setw(8) << counts[g];
            lout << o.str() << std::endl;
          }
          first += counts[g];
        }
        if( show < ng ) lout << "  ... ("<<ng-show<<" more"<<( grain_file->empty() ? ", see grain_file" : "" )<<")" << std::endl;
      }
      if( ! grain_file->empty() && rank == 0 )
      {
        std::ofstream f( *grain_file );
        if( ! f ) fatal_error() << "polycrystal: cannot write "<<*grain_file << std::endl;
        f << "grain,x,y,z,weight,phi1,Phi,phi2,O11,O12,O13,O21,O22,O23,O31,O32,O33,atoms,first_id,last_id,diameter\n" << std::setprecision(10);
        uint64_t first = 0;
        for(size_t g=0;g<ng;g++)
        {
          double p1, P, p2; poly_to_euler( grains[g].O, p1, P, p2 );
          const Mat3d& O = grains[g].O;
          f << g <<","<< seeds[g].p.x <<","<< seeds[g].p.y <<","<< seeds[g].p.z <<","<< seeds[g].w <<","<< p1*180/M_PI <<","<< P*180/M_PI <<","<< p2*180/M_PI
            <<","<< O.m11 <<","<< O.m12 <<","<< O.m13 <<","<< O.m21 <<","<< O.m22 <<","<< O.m23 <<","<< O.m31 <<","<< O.m32 <<","<< O.m33
            <<","<< counts[g] <<","<< first <<","<< ( counts[g] > 0 ? int64_t(first + counts[g]) - 1 : int64_t(first) - 1 ) <<","<< eq_diam(counts[g]) << "\n";
          first += counts[g];
        }
        lout << "Grain file       = "<<*grain_file << std::endl;
      }
      lout << "=================================" << std::endl;
    }
  };

  template<class GridT> using PolycrystalTmpl = Polycrystal<GridT>;

  ONIKA_AUTORUN_INIT(polycrystal)
  {
    OperatorNodeFactory::instance()->register_factory( "polycrystal", make_grid_variant_operator< PolycrystalTmpl > );
  }
}

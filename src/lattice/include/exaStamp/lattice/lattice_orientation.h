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

// Oriented supercells of a crystal, for the crystal builders.
//
// A periodic box can only hold a crystal whose box vectors are lattice vectors. An orientation is therefore a
// supercell : an integer matrix N whose columns are the new cell vectors in the basis (a, b, c) of the crystal cell,
// A_i = N_1i a + N_2i b + N_3i c. The supercell is then written in the frame of the builders (A1 along x, A2 in
// the xy plane), which rotates the crystal without straining it : the box stays triclinic in general.
//
// The search for a plane (hkl) follows the generalized crystal-cutting method (Kroonblawd et al., J. Chem. Theory
// Comput. 2016) : A1 and A2 are the shortest, most orthogonal lattice vectors that span the plane (a primitive basis of
// the plane lattice), A3 is the lattice vector of the next lattice plane (h.A3 = 1) with the smallest tilt from the
// plane normal. det N = 1 : the supercell holds the content of one crystal cell. With A1 along x and A2 in the xy plane,
// the normal of (hkl) is along z.

#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <onika/math/basic_types_accessors.h>
#include <onika/math/basic_types_constructors.h>
#include <onika/log.h>

#include <array>
#include <vector>
#include <string>
#include <sstream>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <algorithm>
#include <numeric>
#include <functional>

namespace exaStamp
{
  using onika::math::Vec3d;
  using onika::math::Mat3d;

  using LatticeIVec3 = std::array<long,3>;
  // columns of the supercell, in the basis of the crystal cell
  using LatticeIMat3 = std::array<LatticeIVec3,3>;

  inline long lattice_gcd( long a, long b ) { a = std::labs(a); b = std::labs(b); while( b ) { const long t = a % b; a = b; b = t; } return a; }
  inline long lattice_gcd3( const LatticeIVec3& v ) { return lattice_gcd( lattice_gcd( v[0], v[1] ), v[2] ); }
  inline LatticeIVec3 lattice_reduce( LatticeIVec3 v ) { const long g = lattice_gcd3(v); if( g > 1 ) for(auto& x : v) x /= g; return v; }
  inline Vec3d lattice_dvec( const LatticeIVec3& v ) { return Vec3d{ double(v[0]) , double(v[1]) , double(v[2]) }; }
  inline long lattice_idot( const LatticeIVec3& a, const LatticeIVec3& b ) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
  inline std::string lattice_ivec_str( const LatticeIVec3& v ) { std::ostringstream s; s<<"["<<v[0]<<","<<v[1]<<","<<v[2]<<"]"; return s.str(); }
  inline std::string lattice_plane_str( const LatticeIVec3& v ) { std::ostringstream s; s<<"("<<v[0]<<" "<<v[1]<<" "<<v[2]<<")"; return s.str(); }

  // how the indices of a crystal are printed : a crystal whose cell vectors are not the conventional ones (a
  // primitive cell of a centred lattice) prints its directions and planes in the conventional cell
  struct LatticeIndexing
  {
    std::function<std::string(const LatticeIVec3&)> dir = lattice_ivec_str;
    std::function<std::string(const LatticeIVec3&)> plane = lattice_plane_str;
  };

  inline Mat3d lattice_imat_to_mat( const LatticeIMat3& N )
  {
    return onika::math::make_mat3d( lattice_dvec(N[0]) , lattice_dvec(N[1]) , lattice_dvec(N[2]) );
  }
  inline long lattice_idet( const LatticeIMat3& N )
  {
    const auto& a = N[0]; const auto& b = N[1]; const auto& c = N[2];
    return a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0]) + a[2]*(b[0]*c[1]-b[1]*c[0]);
  }

  // extended Euclid : a x + b y = gcd(a,b)
  inline long lattice_egcd( long a, long b, long& x, long& y )
  {
    if( b == 0 ) { x = ( a >= 0 ) ? 1 : -1; y = 0; return std::labs(a); }
    long x1=0, y1=0;
    const long g = lattice_egcd( b, a % b, x1, y1 );
    x = y1; y = x1 - (a/b)*y1;
    return g;
  }

  // result of an orientation search
  struct LatticeOrientationResult
  {
    LatticeIMat3 m_supercell;          // columns A1, A2, A3 in the basis of the crystal cell
    std::string m_report;
  };

  // supercell with the plane (hkl) normal to z. x_direction : optional [uvw] of the plane along x (all zero : the
  // shortest vector of the plane). max_index bounds the components of A1 and A2.
  inline LatticeOrientationResult lattice_oriented_supercell( const Mat3d& H, LatticeIVec3 hkl, LatticeIVec3 x_direction, long max_index, const LatticeIndexing& ix = LatticeIndexing{} )
  {
    using onika::math::norm; using onika::math::cross; using onika::math::dot;
    if( hkl[0]==0 && hkl[1]==0 && hkl[2]==0 ) onika::fatal_error() << "lattice: orientation plane (0 0 0)" << std::endl;
    const LatticeIVec3 hkl0 = hkl;
    hkl = lattice_reduce( hkl );
    if( max_index < 1 ) max_index = 1;

    // plane normal (reciprocal vector h a* + k b* + l c*), cartesian
    const Mat3d G = onika::math::transpose( onika::math::inverse(H) );
    const Vec3d g = G * lattice_dvec(hkl);
    const Vec3d nrm = g / norm(g);
    const double d_hkl = 1.0 / norm(g);

    // lattice vectors of the plane, primitive (gcd 1), components bounded by max_index
    std::vector<LatticeIVec3> inplane;
    for(long u=-max_index;u<=max_index;u++) for(long v=-max_index;v<=max_index;v++) for(long w=-max_index;w<=max_index;w++)
    {
      const LatticeIVec3 t = {u,v,w};
      if( (u==0 && v==0 && w==0) || lattice_idot(t,hkl) != 0 || lattice_gcd3(t) != 1 ) continue;
      inplane.push_back( t );
    }
    if( inplane.size() < 2 ) onika::fatal_error() << "lattice: no lattice vector of the plane "<<ix.plane(hkl)<<" with components up to max_index "<<max_index<<" : raise max_index" << std::endl;
    auto len = [&](const LatticeIVec3& t) { return norm( H * lattice_dvec(t) ); };
    // deterministic order : length, then components
    std::sort( inplane.begin(), inplane.end(), [&](const LatticeIVec3& a, const LatticeIVec3& b)
    {
      const double la = len(a), lb = len(b);
      if( std::fabs(la-lb) > 1.e-9*std::max(la,lb) ) return la < lb;
      return a > b; // positive components first
    });

    LatticeIVec3 A1;
    if( x_direction[0]!=0 || x_direction[1]!=0 || x_direction[2]!=0 )
    {
      A1 = lattice_reduce( x_direction );
      if( lattice_idot(A1,hkl) != 0 )
      {
        onika::fatal_error() << "lattice: orientation x_direction "<<ix.dir(x_direction)<<" is not in the plane "<<ix.plane(hkl0)<<" : h u + k v + l w must be 0" << std::endl;
      }
    }
    else A1 = inplane.front();

    // A2 : smallest area with A1 (primitive plane cell), then most orthogonal, then shortest
    const Vec3d a1 = H * lattice_dvec(A1);
    double best_area = std::numeric_limits<double>::max();
    for(const auto& t : inplane)
    {
      const double ar = norm( cross( a1 , H * lattice_dvec(t) ) );
      if( ar > 1.e-6 * norm(a1) * len(t) ) best_area = std::min( best_area , ar );
    }
    if( best_area == std::numeric_limits<double>::max() ) onika::fatal_error() << "lattice: no second lattice vector in the plane : raise max_index" << std::endl;
    LatticeIVec3 A2 = {0,0,0};
    double best_cos = 2.0, best_len = 0.0;
    for(const auto& t : inplane)
    {
      const Vec3d v = H * lattice_dvec(t);
      const double ar = norm( cross( a1 , v ) );
      if( std::fabs( ar - best_area ) > 1.e-6 * best_area ) continue;
      const double c = std::fabs( dot(a1,v) ) / ( norm(a1) * norm(v) );
      // prefer the vector making an angle >= 90 degrees with A1 (dot <= 0) when both signs are equally orthogonal
      if( c < best_cos - 1.e-9 || ( std::fabs(c-best_cos) <= 1.e-9 && norm(v) < best_len - 1.e-9 ) )
      {
        best_cos = c; best_len = norm(v); A2 = t;
      }
    }
    // A1 x A2 along the plane normal
    if( dot( cross( a1 , H * lattice_dvec(A2) ) , g ) < 0.0 ) for(auto& x : A2) x = -x;
    const Vec3d a2 = H * lattice_dvec(A2);
    const double area = norm( cross(a1,a2) );
    // a primitive basis of the plane lattice has area = cell volume * |g| (for a reduced hkl)
    const double prim_area = std::fabs( onika::math::determinant(H) ) * norm(g);
    if( std::fabs( area - prim_area ) > 1.e-6 * prim_area )
    {
      onika::fatal_error() << "lattice: x_direction "<<ix.dir(A1)<<" does not belong to a primitive cell of the plane within max_index "<<max_index<<" : raise max_index" << std::endl;
    }

    // A3 : h.A3 = 1, then reduced against A1, A2 (smallest tilt)
    long x=0, y=0, p=0, q=0;
    const long g1 = lattice_egcd( hkl[0], hkl[1], x, y );
    const long g2 = lattice_egcd( g1, hkl[2], p, q );
    if( g2 != 1 ) onika::fatal_error() << "lattice: internal error, gcd of the reduced plane indices is "<<g2 << std::endl;
    LatticeIVec3 A3 = { p*x , p*y , q };
    if( lattice_idot(A3,hkl) != 1 ) onika::fatal_error() << "lattice: internal error in the out-of-plane vector" << std::endl;
    auto reduce_a3 = [&](LatticeIVec3 t) -> LatticeIVec3
    {
      // in-plane part of t in the basis (a1, a2), rounded, then the best of the neighbours
      const Vec3d v = H * lattice_dvec(t);
      const Vec3d vp = v - nrm * dot(v,nrm);
      const double g11 = dot(a1,a1), g12 = dot(a1,a2), g22 = dot(a2,a2);
      const double b1 = dot(vp,a1), b2 = dot(vp,a2);
      const double det = g11*g22 - g12*g12;
      const long ia = std::lround( ( b1*g22 - b2*g12 ) / det );
      const long ib = std::lround( ( b2*g11 - b1*g12 ) / det );
      LatticeIVec3 best = t;
      double bl = std::numeric_limits<double>::max();
      for(long da=-1;da<=1;da++) for(long db=-1;db<=1;db++)
      {
        const long ca = ia+da, cb = ib+db;
        const LatticeIVec3 c = { t[0]-ca*A1[0]-cb*A2[0] , t[1]-ca*A1[1]-cb*A2[1] , t[2]-ca*A1[2]-cb*A2[2] };
        const double l = norm( H * lattice_dvec(c) );
        if( l < bl - 1.e-9 ) { bl = l; best = c; }
      }
      return best;
    };
    A3 = reduce_a3( A3 );

    LatticeOrientationResult res;
    res.m_supercell = { A1 , A2 , A3 };
    const long det = lattice_idet( res.m_supercell );
    if( det != 1 ) onika::fatal_error() << "lattice: internal error, oriented supercell determinant "<<det<<" (expected 1)" << std::endl;

    const Vec3d a3 = H * lattice_dvec(A3);
    const double tilt = std::acos( std::min( 1.0 , dot(a3,nrm) / norm(a3) ) ) * 180.0 / M_PI;
    std::ostringstream s;
    s << "plane "<<ix.plane(hkl0)<<" normal along z, d_hkl "<<d_hkl<<" ang, plane cell area "<<area<<" ang^2" << std::endl
      << "                   A1 = "<<ix.dir(A1)<<" along x ("<<norm(a1)<<" ang), A2 = "<<ix.dir(A2)<<" ("<<norm(a2)<<" ang), A3 = "
      << ix.dir(A3)<<" ("<<norm(a3)<<" ang, "<<tilt<<" degree from the normal)";
    res.m_report = s.str();
    return res;
  }

  // orthogonal oriented supercell : A1 kept (along x), A2 the shortest in-plane lattice vector normal to A1, A3 the
  // shortest lattice vector along the normal of the plane. Fails (returns false) if the lattice has no such vectors
  // with components up to max_index (they exist for cubic, tetragonal and orthorhombic cells and low index planes).
  inline bool lattice_orthogonal_supercell( const Mat3d& H, const LatticeIMat3& Nin, long max_index, bool in_plane, LatticeIMat3& Nout, std::string& report,
                                            const LatticeIndexing& ix = LatticeIndexing{} )
  {
    using onika::math::norm; using onika::math::cross; using onika::math::dot;
    const LatticeIVec3 A1 = Nin[0];
    const Vec3d a1 = H * lattice_dvec(A1), a2 = H * lattice_dvec(Nin[1]);
    const Vec3d nrm = cross( a1, a2 ) / norm( cross( a1, a2 ) );
    const double tol = 1.e-6;
    LatticeIVec3 best2 = Nin[1], best3 = {0,0,0};
    double l2 = in_plane ? std::numeric_limits<double>::max() : norm(a2), l3 = std::numeric_limits<double>::max();
    for(long i=-max_index;i<=max_index;i++) for(long j=-max_index;j<=max_index;j++) for(long k=-max_index;k<=max_index;k++)
    {
      if( i==0 && j==0 && k==0 ) continue;
      const LatticeIVec3 v = { i, j, k };
      const Vec3d x = H * lattice_dvec(v);
      const double lx = norm(x);
      // in the plane, normal to A1, on the +y side
      if( in_plane && std::fabs( dot(x,nrm) ) < tol*lx && std::fabs( dot(x,a1) ) < tol*lx*norm(a1) && dot( cross(a1,x) , nrm ) > 0.0 && lx < l2 - 1.e-9 ) { l2 = lx; best2 = v; }
      // along +normal
      if( norm( cross(x,nrm) ) < tol*lx && dot(x,nrm) > 0.0 && lx < l3 - 1.e-9 ) { l3 = lx; best3 = v; }
    }
    if( l2 == std::numeric_limits<double>::max() || l3 == std::numeric_limits<double>::max() ) return false;
    Nout = { A1, best2, best3 };
    const long det = lattice_idet( Nout );
    if( det <= 0 ) return false;
    std::ostringstream s;
    s << ( in_plane ? "orthogonal" : "A3 along the normal" ) << " : A1 = "<<ix.dir(A1)<<" ("<<norm(a1)<<" ang), A2 = "<<ix.dir(best2)<<" ("<<l2<<" ang), A3 = "<<ix.dir(best3)<<" ("<<l3<<" ang), "<<det<<" primitive cell(s)";
    report = s.str();
    return true;
  }

  // checks an explicit supercell : integer columns, positive determinant
  inline long lattice_check_supercell( const LatticeIMat3& N )
  {
    const long det = lattice_idet( N );
    if( det == 0 ) onika::fatal_error() << "lattice: supercell vectors are coplanar (determinant 0)" << std::endl;
    if( det < 0 ) onika::fatal_error() << "lattice: supercell vectors are left-handed (determinant "<<det<<") : change the sign of one of them" << std::endl;
    return det;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // termination : position s (fraction of the third cell vector) of the plane that crosses the fewest molecules, then
  // the farthest from any atom. atom_s3 : for each molecule, the s3 coordinates of its atoms (whole molecule).
  // h3 : distance between the lattice planes spanned by the first two cell vectors (ang).
  struct LatticeTermination
  {
    double m_s = 0.0;        // cut position, fraction of the third vector, in [0,1)
    int m_crossed = 0;       // molecules crossed by the plane
    double m_clearance = 0.0;// distance from the plane to the nearest atom (ang)
  };

  inline LatticeTermination lattice_best_termination( const std::vector< std::vector<double> >& atom_s3, double h3 )
  {
    std::vector<double> all;
    for(const auto& m : atom_s3) for(double s : m) all.push_back( s - std::floor(s) );
    std::sort( all.begin(), all.end() );
    LatticeTermination best; best.m_crossed = std::numeric_limits<int>::max(); best.m_clearance = -1.0;
    if( all.empty() ) { best.m_crossed = 0; return best; }
    const size_t n = all.size();
    for(size_t i=0;i<n;i++)
    {
      const double lo = all[i];
      const double hi = ( i+1<n ) ? all[i+1] : all[0] + 1.0;
      if( hi - lo < 1.e-12 ) continue;
      double c = 0.5*(lo+hi); c -= std::floor(c);
      int crossed = 0;
      for(const auto& m : atom_s3)
      {
        if( m.empty() ) continue;
        const double mn = *std::min_element(m.begin(),m.end()), mx = *std::max_element(m.begin(),m.end());
        // the plane s = c + k crosses the molecule for some integer k
        if( std::floor( mx - c ) >= std::ceil( mn - c ) ) ++crossed;
      }
      const double clearance = 0.5 * ( hi - lo ) * h3;
      if( crossed < best.m_crossed || ( crossed == best.m_crossed && clearance > best.m_clearance + 1.e-12 ) )
      {
        best.m_s = c; best.m_crossed = crossed; best.m_clearance = clearance;
      }
    }
    return best;
  }

}

namespace exaStamp
{
  // ---------------------------------------------------------------------------------------------------------------
  // in-plane matching of a crystal to a box (bicrystals, Zur-McGill / generalized crystal-cutting) : integer vectors
  // p = i a1 + j a2, q = k a1 + l a2 of the plane lattice (a1, a2 in the xy plane) and the 2x2 map G with G p = B1,
  // G q = B2 (B1, B2 : the box vectors of the plane). G = R(twist) U, U the strain (symmetric). Among the pairs that
  // pass the filter, the smallest largest principal strain wins, then the smallest twist, then the smallest indices.
  struct LatticePlaneMatch
  {
    long i=1, j=0, k=0, l=1;
    double G[2][2] = {{1,0},{0,1}};
    double twist = 0.0;        // radians : rotation of the crystal frame (a1 along x) onto the box frame
    double strain1 = 0.0, strain2 = 0.0; // principal strains (U eigenvalues - 1)
    bool found = false;
    inline double max_strain() const { return std::max( std::fabs(strain1) , std::fabs(strain2) ); }
  };

  // filter of a candidate : (i, j, k, l, twist) -> keep
  using LatticePlaneFilter = std::function<bool(long,long,long,long,double)>;

  inline double lattice_wrap_angle( double a ) { return a - 2*M_PI*std::round( a/(2*M_PI) ); }

  inline void lattice_polar_2d( const double G[2][2], double& psi, double& e1, double& e2 )
  {
    psi = std::atan2( G[1][0] - G[0][1] , G[0][0] + G[1][1] );
    const double c = std::cos(psi), s = std::sin(psi);
    // U = R^T G
    const double u11 =  c*G[0][0] + s*G[1][0], u12 =  c*G[0][1] + s*G[1][1];
    const double u21 = -s*G[0][0] + c*G[1][0], u22 = -s*G[0][1] + c*G[1][1];
    const double a = u11, d = u22, b = 0.5*(u12+u21);
    const double m = 0.5*(a+d), r = std::sqrt( 0.25*(a-d)*(a-d) + b*b );
    e1 = m + r - 1.0; e2 = m - r - 1.0;
  }

  inline LatticePlaneMatch lattice_match_plane( const Vec3d& a1, const Vec3d& a2, const Vec3d& B1, const Vec3d& B2,
                                                double max_strain, long max_index, const LatticePlaneFilter& filter = LatticePlaneFilter() )
  {
    LatticePlaneMatch best;
    double best_score = std::numeric_limits<double>::max(), best_tw = 0.0; long best_idx = 0;
    const double detB = B1.x*B2.y - B1.y*B2.x;
    const double lB1 = std::hypot(B1.x,B1.y), lB2 = std::hypot(B2.x,B2.y);
    const double win = 1.0 + 3.0*max_strain + 1.e-9;
    struct Cand { long i, j; double x, y, len; };
    std::vector<Cand> cp, cq;
    for(long i=-max_index;i<=max_index;i++) for(long j=-max_index;j<=max_index;j++)
    {
      if( i==0 && j==0 ) continue;
      const double x = i*a1.x + j*a2.x, y = i*a1.y + j*a2.y, len = std::hypot(x,y);
      if( len < lB1*win && len > lB1/win ) cp.push_back( Cand{i,j,x,y,len} );
      if( len < lB2*win && len > lB2/win ) cq.push_back( Cand{i,j,x,y,len} );
    }
    for(const auto& p : cp) for(const auto& q : cq)
    {
      const double detP = p.x*q.y - p.y*q.x;
      if( detP <= 0.0 || detB <= 0.0 ) continue;
      const double ar = detB / detP;
      if( ar > win*win || ar < 1.0/(win*win) ) continue;
      // G = [B1 B2] [p q]^-1
      const double ip[2][2] = { { q.y/detP , -q.x/detP } , { -p.y/detP , p.x/detP } };
      double G[2][2];
      G[0][0] = B1.x*ip[0][0] + B2.x*ip[1][0]; G[0][1] = B1.x*ip[0][1] + B2.x*ip[1][1];
      G[1][0] = B1.y*ip[0][0] + B2.y*ip[1][0]; G[1][1] = B1.y*ip[0][1] + B2.y*ip[1][1];
      double psi=0, e1=0, e2=0;
      lattice_polar_2d( G, psi, e1, e2 );
      if( filter && ! filter( p.i, p.j, q.i, q.j, psi ) ) continue;
      const double score = std::max( std::fabs(e1) , std::fabs(e2) );
      const double tw = std::fabs( psi );
      const long idx = std::labs(p.i)+std::labs(p.j)+std::labs(q.i)+std::labs(q.j);
      const bool better = score < best_score - 1.e-9
                       || ( std::fabs(score-best_score) <= 1.e-9 && ( tw < best_tw - 1.e-9 || ( std::fabs(tw-best_tw) <= 1.e-9 && idx < best_idx ) ) );
      if( better )
      {
        best_score = score; best_tw = tw; best_idx = idx;
        best.i = p.i; best.j = p.j; best.k = q.i; best.l = q.j;
        for(int r=0;r<2;r++) for(int c=0;c<2;c++) best.G[r][c] = G[r][c];
        best.twist = psi; best.strain1 = e1; best.strain2 = e2; best.found = true;
      }
    }
    return best;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // common in-plane supercell of two crystals : B1 = i a1 + j a2, B2 = k a1 + l a2 (lattice vectors of crystal 1, kept
  // unstrained), lengths in [min_len, max_len], reduced (|B1| <= |B2|, |B1.B2| <= |B1|^2/2), and the best match of
  // the plane lattice (b1, b2) of crystal 2 to B1, B2. The misorientation is the angle, about the normal, from a1 to
  // b1 (each in its crystal, after the rotations that bring both into the box).
  struct LatticeCommonSupercell
  {
    long i=1, j=0, k=0, l=1;
    LatticePlaneMatch m;
    double area = 0.0;
    double misorientation = 0.0;   // radians
    bool found = false;
  };

  enum LatticeCommonObjective { LATTICE_SMALLEST_BOX = 0 , LATTICE_SMALLEST_STRAIN = 1 , LATTICE_SMALLEST_TWIST = 2 };

  struct LatticeCommonOptions
  {
    double min_len = 25.0, max_len = 60.0, max_strain = 0.02;
    int objective = LATTICE_SMALLEST_BOX;
    size_t keep = 1;                                   // number of candidates returned
    std::function<bool(long,long,long,long)> box_filter;   // (i,j,k,l) of B1, B2 in the plane of crystal 1
    LatticePlaneFilter second_filter;                  // (i,j,k,l) of p, q in the plane of crystal 2, misorientation
  };

  // candidates within max_strain, best first (empty : none within max_strain; then best_out is the smallest strain)
  inline std::vector<LatticeCommonSupercell> lattice_common_supercells( const Vec3d& a1, const Vec3d& a2, const Vec3d& b1, const Vec3d& b2,
                                                                         const LatticeCommonOptions& opt, LatticeCommonSupercell& best_out )
  {
    const double area1 = std::fabs( a1.x*a2.y - a1.y*a2.x );
    const double area2 = std::fabs( b1.x*b2.y - b1.y*b2.x );
    const double h1 = area1 / std::max( std::hypot(a1.x,a1.y) , std::hypot(a2.x,a2.y) );
    const double h2 = area2 / std::max( std::hypot(b1.x,b1.y) , std::hypot(b2.x,b2.y) );
    const long n1 = long( std::ceil( opt.max_len / h1 ) ) + 1;
    const long n2 = long( std::ceil( opt.max_len * ( 1.0 + 3.0*opt.max_strain ) / h2 ) ) + 1;
    struct V { long i, j; Vec3d v; double len; };
    std::vector<V> vs;
    for(long i=-n1;i<=n1;i++) for(long j=-n1;j<=n1;j++)
    {
      if( i==0 && j==0 ) continue;
      const Vec3d v = { i*a1.x + j*a2.x , i*a1.y + j*a2.y , 0.0 };
      const double len = std::hypot( v.x, v.y );
      if( len >= opt.min_len - 1.e-9 && len <= opt.max_len + 1.e-9 ) vs.push_back( V{i,j,v,len} );
    }
    std::vector<LatticeCommonSupercell> all;
    best_out = LatticeCommonSupercell{};
    double best_any = std::numeric_limits<double>::max();
    for(const auto& p : vs)
    {
      for(const auto& q : vs)
      {
        if( q.len < p.len - 1.e-9 ) continue;
        const double cross = p.v.x*q.v.y - p.v.y*q.v.x;
        if( cross <= 1.e-9 ) continue;
        const double dt = p.v.x*q.v.x + p.v.y*q.v.y;
        if( std::fabs(dt) > 0.5*p.len*p.len + 1.e-9 ) continue;
        if( opt.box_filter && ! opt.box_filter( p.i, p.j, q.i, q.j ) ) continue;
        // in the frame B1 along x : crystal 1 is rotated by -phi1
        const double phi1 = std::atan2( p.v.y , p.v.x );
        const double c = p.v.x / p.len, s = p.v.y / p.len;
        const Vec3d B1 = { p.len , 0.0 , 0.0 };
        const Vec3d B2 = { c*q.v.x + s*q.v.y , -s*q.v.x + c*q.v.y , 0.0 };
        LatticePlaneFilter f2;
        if( opt.second_filter ) f2 = [&](long i, long j, long k, long l, double psi) { return opt.second_filter( i, j, k, l, lattice_wrap_angle( psi + phi1 ) ); };
        const auto m = lattice_match_plane( b1, b2, B1, B2, opt.max_strain, n2, f2 );
        if( ! m.found ) continue;
        LatticeCommonSupercell cs;
        cs.i = p.i; cs.j = p.j; cs.k = q.i; cs.l = q.j;
        cs.m = m; cs.area = cross; cs.misorientation = lattice_wrap_angle( m.twist + phi1 ); cs.found = true;
        if( m.max_strain() < best_any ) { best_any = m.max_strain(); best_out = cs; }
        if( m.max_strain() <= opt.max_strain ) all.push_back( cs );
      }
    }
    auto key = [&](const LatticeCommonSupercell& c) -> std::array<double,3>
    {
      const double e = c.m.max_strain(), a = c.area, t = std::fabs(c.misorientation);
      if( opt.objective == LATTICE_SMALLEST_STRAIN ) return { e, a, t };
      if( opt.objective == LATTICE_SMALLEST_TWIST ) return { t, a, e };
      return { a, e, t };
    };
    std::stable_sort( all.begin(), all.end(), [&](const LatticeCommonSupercell& x, const LatticeCommonSupercell& y)
    {
      const auto kx = key(x), ky = key(y);
      for(int n=0;n<3;n++) { const double tol = 1.e-9 * std::max( {1.0, std::fabs(kx[n]), std::fabs(ky[n])} ); if( kx[n] < ky[n]-tol ) return true; if( kx[n] > ky[n]+tol ) return false; }
      return false;
    });
    // distinct candidates : same area, strain and misorientation are the same box seen from another vector
    std::vector<LatticeCommonSupercell> out;
    for(const auto& c : all)
    {
      bool dup = false;
      for(const auto& o : out)
      {
        if( std::fabs(o.area-c.area) <= 1.e-6*c.area && std::fabs(o.m.max_strain()-c.m.max_strain()) <= 1.e-7
         && std::fabs(std::fabs(o.misorientation)-std::fabs(c.misorientation)) <= 1.e-6 ) { dup = true; break; }
      }
      if( ! dup ) out.push_back( c );
      if( out.size() >= std::max( size_t(1) , opt.keep ) ) break;
    }
    return out;
  }

  // integer vector parallel to another (same direction)
  inline bool lattice_parallel( const LatticeIVec3& a, const LatticeIVec3& b )
  {
    const long cx = a[1]*b[2]-a[2]*b[1], cy = a[2]*b[0]-a[0]*b[2], cz = a[0]*b[1]-a[1]*b[0];
    return cx==0 && cy==0 && cz==0 && lattice_idot(a,b) > 0;
  }
  // crystal direction of i A1 + j A2 (A1, A2 : first columns of the supercell N, in the basis a, b, c)
  inline LatticeIVec3 lattice_plane_uvw( const LatticeIMat3& N, long i, long j )
  {
    return { i*N[0][0]+j*N[1][0] , i*N[0][1]+j*N[1][1] , i*N[0][2]+j*N[1][2] };
  }
  // coordinates (i, j) of a crystal direction in the plane basis (A1, A2) of the supercell N; false if not in the plane
  inline bool lattice_plane_coords( const LatticeIMat3& N, const LatticeIVec3& uvw, long& i, long& j )
  {
    const Vec3d s = onika::math::inverse( lattice_imat_to_mat(N) ) * lattice_dvec(uvw);
    if( std::fabs(s.z) > 1.e-6 || std::fabs(s.x-std::round(s.x)) > 1.e-6 || std::fabs(s.y-std::round(s.y)) > 1.e-6 ) return false;
    i = std::lround(s.x); j = std::lround(s.y);
    return true;
  }
}

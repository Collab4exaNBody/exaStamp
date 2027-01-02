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


#include "meam_reference_structure.h"
#include "meam_alloy.h"

#include <onika/log.h>
#include <algorithm>
#include <cmath>

namespace exaStamp
{
  MeamReferenceStructure::MeamReferenceStructure( MeamLattice lattice, bool alloy )
  {
    struct Site { double x, y, z; int element; };
    struct Atom { double x, y, z, d; int element; };

    // cell vectors are orthogonal (a, b, c), sites in fractions of the cell
    double b = 1.0, c = 1.0;
    std::vector<Site> sites;
    auto fcc = [&]( double o, int e ) { for( const Site& p : { Site{0,0,0,e}, Site{.5,.5,0,e}, Site{.5,0,.5,e}, Site{0,.5,.5,e} } ) sites.push_back( { p.x+o, p.y+o, p.z+o, e } ); };
    switch( lattice )
    {
      case MeamLattice::FCC: fcc( 0.0, 0 ); break;
      case MeamLattice::BCC: sites = { {0,0,0,0}, {.5,.5,.5,0} }; break;
      case MeamLattice::SC:  sites = { {0,0,0,0} }; break;
      case MeamLattice::HCP: // ideal c/a
        b = std::sqrt( 3.0 ); c = std::sqrt( 8.0 / 3.0 );
        sites = { {0,0,0,0}, {.5,.5,0,0}, {.5,1./6.,.5,0}, {0,2./3.,.5,0} };
        break;
      case MeamLattice::DIA: fcc( 0.0, 0 ); fcc( 0.25, alloy ? 1 : 0 ); two_elements = alloy; break;
      case MeamLattice::B1:  fcc( 0.0, 0 ); fcc( 0.5, 1 ); two_elements = true; break;
      case MeamLattice::B2:  sites = { {0,0,0,0}, {.5,.5,.5,1} }; two_elements = true; break;
    }

    std::vector<Atom> atoms;       // around the first site
    static constexpr int N = 3;
    for(int i=-N;i<=N;i++) for(int j=-N;j<=N;j++) for(int k=-N;k<=N;k++) for(const auto& p : sites)
    {
      const double x = i + p.x, y = ( j + p.y ) * b, z = ( k + p.z ) * c;
      const double d = std::sqrt( x*x + y*y + z*z );
      if( d > 1e-9 ) atoms.push_back( { x, y, z, d, p.element } );
    }
    std::sort( atoms.begin(), atoms.end(), []( const Atom& p, const Atom& q ) { return p.d < q.d; } );
    static constexpr double tol = 1e-6;
    const double d1 = atoms[0].d;
    size_t n1 = 0;
    while( atoms[n1].d < d1 + tol ) ++ n1;
    const double d2 = atoms[n1].d;
    size_t n2 = n1;
    while( atoms[n2].d < d2 + tol ) ++ n2;
    Z1 = int( n1 ); Z2 = int( n2 - n1 );
    first_distance = d1; ratio = d2 / d1;
    for(size_t k=0;k<n2;k++)
      if( ( atoms[k].element == 0 ) != ( k >= n1 || !two_elements ) ) exanb::fatal_error() << "MEAM: unexpected neighbor shells in " << meam_lattice_name( lattice ) << std::endl;

    // same angular sums as in the energy, neighbors of unit density
    MeamDensity rho;
    for(size_t k=0;k<n1;k++)
    {
      const double one[4] = { 1.0, 1.0, 1.0, 1.0 };
      rho.add( atoms[k].x / d1, atoms[k].y / d1, atoms[k].z / d1, one );
    }
    double q[3];
    rho.squares( q );
    s = { rho.rho0 * rho.rho0, q[0], q[1], q[2] };
    for(double& v : s) if( std::fabs( v ) < 1e-10 ) v = 0.0;

    // atoms between the central atom and a second neighbor
    const Atom& j = atoms[n1];
    for(const auto& k : atoms)
    {
      const double rik2 = k.d*k.d, rij2 = d2*d2;
      const double rjk2 = (k.x-j.x)*(k.x-j.x) + (k.y-j.y)*(k.y-j.y) + (k.z-j.z)*(k.z-j.z);
      if( rjk2 < tol ) continue;
      double num, den;
      if( meam_screening_ellipse( rij2, rik2, rjk2, num, den ) && den > tol ) second_neighbor_screening.push_back( { num / den, k.element == 0 } );
    }
  }
}

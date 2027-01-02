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

/// @file 
/// @brief Definition of MEAM  potential
/// @author Raphael Pratt (c) CEA 2016

#pragma once

#include "meam_compute_func.h"
#include <exaStamp/potential/pair_potentials/lennard_jones/lennard_jones.h>
#include <exanb/core/particle_type_pair.h>

#include <string>
#include <vector>

namespace exaStamp
{
  struct MeamLJParms
  {
    LennardJonesParms lj;
    double rcut2 = 0.0;
    double ecut = 0.0;
  };

  struct UserMeamLJPair
  {
    int pair_id = -1;
    double rcut;
    MeamLJParms lj;
    std::string type_a;
    std::string type_b;
  };

  using UserMeamLJParameters = std::vector<UserMeamLJPair>;

  // Lennard-Jones between all the pairs of types other than MEAM-MEAM: force on atom i, half of the energy and of the virial of its pairs
  template<bool HasVirial>
  struct MeamLJPairFunctor
  {
    MeamCandidates candidates;
    MeamOwnedCells owned;
    const double* __restrict__ x = nullptr;
    int meam_type = -1;
    const MeamLJParms* __restrict__ lj_parms = nullptr; // by unique_pair_id
    double* __restrict__ f = nullptr;
    double* __restrict__ ep = nullptr;
    double* __restrict__ virial = nullptr;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      if( ! owned( candidates.cell_of[i] ) ) return;
      const double* a = x + 4*i;
      const int ta = int( a[3] );
      double fx = 0.0, fy = 0.0, fz = 0.0, e_sum = 0.0;
      double v[9] = { 0.,0.,0., 0.,0.,0., 0.,0.,0. };
      candidates.for_each( i , [&]( size_t j )
      {
        const double* b = x + 4*j;
        const int tb = int( b[3] );
        if( ta == meam_type && tb == meam_type ) return;
        const MeamLJParms& lj = lj_parms[ exanb::unique_pair_id( ta, tb ) ];
        const double dx = b[0]-a[0], dy = b[1]-a[1], dz = b[2]-a[2];
        const double d2 = dx*dx + dy*dy + dz*dz;
        if( d2 > lj.rcut2 ) return;
        const double r = sqrt( d2 );
        double e = 0.0, de = 0.0;
        lj_compute_energy( lj.lj , PairPotentialMinimalParameters{} , r , e , de );
        de /= r;
        const double gx = dx*de, gy = dy*de, gz = dz*de;
        fx += gx; fy += gy; fz += gz;
        e_sum += .5 * ( e - lj.ecut );
        if constexpr ( HasVirial )
        {
          v[0] -= .5*gx*dx; v[1] -= .5*gx*dy; v[2] -= .5*gx*dz; v[3] -= .5*gy*dx; v[4] -= .5*gy*dy; v[5] -= .5*gy*dz; v[6] -= .5*gz*dx; v[7] -= .5*gz*dy; v[8] -= .5*gz*dz;
        }
      } );
      f[3*i] += fx; f[3*i+1] += fy; f[3*i+2] += fz;
      ep[i] += e_sum;
      if constexpr ( HasVirial ) for(int k=0;k<9;k++) virial[9*i+k] += v[k];
    }
  };
}

#include <yaml-cpp/yaml.h>
#include <exaStamp/yaml_check_keys.h>

// Yaml conversion operators, allows to read potential parameters from config file
namespace YAML
{
  template<> struct convert<exaStamp::UserMeamLJPair>
  {
    static bool decode(const Node& node, exaStamp::UserMeamLJPair& v)
    {
      v = exaStamp::UserMeamLJPair{};
      if( !node.IsMap() ) { return false; }
      exaStamp::check_yaml_keys( node , { "type_a", "type_b", "epsilon", "sigma", "rcut" } , "meam lj pair" );
      v.type_a = node["type_a"].as<std::string>();
      v.type_b = node["type_b"].as<std::string>();
      v.lj.lj.epsilon = node["epsilon"].as<onika::physics::Quantity>().convert();
      v.lj.lj.sigma = node["sigma"].as<onika::physics::Quantity>().convert();
      v.rcut = node["rcut"].as<onika::physics::Quantity>().convert();
      double e=0.0, de=0.0;
      if( v.rcut > 0.0 ) exaStamp::lj_compute_energy( v.lj.lj , exaStamp::PairPotentialMinimalParameters{} , v.rcut , e , de );    
      v.lj.ecut = e;
      v.lj.rcut2 = v.rcut * v.rcut;
      return true;
    }
  };
}



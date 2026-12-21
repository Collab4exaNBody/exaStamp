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

#include <cmath>
#include <yaml-cpp/yaml.h>
#include <exaStamp/yaml_check_keys.h>
#include <onika/physics/units.h>
#include <onika/physics/constants.h>
#include <onika/cuda/cuda.h>
#include <exaStamp/unit_system.h>
#include <exaStamp/potential_factory/pair_potential.h>

namespace exaStamp
{
  using namespace exanb;

  // LennardJones Parameters
  struct LennardJonesParms
  {
    double epsilon = 0.0;
    double sigma = 0.0;
  };

//# pragma omp declare simd uniform(p,ppp) notinbranch
  ONIKA_HOST_DEVICE_FUNC
  inline void lj_compute_energy(const LennardJonesParms& p, const PairPotentialMinimalParameters&, double r, double& e, double& de)
  {
    assert( r > 0. );
    double ratio = p.sigma / r;
    double ratio2 = ratio * ratio;
    double ratio6 = ratio2 * ratio2 * ratio2;  // attractive
    double ratio12 = ratio6 * ratio6;          // repulsive
    e = 4. * p.epsilon * (ratio12-ratio6) ;
    de = ( -24. * p.epsilon * (2.*ratio12-ratio6) ) / r;
  }

  // Force-only r^2 form, used by lj_compute_force_ell on the steps that need no energy nor virial
  // (USTAMP_POTENTIAL_FORCE_R2 in potential.h). Same formula as LAMMPS lj/cut: one division, no square root.
  // lj_force_r2 returns (dE/dr)/r, the de/r of lj_compute_energy: f_i += lj_force_r2(d2) * (r_j - r_i).
  struct LennardJonesR2Parms
  {
    double lj1 = 0.0; // 48 epsilon sigma^12
    double lj2 = 0.0; // 24 epsilon sigma^6
  };

  inline LennardJonesR2Parms lj_force_r2_params(const LennardJonesParms& p)
  {
    const double s6 = p.sigma * p.sigma * p.sigma * p.sigma * p.sigma * p.sigma;
    return LennardJonesR2Parms{ 48. * p.epsilon * s6 * s6 , 24. * p.epsilon * s6 };
  }

  ONIKA_HOST_DEVICE_FUNC
  inline double lj_force_r2(const LennardJonesR2Parms& p, double d2)
  {
    const double r2inv = 1.0 / d2;
    const double r6inv = r2inv * r2inv * r2inv;
    return r6inv * ( p.lj2 - p.lj1 * r6inv ) * r2inv;
  }

}

// Yaml conversion operators, allows to read potential parameters from config file
namespace YAML
{
  using exaStamp::LennardJonesParms;
  using onika::physics::Quantity;

  template<> struct convert<LennardJonesParms>
  {
    static bool decode(const Node& node, LennardJonesParms& v)
    {
      v = LennardJonesParms{};
      if( !node.IsMap() ) { return false; }
      exaStamp::check_yaml_keys( node , { "epsilon", "sigma" } , "lj parameters" );
      v.epsilon = node["epsilon"].as<Quantity>().convert();
      v.sigma   = node["sigma"]  .as<Quantity>().convert();
      //std::cout<<"epsilon="<<v.epsilon<<", sigma="<<v.sigma<<std::endl;
      return true;
    }
  };
}


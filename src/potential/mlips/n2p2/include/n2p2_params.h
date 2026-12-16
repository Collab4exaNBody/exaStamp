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

#include <yaml-cpp/yaml.h>
#include <exaStamp/yaml_check_keys.h>
#include <string>

struct N2p2Params
{
  std::string dir;          // directory with input.nn, scaling.data and weights.ZZZ.data
  double cflength = 1.0;    // model length unit per Angstrom (1.8897261 for a model in Bohr)
  double cfenergy = 1.0;    // model energy unit per eV (0.0367493 for a model in Hartree)
  double mem_gb = 1.0;      // budget of the per-chunk buffers of n2p2_force
};

namespace YAML
{
  template<> struct convert<N2p2Params>
  {
    static bool decode(const Node& node, N2p2Params& v)
    {
      if( !node.IsMap() ) { return false; }
      exaStamp::check_yaml_keys( node , { "dir", "cflength", "cfenergy", "mem_gb" } , "n2p2 parameters" );
      if( !node["dir"] ) { return false; }
      v.dir = node["dir"].as<std::string>();
      if( node["cflength"] ) v.cflength = node["cflength"].as<double>();
      if( node["cfenergy"] ) v.cfenergy = node["cfenergy"].as<double>();
      if( node["mem_gb"] ) v.mem_gb = node["mem_gb"].as<double>();
      return true;
    }
  };
}

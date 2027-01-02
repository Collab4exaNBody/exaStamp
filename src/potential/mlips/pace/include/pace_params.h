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

// Parameters of pace_init and the context it builds for pace_force (shared ACE engine, exaStamp/mlip_utils/ace).

#include <exaStamp/mlip_utils/ace/ace_tables.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include "pace_gpu_tables.h"
#include <exaStamp/yaml_check_keys.h>
#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

struct PaceParams
{
  std::string pace_coef;          // .yace or .ace model
  bool recursive = true;          // 'algorithm' (recursive / product): kept for compatibility, one evaluation algorithm
  int  nt        = 1;             // 'nspecies': kept for compatibility (species are mapped by name)
  int  chunksize = 0;             // central atoms per kernel chunk, 0: from mem_gb
  double mem_gb  = 1.0;           // budget of the per-chunk buffers
  bool analytic  = false;         // radial functions evaluated directly instead of the splines (debug)
};

namespace exaStamp
{
  struct PaceContext
  {
    std::shared_ptr<mlip_ace::AceTables> tables;
    double rcut = 0.0;
    std::vector<int> species_type;    // exaStamp species index -> model element (-1: not in the model)
    double mem_gb = 1.0;
    int chunksize = 0;
    mlip_utils::FlatBonds flat;
    mlip_ace::AceBuffers buf;
    pace_gpu::PaceGpuTables gpu_tables;   // register-resident GPU kernels (pace_gpu.h), built at the first GPU call
    std::shared_ptr<pace_gpu::PaceGpuWork> gpu_work;   // their device memory
    inline int ntypes() const { int n = 0; for(int t : species_type) n = std::max( n , t + 1 ); return n; }
  };
}

namespace YAML
{
  template<> struct convert<PaceParams>
  {
    static bool decode(const Node& node, PaceParams& v)
    {
      if( !node.IsMap() ) { return false; }
      exaStamp::check_yaml_keys( node , { "coef", "algorithm", "nspecies", "chunksize", "mem_gb", "analytic" } , "pace parameters" );
      if( !node["coef"] ) { return false; }
      v.pace_coef = node["coef"].as<std::string>();
      if( node["algorithm"] ) { v.recursive = ( node["algorithm"].as<std::string>() == "recursive" ); }
      if( node["nspecies"]  ) { v.nt        = node["nspecies"].as<int>();  }
      if( node["chunksize"] ) { v.chunksize = node["chunksize"].as<int>(); }
      if( node["mem_gb"]    ) { v.mem_gb    = node["mem_gb"].as<double>(); }
      if( node["analytic"]  ) { v.analytic  = node["analytic"].as<bool>(); }
      return true;
    }
  };
}

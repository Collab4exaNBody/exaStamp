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

#include <exaStamp/mlip_pod/pod_kernels.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>

#include <memory>
#include <string>
#include <vector>

// model built by pod_init, with the flat arrays pod_force and compute_descriptor_pod gather into
struct PodContext
{
  std::vector<std::string> elements;          // POD elements, in the order of the parameter file
  std::vector<int> type_map;                  // exaStamp species index -> POD element (by name)
  int nspecies = 1;

  std::shared_ptr<exaStamp::mlip_pod::PodTables> tables;
  double mem_gb = 1.0;                        // budget of the per-chunk buffers
  exaStamp::mlip_utils::FlatBonds flat;
  exaStamp::mlip_pod::PodBuffers buf;
};

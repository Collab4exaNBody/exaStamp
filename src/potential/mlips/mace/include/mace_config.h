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

#include <exaStamp/mlip_mace/mace_driver.h>
#include <exaStamp/mlip_mace/mace_gpu.h>
#include <exaStamp/mlip_mace/mace_spline.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>

#include <memory>
#include <string>
#include <vector>

// model built by mace_init, with the flat arrays and work buffers of mace_force
struct MaceContext
{
  std::shared_ptr<exaStamp::mlip_mace::MaceProgram> program;
  std::vector<int> type_map;                  // exaStamp species index -> model element (by atomic number)
  exaStamp::mlip_utils::FlatBonds flat;
  exaStamp::mlip_mace::MaceWork work;
  exaStamp::mace_gpu::MaceGpuBuffers gpu;
  std::string gpu_unsupported;                // why the model runs on the host only (empty: it can run on the GPU)
  bool gpu_logged = false;
  bool chunk_logged = false;   // bond chunks reported once
  double edge_budget_gb = -1.0;  // radial values budget in use (edge_memory_gb, or its automatic value)
  double edge_budget_set = 0.0;  // edge_memory_gb it was derived from
  int edge_budget_dev = -1;      // for the device path (1) or the host path (0)
  std::shared_ptr<exaStamp::mlip_mace::MaceSpline> spline;   // radial tables (radial: spline)
  std::string spline_key;        // options and elements they were built for
};

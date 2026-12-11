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

#include <exaStamp/mlip_mtp/mtp_kernels.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>

#include <memory>
#include <vector>

// model built by mtp_init, with the flat arrays mtp_force and compute_descriptor_mtp gather into
struct MtpContext
{
  // exaStamp species index -> MTP species. Positional: .mtp files carry no species names, so species i of the
  // species block is MTP species i (mtp_init checks that the counts match)
  std::vector<int> type_map;
  int nspecies = 1;

  std::shared_ptr<exaStamp::mlip_mtp::MtpTables> tables;
  double mem_gb = 1.0;                       // budget of the per-chunk buffers
  exaStamp::mlip_utils::FlatBonds flat;
  exaStamp::mlip_mtp::MtpBuffers buf;
};

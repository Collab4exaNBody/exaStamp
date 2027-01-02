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

#include "meam_alloy.h"
#include "meam_neighbors.h"

#include <exaStamp/reactive/reactive_bond_list.h>
#include <onika/memory/allocator.h>

#include <cstdint>

namespace exaStamp
{
  // set by meam_alloy_init: potential, for meam_alloy_force and meam_alloy_force_opt, and work arrays of meam_alloy_force
  struct MeamAlloyWork
  {
    onika::memory::CudaMMVector<MeamAlloyPotential> pot;
    onika::memory::CudaMMVector<double> phi_table;
    MeamNeighbors neighbors;
    reactive::BondList atoms;                          // types, cells and packed positions of the flat atoms
    onika::memory::CudaMMVector<double> x, f, ep;
    onika::memory::CudaMMVector<int64_t> id;
    onika::memory::CudaMMVector<char> owned;
  };
}

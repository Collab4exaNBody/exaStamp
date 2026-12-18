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

#include <exaStamp/thermo_state/thermodynamic_state.h>
#include <string>
#include <vector>

namespace exaStamp
{
  // Thermodynamic states of particle subsets (one per species and/or per particle group), computed by
  // thermodynamic_state_subsets. Subset names are species names or group names.
  struct ThermodynamicStateSubsets
  {
    std::vector<std::string> m_names;
    std::vector<ThermodynamicState> m_states;
    inline size_t size() const { return m_names.size(); }
  };
}

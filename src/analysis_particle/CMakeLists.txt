#
# Licensed to the Apache Software Foundation (ASF) under one
# or more contributor license agreements. See the NOTICE file
# distributed with this work for additional information
# regarding copyright ownership. The ASF licenses this file
# to you under the Apache License, Version 2.0 (the
# "License"); you may not use this file except in compliance
# with the License. You may obtain a copy of the License at
#   http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing,
# software distributed under the License is distributed on an
# "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
# KIND, either express or implied. See the License for the
# specific language governing permissions and limitations
# under the License.
#

# lib/ + include/: Polyhedral Template Matching library (MIT, see PTM_LICENSE),
# https://github.com/pmla/polyhedral-template-matching
set(exaStampAnalysisParticle_LINK_LIBRARIES exaStampCompute exanbGridCellParticles exaStampThermoState exanbDefBox exanbIO exanbParticleNeighbors exaStampParticleSpecies)
# compute_carbon_lae uses the (header only) bond list of the reactive potentials
set(exaStampAnalysisParticle_INCLUDE_DIRS ${CMAKE_SOURCE_DIR}/src/potential/reactive/common/include)
onika_add_plugin(exaStampAnalysisParticle ${CMAKE_CURRENT_SOURCE_DIR})


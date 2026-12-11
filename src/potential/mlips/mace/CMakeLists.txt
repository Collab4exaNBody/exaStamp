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

# =====================================
# ===== exaStamp MACE potential   =====
# =====================================

option(EXASTAMP_MLIP_MACE_BUILD "Build the MACE potential (native kernels for TurboMACE .tmace models, no external library)" ON)

set(ONIKA_BUILD_exaStampMlipMace_DEFAULT ${EXASTAMP_MLIP_MACE_BUILD})
set(ONIKA_BUILD_exaStampMlipMace_FORCED ON)

if(EXASTAMP_MLIP_MACE_BUILD)
  # native kernels on the shared flat bonds of mlips/utils (exaStamp/mlip_mace/), no external library
  set(exaStampMlipMace_INCLUDE_DIRS ${EXASTAMP_MLIP_UTILS_INCLUDE_DIR})
  set(exaStampMlipMace_LINK_LIBRARIES exaStampPotential exanbParticleNeighbors)
endif()

onika_add_plugin(exaStampMlipMace ${CMAKE_CURRENT_SOURCE_DIR})

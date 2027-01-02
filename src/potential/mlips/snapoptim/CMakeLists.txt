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
# ===============================================
# ===  SNAP, staged GPU-oriented force kernel ===
# ===============================================
# Needs exaNBody's mdSnap contrib (SNAP parameter reader, Clebsch-Gordan and index tables).
# Default: follows EXASTAMP_MLIP_SNAP_BUILD.

option(EXASTAMP_MLIP_SNAPOPTIM_BUILD "Build the optimized SNAP force kernel (snap_force_optim)" ${EXASTAMP_MLIP_SNAP_BUILD})

if(EXASTAMP_MLIP_SNAPOPTIM_BUILD AND NOT XNB_BUILD_mdSnap)
  message(STATUS "exaNBody's mdSnap contrib not available, snap_force_optim is forced OFF")
endif()
set(ONIKA_BUILD_exaStampMlipSnapOptim_FORCED ON)
if(EXASTAMP_MLIP_SNAPOPTIM_BUILD AND XNB_BUILD_mdSnap)
  set(ONIKA_BUILD_exaStampMlipSnapOptim_DEFAULT ON)
else()
  set(ONIKA_BUILD_exaStampMlipSnapOptim_DEFAULT OFF)
endif()

# exaStampPotential: ZBL pair function used by the zbl_in_force table (pair_potentials/zbl/potential.h)
set(exaStampMlipSnapOptim_LINK_LIBRARIES mdSnap exaStampParticleSpecies exaStampPotential)
onika_add_plugin(exaStampMlipSnapOptim ${CMAKE_CURRENT_SOURCE_DIR})

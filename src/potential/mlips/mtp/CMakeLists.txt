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
# ====================================
# ===== exaStamp MTP potential   =====
# ====================================

option(EXASTAMP_MLIP_MTP_BUILD "Build MTP potential" OFF)

# Mirror our own explicit toggle into onika_add_plugin's auto-generated one so it doesn't show up
# as a second, redundant, independently-settable ccmake entry.
set(ONIKA_BUILD_exaStampMlipMTP_DEFAULT ${EXASTAMP_MLIP_MTP_BUILD})
set(ONIKA_BUILD_exaStampMlipMTP_FORCED ON)

# MTP needs no BLAS/LAPACK; like every MLIP, nothing is compiled when the toggle is off.
if(EXASTAMP_MLIP_MTP_BUILD)
  add_library(emtp STATIC emtp.cpp)
  target_include_directories(emtp PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
  target_compile_features(emtp PUBLIC cxx_std_17)
  set_target_properties(emtp PROPERTIES POSITION_INDEPENDENT_CODE ON)

  set(exaStampMlipMTP_LINK_LIBRARIES exaStampPotential exanbParticleNeighbors emtp)
  set(exaStampMlipMTP_INCLUDE_DIRS ${EXASTAMP_MLIP_UTILS_INCLUDE_DIR})
endif()

onika_add_plugin(exaStampMlipMTP ${CMAKE_CURRENT_SOURCE_DIR})

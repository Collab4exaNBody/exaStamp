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
# ==========================================================
# ===== exaStamp charge equilibration (QEq)            =====
# ==========================================================

set(exaStampQEq_LINK_LIBRARIES exaStampPotential exanbParticleNeighbors)
set(exaStampQEq_INCLUDE_DIRS ${EXASTAMP_REACTIVE_INCLUDE_DIR} ${EXASTAMP_REAXFF_INCLUDE_DIR})
onika_add_plugin(exaStampQEq ${CMAKE_CURRENT_SOURCE_DIR})

# gfx90a (MI250X): without -munsafe-fp-atomics, FP64 atomic adds are compare-and-swap loops (gfx942 uses the hardware
# instruction anyway). Here they target device-resident arrays (CudaMMVector, hipMalloc), where the hardware atomics
# are exact; they would not be on fine-grained host memory. EXASTAMP_REACTIVE_HW_FP_ATOMICS=OFF keeps the loops.
option(EXASTAMP_REACTIVE_HW_FP_ATOMICS "hardware FP64 atomics in the reactive GPU kernels on gfx90a (-munsafe-fp-atomics)" ON)
if(EXASTAMP_REACTIVE_HW_FP_ATOMICS AND "${CMAKE_HIP_ARCHITECTURES}" MATCHES "gfx90a" AND exaStampQEq_PLUGIN_LIB AND TARGET ${exaStampQEq_PLUGIN_LIB})
  target_compile_options(${exaStampQEq_PLUGIN_LIB} PRIVATE $<$<COMPILE_LANGUAGE:HIP>:-munsafe-fp-atomics>)
endif()

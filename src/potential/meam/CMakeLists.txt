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
# ===================================
# === micro-stamp meam potential  ===
# ===================================

set(exaStampMEAM_LINK_LIBRARIES exaStampPotential exanbParticleNeighbors lennard_jones)

# neighbor rows and launcher of the reactive potentials
set(exaStampMEAM_INCLUDE_DIRS ${EXASTAMP_REACTIVE_INCLUDE_DIR})

# kernel options of exastamp_gpu_kernel_tuning (cmake/GpuKernelTuning.cmake) for the force operators
if(ONIKA_USE_HIP)
  set(MEAM_GPU_OPTIONS "")
  if(EXASTAMP_GPU_MAX_THREADS_PER_BLOCK GREATER 0)
    list(APPEND MEAM_GPU_OPTIONS --gpu-max-threads-per-block=${EXASTAMP_GPU_MAX_THREADS_PER_BLOCK})
  endif()
  if(EXASTAMP_GPU_HW_FP_ATOMICS AND "${CMAKE_HIP_ARCHITECTURES}" MATCHES "gfx90a")
    list(APPEND MEAM_GPU_OPTIONS -munsafe-fp-atomics)
  endif()
  set_source_files_properties(meam_force.cu meam_lj_force.cu meam_alloy_force.cu meam_alloy_force_opt.cu PROPERTIES COMPILE_OPTIONS "${MEAM_GPU_OPTIONS}")
endif()

onika_add_plugin(exaStampMEAM ${CMAKE_CURRENT_SOURCE_DIR})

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
# ====================================================================
# === micro-stamp pair potential compute operator library library  ===
# ====================================================================

option(EXASTAMP_MDSTRESSLAB_BUILD "Build the MDStressLab++ interface (needs MDStressLab++ and KIM-API)" OFF)

if(EXASTAMP_MDSTRESSLAB_BUILD)
  # MDStressLab++ (https://github.com/nikhil-admal/MDStressLab) has no install rules:
  # point MDSTRESSLAB_ROOT at its source tree, MDSTRESSLAB_LIBRARY_DIR at the directory
  # holding libMDStressLab++ (default: <root>/build/src). A package exporting
  # MDStressLab++::MDStressLab++ is used if found first.
  find_package(KIM-API 2.2 REQUIRED CONFIG)
  find_package(MDStressLab++ CONFIG QUIET)
  if(NOT TARGET MDStressLab++::MDStressLab++)
    set(MDSTRESSLAB_ROOT "" CACHE PATH "MDStressLab++ source tree")
    set(MDSTRESSLAB_LIBRARY_DIR "" CACHE PATH "Directory of libMDStressLab++ (default <MDSTRESSLAB_ROOT>/build/src)")
    find_path(MDSTRESSLAB_INCLUDE_DIR calculateStress.h
      HINTS ${MDSTRESSLAB_ROOT}/include/MDStressLab++ PATH_SUFFIXES include/MDStressLab++ REQUIRED)
    find_library(MDSTRESSLAB_LIBRARY MDStressLab++
      HINTS ${MDSTRESSLAB_LIBRARY_DIR} ${MDSTRESSLAB_ROOT}/build/src ${MDSTRESSLAB_ROOT}/lib REQUIRED)
    add_library(MDStressLab++::MDStressLab++ UNKNOWN IMPORTED)
    set_target_properties(MDStressLab++::MDStressLab++ PROPERTIES
      IMPORTED_LOCATION ${MDSTRESSLAB_LIBRARY}
      INTERFACE_INCLUDE_DIRECTORIES ${MDSTRESSLAB_INCLUDE_DIR}
      INTERFACE_LINK_LIBRARIES KIM-API::kim-api)
    message(STATUS "MDStressLab++: ${MDSTRESSLAB_LIBRARY}")
  endif()
  set(exaStampMDStressLab_LINK_LIBRARIES exaStampParticleSpecies exanbGridCellParticles exanbCompute MDStressLab++::MDStressLab++ KIM-API::kim-api)
  onika_add_plugin(exaStampMDStressLab ${CMAKE_CURRENT_SOURCE_DIR})
endif()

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

# OpenKIM models (https://openkim.org) through the KIM API (kim-api >= 2.2, e.g. brew install kim-api
# or spack install kim-api). Models are installed with kim-api-collections-management.
option(EXASTAMP_KIM_BUILD "Build the OpenKIM interface (kim_init, kim_force), needs the KIM API" OFF)

if(EXASTAMP_KIM_BUILD)
  find_package(KIM-API 2.2 REQUIRED CONFIG)
  set(exaStampKIM_LINK_LIBRARIES exaStampPotential exanbParticleNeighbors KIM-API::kim-api)
  onika_add_plugin(exaStampKIM ${CMAKE_CURRENT_SOURCE_DIR})
endif()

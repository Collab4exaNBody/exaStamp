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
# ===== exaStamp reactive (bond-order) potentials      =====
# ==========================================================
# common/   : bond list and bond-graph tools shared by the bond-order potentials (header-only, plus a test operator)
# reaxff/   : ReaxFF (bonded, nonbonded, bonds dump, bond graph)
# analysis/ : NMF concentrations of bond-graph time series (nmf_concentrations, nmf_project)
# rebo/     : REBO (Brenner 2002, C-H)

set(EXASTAMP_REACTIVE_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/common/include)
set(EXASTAMP_REACTIVE_INCLUDE_DIR ${EXASTAMP_REACTIVE_INCLUDE_DIR} PARENT_SCOPE)
set(EXASTAMP_REAXFF_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/reaxff/include PARENT_SCOPE)

add_subdirectory(common)
add_subdirectory(reaxff)
add_subdirectory(analysis)
add_subdirectory(rebo)

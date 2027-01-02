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
# ======================================================= #
# ======= Machine Learning Interatomic Potentials ======= #
# ======================================================= #

# headers shared by the MLIP plugins (exaStamp/mlip_utils: ACE engine, flat bonds gather / scatter, onika launcher,
# spherical harmonics, descriptor writers)
set(EXASTAMP_MLIP_UTILS_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/utils/include)

# DeePMD, native kernels (no external library)
add_subdirectory(deepmd)
# Moment Tensor Potential
add_subdirectory(mtp)
# MACE (TurboMACE .tmace models), native kernels
add_subdirectory(mace)
# Neural Network Potential
add_subdirectory(n2p2)
# Atomic Cluster Expansion Potential (ML-PACE), native kernels of the shared ACE engine
add_subdirectory(pace)
# Proper Orthogonal Descriptor Potential
add_subdirectory(pod)
# Polynomial machine-learning potential (pypolymlp), native kernels
add_subdirectory(polymlp)
# Spectral Neighbor Analysis Potential
add_subdirectory(snap)
# Spectral Neighbor Analysis Potential (staged GPU-oriented force kernel)
add_subdirectory(snapoptim)
# Spectral Neighbor Analysis Potential (Legacy version)
add_subdirectory(snaplegacy)
# Spectral Neighbor Analysis Potential (external source version)
add_subdirectory(snaplmp)
# YE3T Atomic Cluster Expansion (.yace), native kernels of the shared ACE engine
add_subdirectory(ye3t)

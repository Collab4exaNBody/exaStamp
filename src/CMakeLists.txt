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
# ExaStamp specific packages

add_subdirectory(debug)
add_subdirectory(analysis_grid)
add_subdirectory(analysis_particle)
add_subdirectory(particle_species)
add_subdirectory(io)
add_subdirectory(compute)
add_subdirectory(mdstresslab)
add_subdirectory(particle_neighbors)
add_subdirectory(mpi)
add_subdirectory(parrinellorahman)
add_subdirectory(ttm)
add_subdirectory(potential_factory)
add_subdirectory(potential)
add_subdirectory(particle_charge)
add_subdirectory(lattice)
add_subdirectory(molecule)
add_subdirectory(rigidmol)
add_subdirectory(tutorial)
add_subdirectory(npt)
add_subdirectory(setup_system)
add_subdirectory(numerical_schemes)
add_subdirectory(thermo_state)
add_subdirectory(shock)
add_subdirectory(delaunay)

if(USE_RSA)
	add_subdirectory(rsa)
endif()

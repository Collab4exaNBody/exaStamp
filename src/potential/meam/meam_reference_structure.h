/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements. See the NOTICE file
distributed with this work for additional information
regarding copyright ownership. The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License. You may obtain a copy of the License at
  http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied. See the License for the
specific language governing permissions and limitations
under the License.
*/


#pragma once

#include "meam_alloy_parameters.h"

#include <array>
#include <vector>

namespace exaStamp
{
  // First two neighbor shells of an atom in a perfect crystal, from the positions of its atoms (host side).
  struct MeamReferenceStructure
  {
    // two_elements: the structure with an element on each sublattice (DIA is then zinc blende)
    explicit MeamReferenceStructure( MeamLattice lattice, bool alloy = false );

    // an atom that may screen a second neighbor bond, C: parameter of its ellipse
    struct Screening { double C; bool same_element; };   // same_element: as the atoms of the bond

    bool two_elements = false;     // first neighbors are of the other element, second neighbors of the same
    int Z1 = 0, Z2 = 0;
    double first_distance = 0.0;   // for a lattice constant of 1
    double ratio = 0.0;            // second / first neighbor distance
    std::array<double,4> s = {};   // squares of the angular sums (l = 0 to 3) over the first neighbors
    std::vector<Screening> second_neighbor_screening;
  };
}

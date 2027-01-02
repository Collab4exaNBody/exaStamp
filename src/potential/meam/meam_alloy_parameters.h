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

#include "meam_parameters.h"

#include <string>
#include <vector>

// Parameters of MEAM for several elements, with first or second nearest neighbor reference states (host side).
// They extend MeamParameters (one element, one reference state) and are read from the usual pair of MEAM files:
// a library (one entry of 19 values per element) and a parameter file (keyword(i,j,k) = value).
//
// Equations: M.I. Baskes, Phys. Rev. B 46, 2727 (1992); M.I. Baskes, Mater. Chem. Phys. 50, 152 (1997) (angular screening);
// B.-J. Lee and M.I. Baskes, Phys. Rev. B 62, 8564 (2000) (second neighbors); J.F. Ziegler, J.P. Biersack and U. Littmark (1985)
// (ZBL repulsion). File format: the usual MEAM library and parameter files.
//
// Units: eV and Angstrom (those of the files), not the internal units of MeamParameters read from YAML.

#ifndef XSTAMP_MEAM_ALLOY_MAX_ELEMENTS
#define XSTAMP_MEAM_ALLOY_MAX_ELEMENTS 8
#endif

namespace exaStamp
{
  static inline constexpr int MEAM_MAX_ELEMENTS = XSTAMP_MEAM_ALLOY_MAX_ELEMENTS;

  // reference structures. FCC, BCC, HCP, SC, DIA: one element; DIA (zinc blende), B1 (NaCl), B2 (CsCl): two elements
  enum class MeamLattice : int { FCC, BCC, HCP, SC, DIA, B1, B2 };

  // One element. Inherited members, same meaning as in MeamPotential: Ecoh, A, r0 (INVERSE of the first neighbor distance),
  // alpha, beta0-3, t0-3, Z, and s0-3, the squares of the angular sums over the first neighbors of the reference structure
  struct MeamElementParameters : public MeamParameters
  {
    MeamElementParameters() = default;   // not an aggregate (onika's memory accounting cannot decompose a derived one)
    std::string name;
    MeamLattice lattice = MeamLattice::FCC;
    double lattice_constant = 0.0;
    double rho_scale = 1.0;       // density scale of the element (rozero)
    int G_form = 0;               // 0, 4: sqrt(1+Gamma); 1: exp(Gamma/2); 3: 2/(1+exp(-Gamma)); -5: +-sqrt(|1+Gamma|)
    int atomic_number = 0;
  };

  // Reference state of a pair of elements (i,j), which gives its pair potential
  struct MeamPairParameters
  {
    MeamLattice lattice = MeamLattice::FCC;
    bool lattice_set = false;
    double Ecoh = 0.0;            // cohesive energy per atom of the reference structure
    double delta = 0.0;           // heat of formation, used if Ecoh is not given
    double alpha = 0.0;
    double re = 0.0;              // first neighbor distance at equilibrium
    double attrac = 0.0;          // cubic terms of the Rose energy
    double repuls = 0.0;
    bool second_neighbors = false;
    bool zbl = true;
  };

  struct MeamAlloyParameters
  {
    // --- input (YAML) ---
    std::string library_file;
    std::string parameter_file;                 // optional
    std::vector<std::string> element_names;     // order of the indices of the parameter file

    // --- from the files ---
    std::vector<MeamElementParameters> elements;
    std::vector<MeamPairParameters> pairs;      // n*n, symmetric
    std::vector<double> Cmin, Cmax;             // n*n*n: pair (i,j) screened by k, symmetric in (i,j)
    double rc = 4.0;                            // cutoff distance
    double rp = 0.1;                            // the cutoff function goes from 1 to 0 in [rc-rp,rc]
    double gsmooth_factor = 99.0;
    int augment_t1 = 1;                         // t1 += 3/5 t3 (parameters fitted without the Legendre term of rho3)
    int t_average = 0;                          // ialloy: 0 density average, 1 average of DYNAMO, 2 none
    int mixture_ref_t = 0;
    int rose_form = 0;
    int linear_negative_embedding = 0;
    int dynamic_background = 0;

    inline int n() const { return int( elements.size() ); }
    inline MeamPairParameters& pair(int i, int j) { return pairs[ i*n() + j ]; }
    inline const MeamPairParameters& pair(int i, int j) const { return pairs[ i*n() + j ]; }
    inline size_t triplet(int i, int j, int k) const { return ( size_t(i)*n() + j ) * n() + k; }

    // reads the files, applies the default values and the mixing rules
    void load();

    // distance within which an atom can screen a pair closer than rc
    double screening_cutoff() const;
  };

  std::string meam_lattice_name( MeamLattice l );
}

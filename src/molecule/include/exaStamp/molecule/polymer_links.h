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

#include <cstdint>
#include <vector>
#include <limits>

namespace exaStamp
{

  // A bond created by polymerisation : seed (chain end) atom and acceptor atom, with their molecule and monomer ids
  struct PolymerLink
  {
    uint64_t m_seed_id = 0;
    uint64_t m_seed_mol = 0;
    uint64_t m_acc_id = 0;
    uint64_t m_acc_mol = 0;
    double m_dist = 0.0;        // seed-acceptor distance at creation
    uint64_t m_seed_mono = 0;
    uint64_t m_acc_mono = 0;
  };

  // Links created at the current polymerisation step, identical on all MPI processes, sorted by seed id
  struct PolymerLinks
  {
    std::vector<PolymerLink> m_links;
    long m_step = 0;        // number of polymerisation steps done
  };

  // Polymerisation protocol parameters (Stamp4 Polymerisation_* keywords), internal units
  struct PolymerisationParameters
  {
    double m_time_freq = 0.0;          // time between two polymerisation steps
    double m_time_start = 0.0;
    double m_time_end = std::numeric_limits<double>::max();
    double m_gamma = 1.0;              // Langevin damping time (1 / friction)
    double m_coeff_langevin = 1.0;     // friction factor of phase 5
    double m_max_bond_length = 0.0;    // longest new or old link at the end of the approach phase
    long   m_tmax_approach = 10000;    // approach steps before long links may be destroyed
    double m_frac_long_bonds = 0.0;    // largest fraction of long links that may be destroyed
    double m_fmax = 0.0;               // repulsion force cap (phase 2)
    double m_lim_force = 0.0;          // minimisation convergence (largest force component)
    double m_conv_force_max = std::numeric_limits<double>::max(); // force component clipping in minimisation
    double m_destroy_search_radius = 0.0; // free monomers near a long old link (Stamp4 : rVerlet / 2)
  };

  // Polymerisation clock and phase (Stamp4 globals), identical on all MPI processes
  static constexpr int POLY_PHASE_EQUIL = -1;
  struct PolymerisationState
  {
    int m_phase = POLY_PHASE_EQUIL;
    double m_clock = 0.0;              // time since the start of the current polymerisation step
    long m_steps = 0;                  // MD steps since the start of the current polymerisation step
    int m_end_approach = 0;            // 0 : approach going on, 1 : no link to destroy, 2 : long links to destroy
    int m_min_done = 0;                // minimisation converged
    int m_end = 0;                     // 2 : no acceptor left after the last step, 1 : polymerisation over
    double m_dt_min = 0.0;             // minimisation step
    double m_fmax_old = 0.0;
    bool m_initialized = false;
    bool m_minimize = false;           // phase 4 before convergence : positions moved by steepest descent
    double m_friction_factor = 1.0;    // Langevin friction factor (CoeffLangevin in phase 5)
    bool m_rebuild = false;            // the connectivity must be rebuilt at the next step
    std::vector<uint64_t> m_destroy;   // seed ids of the links to destroy
  };

}

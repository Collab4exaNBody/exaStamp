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

#include <yaml-cpp/yaml.h>
#include <KIM_SimulatorHeaders.hpp>
#include <KIM_Log.hpp>

#include <memory>
#include <string>
#include <vector>

namespace exaStamp
{
  struct KIMParams
  {
    std::string model;
  };

  // Everything kim_init learns about the model, in exaStamp units (lengths in angstrom, energies in eV)
  struct KIMModelInfo
  {
    std::string model;
    std::vector<int> species_codes;      // KIM species code of each exaStamp particle type
    std::vector<double> nl_cutoffs;      // one cutoff per neighbor list requested by the model (angstrom)
    double cutoff = 0.0;                 // max of nl_cutoffs (angstrom): neighbor search radius
    double influence_distance = 0.0;     // angstrom: ghost layer thickness needed by the model
    double length_factor = 1.0;          // model length unit -> angstrom
    double energy_factor = 1.0;          // model energy unit -> eV
    bool particle_virial = false;        // model computes partialParticleVirial
    bool noncontrib_neighbors = false;   // model requests neighbor lists of non-contributing particles
  };

  // Open addressing map: grid particle index (cell_particle_offset[cell]+p) -> index in the KIM cluster
  struct KIMIndexMap
  {
    std::vector<size_t> keys;
    std::vector<int> values;
    std::vector<size_t> used;            // slots to clear before the next block
    size_t mask = 0;
    static constexpr size_t EMPTY = ~size_t(0);
    void clear();
    void reserve( size_t n );
    // returns the slot of key, inserted with value v if absent; inserted tells which
    int find_or_insert( size_t key, int v, bool& inserted );
  };

  // Cluster of one block of cells, kept from one neighbor list update to the next: the block
  // atoms (contributing) first, then their neighbors (not contributing). For models that request
  // neighbors of non-contributing particles, the neighbors of the block atoms (first ring) also have
  // complete lists, and their own neighbors (second ring) are added with empty lists.
  struct KIMBlock
  {
    int np = 0;
    int ncontrib = 0;
    std::vector<int> species;
    std::vector<int> contributing;
    std::vector<size_t> cell;            // grid cell of each cluster particle
    std::vector<unsigned int> part;      // index in its cell
    std::vector< std::vector<int> > nl_start;   // [list][nlisted+1], CSR neighbor lists (block atoms, then first ring)
    std::vector< std::vector<int> > nl_index;   // [list][...]
  };

  // One KIM model instance per OpenMP thread, with its ComputeArguments and scratch arrays
  struct KIMThreadContext
  {
    KIM::Model * model = nullptr;
    KIM::ComputeArguments * args = nullptr;
    const KIMBlock * block = nullptr;    // block of the current call, read by the neighbor list callback
    int np = 0;

    std::vector<double> coords;          // model length unit
    std::vector<double> forces;          // model units
    std::vector<double> particle_energy; // model energy unit
    std::vector<double> particle_virial; // model energy unit, Voigt order xx yy zz yz xz xy

    // scratch for block construction
    std::vector<double> pos;             // angstrom
    std::vector<unsigned int> nbh_owner;
    std::vector<int> nbh_index;
    std::vector<double> nbh_d2;
    KIMIndexMap index_map;

    KIMThreadContext() = default;
    KIMThreadContext(const KIMThreadContext&) = delete;
    KIMThreadContext& operator = (const KIMThreadContext&) = delete;
    ~KIMThreadContext();

    // gives the model the arrays of block b (sized here) for the next Compute
    void bind( const KIMBlock & b, bool with_virial );
  };

  struct KIMContext
  {
    KIMModelInfo info;
    std::vector< std::shared_ptr<KIMThreadContext> > m_thread_ctx;

    // block decomposition and clusters, valid until the next neighbor list update
    std::vector<KIMBlock> blocks;
    std::vector<size_t> cell_offsets;    // grid cell_particle_offset when the blocks were built
    long block_cells = 0;
    bool blocks_valid = false;

    bool initialized() const { return ! info.model.empty(); }
  };

  // Simulator-side unit conversions to the units exaStamp requests (angstrom, eV).
  // Return false for a unit this interface does not know.
  bool kim_length_to_angstrom( const KIM::LengthUnit& u, double& factor );
  bool kim_energy_to_ev( const KIM::EnergyUnit& u, double& factor );

  // Creates a model with exaStamp's requested units; on return *model is valid or the run aborted.
  // requested_units_accepted tells whether the model uses angstrom / eV directly.
  void kim_create_model( const std::string& name, KIM::Model ** model, int& requested_units_accepted );

  // Creates the per-thread context (model instance, compute arguments, neighbor list callback)
  std::shared_ptr<KIMThreadContext> kim_make_thread_context( const KIMModelInfo& info );
}

namespace YAML
{
  template<> struct convert<exaStamp::KIMParams>
  {
    static inline bool decode(const Node& node, exaStamp::KIMParams& v)
    {
      if( node.IsScalar() ) { v.model = node.as<std::string>(); return true; }
      if( ! node.IsMap() || ! node["model"] ) { return false; }
      v.model = node["model"].as<std::string>();
      return true;
    }
  };
}

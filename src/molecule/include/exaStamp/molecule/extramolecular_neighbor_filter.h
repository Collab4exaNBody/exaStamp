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

#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/oarray.h>
#include <exanb/core/grid_fields.h>
#include <exaStamp/molecule/molecule_compute_param.h>

#include <vector>
#include <algorithm>
#include <cassert>

namespace exaStamp
{
  using namespace exanb;

  // CPU neighbor filter of extramolecular_neighbors : drops intramolecular pairs (chemical_pair_pot_map, keyed by
  // atom ids, built by intramolecular_pair_list). Pairs within the cutoff are kept if d2 < rcut2.
  template<class CellsT, class FieldIdAccT, class FieldIdMolAccT>
  struct ExtraMolecularNeighborFilter
  {
    CellsT m_cells = {};
    ChemicalPairTableView m_pairs = {};
    FieldIdAccT m_field_id = {};
    FieldIdMolAccT m_field_idmol = {};
    inline bool operator () (double d2, double rcut2,size_t cell_a,size_t p_a,size_t cell_b,size_t p_b) const
    {
      if( !( d2 > 0.0 && d2 < rcut2 ) ) return false;
      // intramolecular pairs (removed from the neighbor lists) join atoms of the same molecule, and all atoms of a molecule
      // have the same idmol : atoms with different idmol need no lookup
      if( m_cells[cell_a][m_field_idmol][p_a] != m_cells[cell_b][m_field_idmol][p_b] ) return true;
      return m_pairs.link( m_cells[cell_a][m_field_id][p_a] , m_cells[cell_b][m_field_id][p_b] ) < 0;
    }
  };

  // Device filter of extramolecular_neighbors_gpu : same pairs as ExtraMolecularNeighborFilter.
  // Ids, not grid locations, are compared, so every periodic image of a ghost atom is excluded.
  template<class CellT>
  struct ExtraMolecularGpuFilter
  {
    const CellT * m_cells = nullptr;
    ChemicalPairTableView m_pairs = {};

    ONIKA_HOST_DEVICE_FUNC inline bool operator () ( uint64_t cell_a, unsigned int p_a, uint64_t cell_b, unsigned int p_b ) const
    {
      if( m_cells[cell_a][field::idmol][p_a] != m_cells[cell_b][field::idmol][p_b] ) return true;
      return m_pairs.link( m_cells[cell_a][field::id][p_a] , m_cells[cell_b][field::id][p_b] ) < 0;
    }
  };

}

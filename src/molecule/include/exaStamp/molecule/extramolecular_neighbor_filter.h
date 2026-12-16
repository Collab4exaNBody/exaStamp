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
    const ChemicalPairPotMap & chemPotMap;
    FieldIdAccT m_field_id = {};
    FieldIdMolAccT m_field_idmol = {};
    inline bool operator () (double d2, double rcut2,size_t cell_a,size_t p_a,size_t cell_b,size_t p_b) const
    {
      if( !( d2 > 0.0 && d2 < rcut2 ) ) return false;
      // intramolecular pairs (removed from the neighbor lists) join atoms of the same molecule, and all atoms of a molecule
      // have the same idmol : atoms with different idmol need no lookup
      if( m_cells[cell_a][m_field_idmol][p_a] != m_cells[cell_b][m_field_idmol][p_b] ) return true;
      const uint64_t id_a = m_cells[cell_a][m_field_id][p_a];
      const uint64_t id_b = m_cells[cell_b][m_field_id][p_b];
      onika::oarray_t<uint64_t,2> pair = { id_a , id_b };
      if( pair[0] > pair[1] )
      {
        pair = { id_b , id_a };
      }
      assert( pair[0] != pair[1] );
      return chemPotMap.find( pair ) == chemPotMap.end();
    }
  };

  // Intramolecular pairs as a sorted device array of (min id, max id), 2 words per pair, rebuilt from
  // chemical_pair_pot_map before each GPU neighbor list build.
  struct IntramolecularExclusionTable
  {
    onika::memory::CudaMMVector<uint64_t> m_pairs;
    std::vector< onika::oarray_t<uint64_t,2> > m_host;

    inline void build( const ChemicalPairPotMap & map )
    {
      m_host.clear();
      m_host.reserve( map.size() );
      for(const auto & mb : map.m_meta_bucket) for(const auto & x : mb)
      {
        auto p = x.first;
        if( p[0] > p[1] ) p = { p[1] , p[0] };
        m_host.push_back( p );
      }
      std::sort( m_host.begin() , m_host.end() , [](const onika::oarray_t<uint64_t,2>& a, const onika::oarray_t<uint64_t,2>& b)
                                                   { return a[0] < b[0] || ( a[0] == b[0] && a[1] < b[1] ); } );
      m_pairs.resize( m_host.size() * 2 );
      for(size_t i=0;i<m_host.size();i++) { m_pairs[2*i] = m_host[i][0]; m_pairs[2*i+1] = m_host[i][1]; }
    }
    inline size_t size() const { return m_pairs.size() / 2; }
  };

  // Device filter of extramolecular_neighbors_gpu : same pairs as ExtraMolecularNeighborFilter.
  // Ids, not grid locations, are compared, so every periodic image of a ghost atom is excluded.
  template<class CellT>
  struct ExtraMolecularGpuFilter
  {
    const CellT * m_cells = nullptr;
    const uint64_t * m_pairs = nullptr; // sorted (min id, max id) pairs, 2 words each
    size_t m_n_pairs = 0;

    ONIKA_HOST_DEVICE_FUNC inline bool operator () ( uint64_t cell_a, unsigned int p_a, uint64_t cell_b, unsigned int p_b ) const
    {
      if( m_cells[cell_a][field::idmol][p_a] != m_cells[cell_b][field::idmol][p_b] ) return true;
      const uint64_t id_a = m_cells[cell_a][field::id][p_a];
      const uint64_t id_b = m_cells[cell_b][field::id][p_b];
      const uint64_t k0 = ( id_a < id_b ) ? id_a : id_b;
      const uint64_t k1 = ( id_a < id_b ) ? id_b : id_a;
      // lower bound of (k0,k1)
      size_t lo = 0, hi = m_n_pairs;
      while( lo < hi )
      {
        const size_t mid = ( lo + hi ) / 2;
        const uint64_t m0 = m_pairs[2*mid], m1 = m_pairs[2*mid+1];
        if( m0 < k0 || ( m0 == k0 && m1 < k1 ) ) lo = mid + 1; else hi = mid;
      }
      return !( lo < m_n_pairs && m_pairs[2*lo] == k0 && m_pairs[2*lo+1] == k1 );
    }
  };

}

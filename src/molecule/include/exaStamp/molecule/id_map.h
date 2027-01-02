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
#include <cstddef>
#include <cassert>
#include <limits>
#include <vector>

namespace exaStamp
{
  // Map from atom ids to encoded grid locations (cell, index, type) : flat hash table with linear probing. An id may be
  // inserted several times (periodic images of ghost atoms). Usage : reset(n), then at most n concurrent insert(), then
  // concurrent lookups.
  class AtomLocationMap
  {
  public:
    struct Entry { uint64_t first; uint64_t second; };  // atom id, location
    static constexpr uint64_t EMPTY = std::numeric_limits<uint64_t>::max();

    inline void reset( size_t n )
    {
      size_t capacity = 16;
      while( capacity < 2*n ) capacity *= 2;
      if( capacity != m_table.size() ) { m_table.clear(); m_table.resize( capacity ); }
      m_mask = capacity - 1;
      m_size = n;
#     pragma omp parallel for schedule(static)
      for(size_t i=0;i<capacity;i++) m_table[i].first = EMPTY;
    }

    inline void insert( uint64_t id , uint64_t location )
    {
      assert( id != EMPTY );
      size_t i = first_slot( id );
      for(;;)
      {
        uint64_t expected = EMPTY;
        if( __atomic_load_n( & m_table[i].first , __ATOMIC_RELAXED ) == EMPTY
         && __atomic_compare_exchange_n( & m_table[i].first , & expected , id , false , __ATOMIC_RELAXED , __ATOMIC_RELAXED ) ) break;
        i = ( i + 1 ) & m_mask;
      }
      m_table[i].second = location;
    }

    inline const Entry* find( uint64_t id ) const
    {
      if( m_size == 0 || id == EMPTY ) return nullptr;
      for( size_t i = first_slot( id ) ; m_table[i].first != EMPTY ; i = ( i + 1 ) & m_mask )
      {
        if( m_table[i].first == id ) return & m_table[i];
      }
      return nullptr;
    }

    // calls f(location) for each entry with this id
    template<class FuncT> inline void for_each( uint64_t id , FuncT f ) const
    {
      if( m_size == 0 || id == EMPTY ) return;
      for( size_t i = first_slot( id ) ; m_table[i].first != EMPTY ; i = ( i + 1 ) & m_mask )
      {
        if( m_table[i].first == id ) f( m_table[i].second );
      }
    }

    inline const Entry* end() const { return nullptr; }
    inline size_t size() const { return m_size; }

  private:
    // consecutive ids (atoms of a molecule) share blocks of 8 slots
    inline size_t first_slot( uint64_t id ) const
    {
      uint64_t h = ( id >> 3 ) * 0x9E3779B97F4A7C15ull;
      h ^= h >> 32;
      return ( ( h << 3 ) | ( id & 7 ) ) & m_mask;
    }

    std::vector<Entry> m_table;
    size_t m_mask = 0;
    size_t m_size = 0;
  };

  using IdMap       = AtomLocationMap;
  using IdMapGhosts = AtomLocationMap;

  static inline uint64_t atom_from_idmap(const uint64_t id, const IdMap& id_map, const IdMapGhosts& id_map_ghosts)
  {
    auto it = id_map.find(id);
    if(it!=id_map.end()) { return it->second; }
    else
    {
      auto itg = id_map_ghosts.find(id);
      assert( itg != id_map_ghosts.end() );
      return itg->second;
    }
  }

  static inline uint64_t atom_from_idmap_if_found(const uint64_t id, const IdMap& id_map, const IdMapGhosts& id_map_ghosts, const uint64_t value_if_not_found=std::numeric_limits<uint64_t>::max() )
  {
    auto it = id_map.find(id);
    if(it!=id_map.end()) { return it->second; }
    else
    {
      auto itg = id_map_ghosts.find(id);
      if( itg != id_map_ghosts.end() ) return itg->second;
      else return value_if_not_found;
    }
  }

  static inline size_t all_atoms_from_idmap(const uint64_t id, const IdMap& id_map, const IdMapGhosts& id_map_ghosts, uint64_t* locations, size_t max_locations )
  {
    size_t n_locations = 0;
    auto it = id_map.find(id);
    if(it!=id_map.end())
    {
      assert( n_locations < max_locations );
      locations[ n_locations++ ] = it->second;
    }
    id_map_ghosts.for_each( id , [&]( uint64_t location )
    {
      assert( n_locations < max_locations );
      locations[ n_locations++ ] = location;
    } );
    return n_locations;
  }
  
}

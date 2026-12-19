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
#include <cstdint>
#include <cstddef>
#include <string>
#include <map>

namespace exaStamp
{

  // A particle group: a fixed set of particle ids, selected once (operator particle_group) and kept for the rest of
  // the run, whatever the particles' positions. Ids are not modified, so molecule connectivity (field cmol) stays valid.
  // Every MPI process holds the whole sorted id list, so membership survives particle migration.
  struct ParticleGroup
  {
    onika::memory::CudaMMVector<uint64_t> m_ids; // sorted, unique
    std::string m_region;                        // selection expression, for information
    std::string m_molecules;                     // molecule selection mode used (any, all, none)
  };

  using ParticleGroups = std::map< std::string , ParticleGroup >;

  // device-side membership test (binary search in the sorted id list)
  struct ParticleGroupView
  {
    const uint64_t * __restrict__ m_ids = nullptr;
    size_t m_size = 0;

    ONIKA_HOST_DEVICE_FUNC inline bool contains( uint64_t id ) const
    {
      size_t lo = 0, hi = m_size;
      while( lo < hi )
      {
        const size_t mid = lo + ( hi - lo ) / 2;
        if( m_ids[mid] < id ) lo = mid + 1;
        else hi = mid;
      }
      return lo < m_size && m_ids[lo] == id;
    }
  };

  inline ParticleGroupView make_particle_group_view( const ParticleGroup& g )
  {
    return ParticleGroupView{ g.m_ids.data() , g.m_ids.size() };
  }

}

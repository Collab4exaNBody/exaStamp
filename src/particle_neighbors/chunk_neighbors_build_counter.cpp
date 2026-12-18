/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements.  See the NOTICE file
distributed with this work for additional information
regarding copyright ownership.  The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License.  You may obtain a copy of the License at

  http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied.  See the License for the
specific language governing permissions and limitations
under the License.
*/

/*
 * chunk_neighbors_build_counter : counts neighbor list builds, so that kernels caching data derived from the
 * lists (ELL lists, include/exaStamp/ell_neighbors.h) know when to refresh it. Placed right after
 * chunk_neighbors_impl in update_particle_neighbors (data/config/config_move_particles.msp).
 * exaNBody v2.2.0 has no GridChunkNeighbors::m_build_id: remove once exaNBody has it.
 */

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <cstdint>

namespace exaStamp
{
  using namespace onika::scg;

  struct ChunkNeighborsBuildCounter : public OperatorNode
  {
    ADD_SLOT( uint64_t , chunk_neighbors_build_id , INPUT_OUTPUT , uint64_t(0) , DocString{"incremented each time the neighbor lists are rebuilt"} );

    inline std::string documentation() const override final
    {
      return "Increments chunk_neighbors_build_id: place it right after the neighbor list builder. Kernels that cache data derived from the lists (ELL pair kernels) rebuild it when the value changes.";
    }

    inline void execute () override final
    {
      ++ (*chunk_neighbors_build_id);
      ldbg << "chunk_neighbors_build_id = " << *chunk_neighbors_build_id << std::endl;
    }
  };

  ONIKA_AUTORUN_INIT(chunk_neighbors_build_counter)
  {
    OperatorNodeFactory::instance()->register_factory( "chunk_neighbors_build_counter", make_simple_operator< ChunkNeighborsBuildCounter > );
  }

}

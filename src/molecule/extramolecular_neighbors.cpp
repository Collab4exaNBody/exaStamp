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



#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/amr/amr_grid.h>
#include <exanb/core/grid.h>
#include <exanb/core/parallel_grid_algorithm.h>
#include <exanb/core/particle_id_codec.h>
#include <exanb/amr/amr_grid_algorithm.h>
#include <exanb/core/particle_type_pair.h>

#include <onika/cuda/cuda_context.h>
#include <onika/memory/allocator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>

#include <exanb/particle_neighbors/chunk_neighbors_config.h>
#include <exanb/particle_neighbors/chunk_neighbors_scratch.h>
#include <exanb/particle_neighbors/chunk_neighbors_host_write_accessor.h>

#include <exanb/core/domain.h>
#include <exanb/core/xform.h>

#include <exanb/particle_neighbors/chunk_neighbors_execute.h>
#include <exaStamp/molecule/molecule_species.h>
#include <exaStamp/molecule/molecule_compute_param.h>
#include <exaStamp/molecule/extramolecular_neighbor_filter.h>

namespace exaStamp
{
  using namespace exanb;

  template<typename GridT >
  class ExtraMolecularNeighbors : public OperatorNode
  {
    ADD_SLOT( GridT               , grid            , INPUT );
    ADD_SLOT( AmrGrid             , amr             , INPUT );
    ADD_SLOT( AmrSubCellPairCache , amr_grid_pairs  , INPUT );
    ADD_SLOT( Domain              , domain          , INPUT );
    ADD_SLOT( double              , nbh_dist_lab    , INPUT , DocString{"Neighbor distance"} );
    ADD_SLOT( GridChunkNeighbors  , chunk_neighbors , INPUT_OUTPUT , DocString{"Neighbor lists, without intramolecular pairs"} );

    ADD_SLOT( ChemicalPairPotMap , chemical_pair_pot_map , INPUT , DocString{"Intramolecular pairs (atom ids) and their shortest path : 0 bond, 1 bend, 2 torsion"} );

    ADD_SLOT( ChunkNeighborsConfig, config , INPUT_OUTPUT, ChunkNeighborsConfig{} , DocString{"Neighbor list configuration"} );
    ADD_SLOT( ChunkNeighborsScratchStorage, chunk_neighbors_scratch, PRIVATE );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Builds the neighbor lists without intramolecular pairs (chemical_pair_pot_map, from intramolecular_pair_list). These pairs
are computed by intramolecular_pair_force.
)EOF";
    }

    inline void execute () override final
    {
      static const ChemicalPairPotMap empty_pair_pot_map = {};

      const bool gpu_enabled = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      
      LinearXForm xform_filter = {domain->xform()};
      static constexpr std::false_type no_zorder = {};
      
      ldbg << "build extramolecular neighbors using id field" << std::endl;
      auto cells = grid->cells_accessor();
      auto field_id = grid->field_const_accessor( field::id );
      auto field_idmol = grid->field_const_accessor( field::idmol );
      ExtraMolecularNeighborFilter< decltype(cells) , decltype(field_id) , decltype(field_idmol) > nbh_filter = { cells , chemical_pair_pot_map.has_value() ? (*chemical_pair_pot_map) : empty_pair_pot_map , field_id , field_idmol };
      chunk_neighbors_execute(ldbg,*chunk_neighbors,*grid,*amr,*amr_grid_pairs,*config,*chunk_neighbors_scratch,*nbh_dist_lab, xform_filter, gpu_enabled, no_zorder, nbh_filter );
    }

  };

  // === register factories ===  
  ONIKA_AUTORUN_INIT(extramolecular_neighbors)
  {
   OperatorNodeFactory::instance()->register_factory("extramolecular_neighbors", make_grid_variant_operator< ExtraMolecularNeighbors > );
  }

}


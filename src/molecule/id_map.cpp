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

//#include <chrono>
#include <memory>

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/grid.h>
#include <exanb/core/parallel_grid_algorithm.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/particle_id_codec.h>
#include <exaStamp/molecule/id_map.h>

namespace exaStamp
{

  template<typename GridT
    , class = AssertGridHasFields< GridT, field::_id, field::_type >
    >
  struct IdMapNode : public OperatorNode
  {
    ADD_SLOT( GridT , grid   , INPUT);
    ADD_SLOT( IdMap , id_map , INPUT_OUTPUT , DocString{"Owned atom ids to grid locations"} );
    ADD_SLOT( IdMapGhosts , id_map_ghosts , INPUT_OUTPUT , DocString{"Ghost atom ids to grid locations"} );

    inline std::string documentation() const override final
    {
      return R"EOF(
Builds the maps from atom ids to their location in the grid (cell and index), for owned atoms (id_map) and ghost atoms
(id_map_ghosts). Used to locate the atoms of bonds, angles, torsions, impropers and intramolecular pairs.
)EOF";
    }

    inline void execute ()  override final
    {
      auto cells = grid->cells();
      const size_t n_cells = grid->number_of_cells();

      size_t n_owned=0, n_ghosts=0;
      for(size_t cell_i=0;cell_i<n_cells;cell_i++)
      {
        if( grid->is_ghost_cell(cell_i) ) n_ghosts += cells[cell_i].size();
        else                              n_owned  += cells[cell_i].size();
      }
      id_map->reset( n_owned );
      id_map_ghosts->reset( n_ghosts );

#     pragma omp parallel for schedule(dynamic)
      for(size_t cell_i=0;cell_i<n_cells;cell_i++)
      {
        const uint64_t* __restrict__ ids   = cells[cell_i][field::id];
        const uint8_t*  __restrict__ types = cells[cell_i][field::type];
        const size_t n = cells[cell_i].size();
        auto & map = grid->is_ghost_cell(cell_i) ? *id_map_ghosts : *id_map;
        for(size_t p_i=0;p_i<n;p_i++) map.insert( ids[p_i] , encode_cell_particle(cell_i, p_i, types[p_i]) );
      }

      ldbg << "molecule id_map @"<<id_map.get_pointer() <<" size = "<< id_map->size() << std::endl;
      ldbg << "molecule id_map_ghosts @"<<id_map_ghosts.get_pointer() <<" size = "<< id_map_ghosts->size() << std::endl;
    }

  };

  template<class GridT> using IdMapNodeTmpl = IdMapNode<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(id_map)
  {
   OperatorNodeFactory::instance()->register_factory( "id_map", make_grid_variant_operator<IdMapNodeTmpl> );
  }

}

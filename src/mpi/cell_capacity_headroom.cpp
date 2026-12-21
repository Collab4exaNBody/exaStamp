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
 * cell_capacity_headroom : give inner cells whose storage is (nearly) full some spare capacity, so that a particle count
 * fluctuating around its value does not reallocate the cell at every rebuild.
 *
 * onika's ChunkLogAllocationStrategy (onika/memory/alloc_strategy.h) doubles a cell's capacity when it grows past it and
 * shrinks it to the exact size when the count drops to half the capacity or less. A cell whose capacity equals its
 * particle count therefore goes n -> 2n when it gains one particle and back to n when it returns to n: in a uniform
 * system whose cells all start full (e.g. a cell holding exactly 4x4x4 FCC unit cells: 256 atoms, capacity 256) most
 * cells reallocate at every rebuild. Hot LJ, 1M atoms, 16^3 cells: 1574 managed alloc+free per rebuild vs 61 with 19^3
 * cells, move_particles 47 -> 269 ms per rebuild on MI250X, plus GPU first-touch faults on the fresh pages (SubCellBBox
 * 7 -> 110 ms, ghost pack 7 -> 54 ms per rebuild).
 *
 * After migrate_cell_particles* (cells hold their new particles), every inner cell with less than min_spare * n free
 * slots is reallocated once to ceil( n * (1 + headroom) ) slots: n then sits away from both thresholds. Cells shrunk
 * later by the halving rule are tight again and get the same treatment at the next rebuild. Ghost cells are left to
 * park_ghost_cells / restore_ghost_cells (sized there at n * 1.25). Particle data and order are unchanged.
 * Remove once onika's allocation strategy has hysteresis on shrink.
 */

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>

#include <cmath>
#include <utility>

namespace exaStamp
{
  using namespace exanb;

  template<class GridT>
  class CellCapacityHeadroom : public OperatorNode
  {
    using CellParticles = typename GridT::CellParticles;

    ADD_SLOT( GridT  , grid      , INPUT_OUTPUT );
    ADD_SLOT( double , headroom  , INPUT , 0.25 , DocString{"spare capacity given to a cell, relative to its particle count"} );
    ADD_SLOT( double , min_spare , INPUT , 0.10 , DocString{"cells with less spare capacity than this (relative) are resized"} );

    size_t m_calls = 0, m_resized = 0;

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(Gives nearly full inner cells spare capacity (headroom), so that particle counts fluctuating around
their value do not reallocate cell storage at every rebuild (onika ChunkLog strategy: x2 on grow, exact size on shrink).)EOF";
    }

    inline void execute() override final
    {
      GridT& g = *grid;
      const size_t n_cells = g.number_of_cells();
      const IJK dims = g.dimension();
      const ssize_t gl = g.ghost_layers();
      auto cells = g.cells();
      const auto & alloc = g.cell_allocator();
      const double hr = std::max( 0.0 , *headroom );
      const double ms = std::max( 0.0 , *min_spare );
      size_t resized = 0;

#     pragma omp parallel for schedule(dynamic,16) reduction(+:resized)
      for( size_t i = 0 ; i < n_cells ; i++ )
      {
        const IJK loc = grid_index_to_ijk( dims, i );
        if( inside_grid_shell( dims, 0, gl, loc ) ) continue;   // ghost cell
        CellParticles & cell = cells[i];
        const size_t n = cell.size();
        if( n == 0 || cell.capacity() - n >= static_cast<size_t>( std::ceil( n * ms ) ) ) continue;
        const size_t target = static_cast<size_t>( std::ceil( n * ( 1.0 + hr ) ) );
        if( target <= cell.capacity() ) continue;
        CellParticles tmp;
        tmp.resize( target , alloc );                     // from empty: capacity = target (rounded to the chunk size)
        for( size_t j = 0 ; j < n ; j++ ) tmp.set_tuple( j , cell[j] );
        tmp.resize( n , alloc );                          // n > capacity / 2: size only, no reallocation
        cell.clear( alloc );
        cell = std::move( tmp );
        ++ resized;
      }

      ++ m_calls; m_resized += resized;
      ldbg << "cell_capacity_headroom: " << resized << " cells resized (total " << m_resized << " in " << m_calls << " calls)" << std::endl;
    }
  };

  ONIKA_AUTORUN_INIT(cell_capacity_headroom)
  {
    OperatorNodeFactory::instance()->register_factory( "cell_capacity_headroom", make_grid_variant_operator< CellCapacityHeadroom > );
  }

}

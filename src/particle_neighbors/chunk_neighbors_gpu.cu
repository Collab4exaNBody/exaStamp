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

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/neighbor_filter_func.h>
#include <exaStamp/particle_neighbors/chunk_neighbors_gpu.h>

namespace exaStamp
{
  using namespace exanb;

  template<typename GridT>
  struct ChunkNeighborsGpu : public OperatorNode
  {
    using CellT = typename GridT::CellParticles;

    ADD_SLOT( GridT               , grid            , INPUT );
    ADD_SLOT( AmrGrid             , amr             , INPUT );
    ADD_SLOT( AmrSubCellPairCache , amr_grid_pairs  , INPUT );
    ADD_SLOT( Domain              , domain          , INPUT );
    ADD_SLOT( double              , nbh_dist_lab    , INPUT );
    ADD_SLOT( GridChunkNeighbors  , chunk_neighbors , INPUT_OUTPUT );
    ADD_SLOT( ChunkNeighborsConfig, config          , INPUT_OUTPUT, ChunkNeighborsConfig{} );
    ADD_SLOT( bool                , verify          , INPUT , false , DocString{"also build the list with the CPU builder and compare streams word for word (slow, for validation)"} );
    ADD_SLOT( bool                , subcell_pruning , INPUT , true  , DocString{"skip AMR sub-cells whose particle bounding box is out of range (same lists, fewer distance tests)"} );
    ADD_SLOT( bool                , statistics      , INPUT , false , DocString{"print the mean number of distance and box tests per particle (debug output)"} );
    ADD_SLOT( ChunkNeighborsScratchStorage, chunk_neighbors_scratch, PRIVATE );

    ChunkNeighborsGpuBuilder<CellT> m_builder;

    inline std::string documentation() const override final
    {
      return R"EOF(
Builds the chunk neighbor lists on the GPU. Produces the same lists as chunk_neighbors
(chunk size 1, non random-access mode) and falls back to OpenMP when no GPU is available.
Select it with 'chunk_neighbors_impl: chunk_neighbors_gpu'; its config block is read from
'chunk_neighbors_gpu', not from 'chunk_neighbors'.
)EOF";
    }

    inline void execute () override final
    {
      ChunkNeighborsGpuOptions opt = {};
      opt.subcell_pruning = *subcell_pruning;
      opt.statistics = *statistics;
      const bool gpu_enabled = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      auto exec_ctx = [this](const char* tag) { return parallel_execution_context(tag); };
      const double gpu_ms = m_builder.build( ldbg, *chunk_neighbors, *grid, *amr, *amr_grid_pairs, *domain, *config, *nbh_dist_lab, gpu_enabled, opt, exec_ctx );

      if( *verify )
      {
        using clk = std::chrono::high_resolution_clock;
        GridChunkNeighbors ref;
        const auto t0 = clk::now();
        LinearXForm xform = { domain->xform() };
        NeighborFilterHalfSymGhost<GridT> nbh_filter = { *grid , config->half_symmetric , config->skip_ghosts };
        chunk_neighbors_execute( ldbg, ref, *grid, *amr, *amr_grid_pairs, *config, *chunk_neighbors_scratch, *nbh_dist_lab, xform, gpu_enabled, std::false_type{}, nbh_filter );
        const double cpu_ms = std::chrono::duration<double,std::milli>(clk::now()-t0).count();
        chunk_neighbors_compare( "chunk_neighbors_gpu", *grid, *chunk_neighbors, ref, gpu_ms, cpu_ms );
      }
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(chunk_neighbors_gpu)
  {
    OperatorNodeFactory::instance()->register_factory( "chunk_neighbors_gpu", make_grid_variant_operator< ChunkNeighborsGpu > );
  }

}

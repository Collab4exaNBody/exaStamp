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
#include <exaStamp/particle_neighbors/chunk_neighbors_gpu.h>
#include <exaStamp/molecule/molecule_compute_param.h>
#include <exaStamp/molecule/extramolecular_neighbor_filter.h>

namespace exaStamp
{
  using namespace exanb;

  // CPU reference of the verify mode : extramolecular filter plus the half-symmetric and ghost tests,
  // which the GPU builder applies and ExtraMolecularNeighborFilter does not
  template<class GridT, class MolFilterT>
  struct ExtraMolecularHalfSymGhostFilter
  {
    const GridT& m_grid;
    const MolFilterT& m_mol_filter;
    bool m_half_symmetric = false;
    bool m_skip_ghost = false;
    inline bool operator () (double d2, double rcut2, size_t cell_a, size_t p_a, size_t cell_b, size_t p_b) const
    {
      if( m_half_symmetric ) { if( cell_a<cell_b || ( cell_a==cell_b && p_a<p_b ) ) return false; }
      if( m_skip_ghost     ) { if( m_grid.is_ghost_cell(cell_b) ) return false; }
      return m_mol_filter(d2,rcut2,cell_a,p_a,cell_b,p_b);
    }
  };

  template< class GridT , class = AssertGridHasFields< GridT, field::_id, field::_idmol > >
  struct ExtraMolecularNeighborsGpu : public OperatorNode
  {
    using CellT = typename GridT::CellParticles;

    ADD_SLOT( GridT               , grid            , INPUT );
    ADD_SLOT( AmrGrid             , amr             , INPUT );
    ADD_SLOT( AmrSubCellPairCache , amr_grid_pairs  , INPUT );
    ADD_SLOT( Domain              , domain          , INPUT );
    ADD_SLOT( double              , nbh_dist_lab    , INPUT , DocString{"Neighbor distance"} );
    ADD_SLOT( GridChunkNeighbors  , chunk_neighbors , INPUT_OUTPUT , DocString{"Neighbor lists, without intramolecular pairs"} );
    ADD_SLOT( ChemicalPairPotMap  , chemical_pair_pot_map , INPUT , DocString{"Intramolecular pairs (atom ids), excluded from the lists"} );
    ADD_SLOT( ChunkNeighborsConfig, config          , INPUT_OUTPUT, ChunkNeighborsConfig{} , DocString{"Neighbor list configuration"} );
    ADD_SLOT( bool                , verify          , INPUT , false , DocString{"also build the list with the CPU builder (extramolecular_neighbors filter) and compare streams word for word (slow, for validation)"} );
    ADD_SLOT( bool                , subcell_pruning , INPUT , true  , DocString{"skip AMR sub-cells whose particle bounding box is out of range (same lists, fewer distance tests)"} );
    ADD_SLOT( bool                , statistics      , INPUT , false , DocString{"print the mean number of distance and box tests per particle (debug output)"} );
    ADD_SLOT( ChunkNeighborsScratchStorage, chunk_neighbors_scratch, PRIVATE );

    ChunkNeighborsGpuBuilder<CellT> m_builder;
    IntramolecularExclusionTable m_exclusions;

    inline std::string documentation() const override final
    {
      return R"EOF(
Builds the neighbor lists without intramolecular pairs on the GPU : same lists as extramolecular_neighbors
(chunk size 1, non random-access mode), falls back to OpenMP when no GPU is available.
Intramolecular pairs (chemical_pair_pot_map, from intramolecular_pair_list) are copied to a sorted device array
and looked up for pairs of atoms of the same molecule. Unlike extramolecular_neighbors, half_symmetric and
skip_ghosts are applied. Select it with 'chunk_neighbors_impl: extramolecular_neighbors_gpu'.
)EOF";
    }

    inline void execute () override final
    {
      static const ChemicalPairPotMap empty_pair_pot_map = {};
      const ChemicalPairPotMap & pair_map = chemical_pair_pot_map.has_value() ? (*chemical_pair_pot_map) : empty_pair_pot_map;

      using clk = std::chrono::high_resolution_clock;
      const auto t0 = clk::now();
      m_exclusions.build( pair_map );
      const double table_ms = std::chrono::duration<double,std::milli>(clk::now()-t0).count();

      ExtraMolecularGpuFilter<CellT> filter = { grid->cells() , m_exclusions.m_pairs.data() , m_exclusions.size() };
      ChunkNeighborsGpuOptions opt = {};
      opt.subcell_pruning = *subcell_pruning;
      opt.statistics = *statistics;
      opt.strict_cutoff = true; // d2 < rcut2, as extramolecular_neighbors
      const bool gpu_enabled = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      auto exec_ctx = [this](const char* tag) { return parallel_execution_context(tag); };
      const double gpu_ms = table_ms + m_builder.build( ldbg, *chunk_neighbors, *grid, *amr, *amr_grid_pairs, *domain, *config, *nbh_dist_lab, gpu_enabled, opt, exec_ctx, filter );
      ldbg << "extramolecular_neighbors_gpu: excluded pairs="<<m_exclusions.size()<<", table="<<table_ms<<" ms"<<std::endl;

      if( *verify )
      {
        GridChunkNeighbors ref;
        const auto t1 = clk::now();
        LinearXForm xform = { domain->xform() };
        auto cells = grid->cells_accessor();
        auto field_id = grid->field_const_accessor( field::id );
        auto field_idmol = grid->field_const_accessor( field::idmol );
        using MolFilterT = ExtraMolecularNeighborFilter< decltype(cells) , decltype(field_id) , decltype(field_idmol) >;
        MolFilterT mol_filter = { cells , pair_map , field_id , field_idmol };
        ExtraMolecularHalfSymGhostFilter<GridT,MolFilterT> nbh_filter = { *grid , mol_filter , config->half_symmetric , config->skip_ghosts };
        chunk_neighbors_execute( ldbg, ref, *grid, *amr, *amr_grid_pairs, *config, *chunk_neighbors_scratch, *nbh_dist_lab, xform, gpu_enabled, std::false_type{}, nbh_filter );
        const double cpu_ms = std::chrono::duration<double,std::milli>(clk::now()-t1).count();
        chunk_neighbors_compare( "extramolecular_neighbors_gpu", *grid, *chunk_neighbors, ref, gpu_ms, cpu_ms );
      }
    }
  };

  template<class GridT> using ExtraMolecularNeighborsGpuTmpl = ExtraMolecularNeighborsGpu<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(extramolecular_neighbors_gpu)
  {
    OperatorNodeFactory::instance()->register_factory( "extramolecular_neighbors_gpu", make_grid_variant_operator< ExtraMolecularNeighborsGpuTmpl > );
  }

}

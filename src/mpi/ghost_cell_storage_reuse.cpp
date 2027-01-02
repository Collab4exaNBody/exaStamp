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
 * park_ghost_cells / restore_ghost_cells : keep the storage of ghost cells across neighbor list rebuilds.
 *
 * At every rebuild, exaNBody v2.2.0's migrate_cell_particles frees every ghost cell (cell.clear) and the ghost update
 * (ghost_update_all) allocates them again. On GPU runs each of these ~2400 arrays is a managed allocation: on MI250X a
 * free after GPU use costs ~60 us, and the fresh pages cost ~20 us each to the first GPU kernel that touches them
 * (Benchmarking/alloc_bench), i.e. ~0.5 s per rebuild at 1M atoms (migrate 218 ms + ghost_update_all 366 ms).
 *
 *  - park_ghost_cells, first operator of parallel_update_particles (before migrate_cell_particles): moves the storage of
 *    every ghost cell into a cache. Ghost cells are then really empty, as migrate_cell_particles expects (its clear() of
 *    an empty cell does nothing); nothing in between reads them (move_particles only visits inner cells).
 *  - restore_ghost_cells, between ghost_comm_scheme* and ghost_update_all_impl: for every ghost cell the new
 *    communication scheme receives, moves in the parked storage whose capacity fits the received particle count best
 *    (any parked cell's, so neither a grow nor a shrink reallocates) and resizes it to that count, so the
 *    ghost update's own resize is a no-op and its unpack (on the GPU with gpu_buffer_pack) writes pages already on the
 *    GPU. Parked storage that no receive uses is freed, so no stale ghost particle survives.
 * The matching is by capacity only, so it also works when the grid dimension, offset or ghost layers changed in
 * between (load balancing): parked storage is a plain list, received cell indices refer to the new grid.
 *
 * Release builds only: in a Debug exaNBody, UnpackGhostFunctor::resize_received_cells asserts that received cells are
 * empty before resizing them, which restored cells are not.
 * Remove once exaNBody keeps ghost cell storage itself.
 */

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_algorithm.h>
#include <exanb/mpi/ghosts_comm_scheme.h>

#include <map>
#include <memory>
#include <vector>
#include <utility>
#include <type_traits>

namespace exaStamp
{
  using namespace exanb;

  template<class GridT>
  struct GhostCellStore
  {
    using CellParticles = typename GridT::CellParticles;
    using Allocator = std::remove_cv_t< std::remove_reference_t< decltype( std::declval<GridT&>().cell_allocator() ) > >;

    std::vector<CellParticles> m_parked;   // indexed by grid cell; empty entries for cells parked nothing
    std::vector<size_t> m_parked_cells;    // indices with a parked storage
    Allocator m_alloc = {};
    IJK m_dims = {0,0,0};
    IJK m_offset = {0,0,0};
    ssize_t m_gl = -1;
    // statistics (cumulated)
    size_t m_nb_parked = 0, m_nb_reused = 0, m_nb_freed = 0;

    inline void free_all()
    {
      for( size_t c : m_parked_cells ) { if( m_parked[c].capacity() > 0 ) { m_parked[c].clear( m_alloc ); ++ m_nb_freed; } }
      m_parked_cells.clear();
    }
    ~GhostCellStore() { free_all(); }
  };

  // slot value: shared by every instance of the two operators in the graph
  template<class GridT>
  struct GhostCellStorageCache
  {
    std::shared_ptr< GhostCellStore<GridT> > m_store;
    inline GhostCellStore<GridT> & store() { if( m_store == nullptr ) m_store = std::make_shared< GhostCellStore<GridT> >(); return *m_store; }
  };

  template<class GridT>
  struct ParkGhostCells : public OperatorNode
  {
    ADD_SLOT( GridT , grid , INPUT_OUTPUT );
    ADD_SLOT( GhostCellStorageCache<GridT> , ghost_cell_storage , INPUT_OUTPUT , GhostCellStorageCache<GridT>{} , DocString{"parked ghost cell storage, for restore_ghost_cells"} );

    inline std::string documentation() const override final
    {
      return "Moves the storage of ghost cells into a cache before migrate_cell_particles, which would free it. restore_ghost_cells gives it back to the cells the next ghost update receives.";
    }

    inline void execute () override final
    {
      auto & st = ghost_cell_storage->store();
      st.free_all();   // leftovers of a previous park that no restore consumed
      const IJK dims = grid->dimension();
      const ssize_t gl = grid->ghost_layers();
      const size_t n_cells = grid->number_of_cells();
      auto * cells = grid->cells();
      if( st.m_parked.size() != n_cells ) { st.m_parked.clear(); st.m_parked.resize( n_cells ); }   // all entries are empty here
      st.m_alloc = grid->cell_allocator();
      st.m_dims = dims; st.m_offset = grid->offset(); st.m_gl = gl;
      size_t n = 0;
      if( gl > 0 )
      {
        GRID_FOR_BEGIN( dims , i , loc )
        {
          if( inside_grid_shell( dims , 0 , gl , loc ) && cells[i].capacity() > 0 )
          {
            st.m_parked[i] = std::move( cells[i] );   // cells[i] is now empty, without storage
            st.m_parked_cells.push_back( i );
            ++ n;
          }
        }
        GRID_FOR_END
      }
      st.m_nb_parked += n;
      ldbg << "park_ghost_cells: parked "<<n<<" ghost cells (total parked="<<st.m_nb_parked<<" reused="<<st.m_nb_reused<<" freed="<<st.m_nb_freed<<")"<<std::endl;
    }
  };

  template<class GridT>
  struct RestoreGhostCells : public OperatorNode
  {
    ADD_SLOT( GridT , grid , INPUT_OUTPUT );
    ADD_SLOT( GhostCommunicationScheme , ghost_comm_scheme , INPUT , REQUIRED );
    ADD_SLOT( GhostCellStorageCache<GridT> , ghost_cell_storage , INPUT_OUTPUT , GhostCellStorageCache<GridT>{} , DocString{"parked ghost cell storage, from park_ghost_cells"} );

    inline std::string documentation() const override final
    {
      return "Gives the storage parked by park_ghost_cells back to the ghost cells the communication scheme receives, sized to the received particle count. Frees the rest.";
    }

    inline void execute () override final
    {
      auto & st = ghost_cell_storage->store();
      if( st.m_parked_cells.empty() ) return;
      const bool same_grid = ( grid->dimension() == st.m_dims ) && ( grid->offset() == st.m_offset ) && ( ssize_t(grid->ghost_layers()) == st.m_gl )
                          && ( st.m_parked.size() == grid->number_of_cells() );
      size_t reused = 0, fresh = 0;
      {
        const size_t n_cells = grid->number_of_cells();
        auto * cells = grid->cells();
        const auto & alloc = grid->cell_allocator();
        // Parked storage is not given back to its own cell but to the received cell it fits best: ghost contents are
        // overwritten by the unpack, only the capacity matters. onika's default strategy (ChunkLogAllocationStrategy)
        // reallocates when a cell grows past its capacity and also when it shrinks to half of it or less, so a ghost
        // cell whose received count oscillates around a power of two was reallocated at almost every rebuild.
        // A storage of capacity C is kept for n particles when onika's strategy leaves C unchanged: C/2 < n <= C, or C is
        // already the smallest storage that holds n (one chunk for small cells).
        using AllocStrategy = typename GridT::CellParticles::AllocStrategy;
        const auto fits = []( size_t n , size_t capacity , size_t chunk ) { return n <= capacity && AllocStrategy::update_capacity( n , capacity , chunk ) == capacity; };
        std::multimap<size_t,size_t> by_capacity;   // capacity -> parked cell index
        for( size_t c : st.m_parked_cells ) { if( st.m_parked[c].capacity() > 0 ) by_capacity.emplace( st.m_parked[c].capacity() , c ); }
        for( const auto & partner : ghost_comm_scheme->m_partner )
        {
          for( const auto r : partner.m_receives )
          {
            const auto info = ghost_cell_receive_info( r );
            const size_t c = info.m_cell_i;
            const size_t n = info.m_n_particles;
            if( n == 0 || c >= n_cells || ! cells[c].empty() || cells[c].capacity() != 0 ) continue;
            auto it = by_capacity.lower_bound( n );   // smallest parked capacity >= n
            if( it != by_capacity.end() && fits( n , it->first , cells[c].chunksize() ) )
            {
              cells[c] = std::move( st.m_parked[ it->second ] );
              by_capacity.erase( it );
              cells[c].resize( n , alloc );   // no reallocation
              ++ reused;
            }
            else
            {
              // no fitting storage: allocate once with 25% headroom, unless chunk rounding would then put n at half the
              // capacity or below (small cells), where the second resize would shrink it again
              const size_t cs = cells[c].chunksize();
              const size_t cap = ( ( n + n/4 + cs - 1 ) / cs ) * cs;
              if( n > cap / 2 ) cells[c].resize( n + n/4 , alloc );
              cells[c].resize( n , alloc );
              ++ fresh;
            }
          }
        }
      }
      st.m_nb_reused += reused;
      const size_t parked = st.m_parked_cells.size();
      st.free_all();   // parked storage no receive used (or all of it if the grid changed)
      ldbg << "restore_ghost_cells: reused "<<reused<<" of "<<parked<<" parked ghost cells, "<<fresh<<" allocated"<< ( same_grid ? "" : " (grid changed)" )
           <<" (total parked="<<st.m_nb_parked<<" reused="<<st.m_nb_reused<<" freed="<<st.m_nb_freed<<")"<<std::endl;
    }
  };

  template<class GridT> using ParkGhostCellsTmpl = ParkGhostCells<GridT>;
  template<class GridT> using RestoreGhostCellsTmpl = RestoreGhostCells<GridT>;

  ONIKA_AUTORUN_INIT(ghost_cell_storage_reuse)
  {
    OperatorNodeFactory::instance()->register_factory( "park_ghost_cells" , make_grid_variant_operator< ParkGhostCellsTmpl > );
    OperatorNodeFactory::instance()->register_factory( "restore_ghost_cells" , make_grid_variant_operator< RestoreGhostCellsTmpl > );
  }

}

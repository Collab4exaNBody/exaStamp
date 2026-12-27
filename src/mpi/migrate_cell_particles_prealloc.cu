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
#include <onika/log.h>
#include <onika/math/basic_types_stream.h>
#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/grid_cell_particles/grid_cell_values.h>

#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/block_parallel_for.h>
#include <onika/cuda/cuda_context.h>
#include <exaStamp/gpu_cells_check.h>

#include <mpi.h>
#include <vector>
#include <cstring>

#include <exaStamp/mpi/migrate_cell_particles_prealloc.h>
#include <exanb/grid_cell_particles/cell_particle_update_functor.h>

/*
 * migrate_cell_particles_prealloc : exaNBody v2.2.0 operator migrate_cell_particles (src/mpi/migrate_cell_particles.cpp)
 * on top of MigrateCellParticlesPreallocImpl, which keeps cell storage across a load balancing change (see
 * include/exaStamp/mpi/migrate_cell_particles_prealloc.h). Same slots and defaults.
 *
 * gpu_insert (default false): when the grid does not change, the particles received from the other processes are written to
 * their cells by a GPU kernel. The host only computes their cell and slot. On a discrete GPU with managed memory, writing
 * them on the host brings back the pages of the cells near the faces of the grid.
 * Selected in data/config/config_move_particles.msp and config_molecule.msp (parallel_update_particles).
 * Remove once exaNBody has the change.
 */
namespace exaStamp
{
  using namespace exanb;

  // writes particle i in slot m_slot[i] of cell m_cell[i]
  template<class CellT, class TupleT>
  struct InsertParticlesFunctor
  {
    static inline constexpr uint32_t PER_BLOCK = 1024;
    CellT * m_cells = nullptr;
    const uint32_t * m_cell = nullptr;
    const uint32_t * m_slot = nullptr;
    const TupleT * m_particles = nullptr;
    uint64_t m_n = 0;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t b ) const
    {
      const uint64_t begin = b * PER_BLOCK, end = ( m_n - begin < PER_BLOCK ) ? m_n : begin + PER_BLOCK;
      for(uint64_t i=begin+ONIKA_CU_THREAD_IDX;i<end;i+=ONIKA_CU_BLOCK_SIZE) m_cells[ m_cell[i] ].set_tuple( m_slot[i] , m_particles[i] );
    }
  };
}

namespace onika
{
  namespace parallel
  {
    template<class CellT, class TupleT> struct BlockParallelForFunctorTraits< exaStamp::InsertParticlesFunctor<CellT,TupleT> > { static inline constexpr bool CudaCompatible = true; };
  }
}

namespace exaStamp
{
  using namespace exanb;

  // operator interface
  template<class GridT, class CellValueMergeOperatorT=UpdateValueAdd >
  class MigrateCellParticlesPrealloc : public OperatorNode
  {
    using CellParticles = typename GridT::CellParticles;
    using ParticleTuple = typename CellParticles::TupleValueType; // decltype( GridT().cells()[0][0] );
    using ParticleBuffer = std::vector<ParticleTuple>;
    //using BufListIt = typename std::list<ParticleBuffer>::iterator;
    //using GridCellValueType = typename GridCellValues::GridCellValueType;
    using MergeOp = CellValueMergeOperatorT;

    // -----------------------------------------------
    // Operator slots
    // -----------------------------------------------
    ADD_SLOT( MPI_Comm  , mpi        , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( long      , mpi_tag    , INPUT , 0 );
    //ADD_SLOT( MergeOp   , merge_func , INPUT, MergeOp{} );

    ADD_SLOT( GridBlock , lb_block   , INPUT , REQUIRED );
    ADD_SLOT( double    , ghost_dist , INPUT , REQUIRED );
    ADD_SLOT( Domain    , domain     , INPUT , REQUIRED );
    ADD_SLOT( GridT     , grid       , INPUT_OUTPUT);
    
    // optional particles "outside the box", not in the grid. (possibly due to move_particles operator)
    // it is in/out because elements of this array may be swapped (order changed), though it will contain the same element after operation
    ADD_SLOT( ParticleBuffer , otb_particles, INPUT_OUTPUT , DocString{"Particles outside of local processor's grid"} );

    // MPI buffer size for exchanges
    ADD_SLOT( long , buffer_size, INPUT , 100000 , DocString{"Performance tuning parameter. Size of send/receive buffers in number of particles"} );
    
    // threshold, in number of particles, above which a task is generated to copy cell content to send buffer
    ADD_SLOT( long , copy_task_threshold, INPUT , 256 , DocString{"Performance tuning parameter. Number of particles in a cell above which an asynchronous OpenMP task is created to pack particles to send buffer"} );

    // number of receive buffers per peer process. if negative, interpreted as -N * mpi_processes
    ADD_SLOT( long , extra_receive_buffers, INPUT , -1 , DocString{"Performance tuning parameter. Number of extraneous receive buffers allocated allowing for asynchronous (OpenMP task) particle unpacking. A negative value n is interpereted as -n*NbMpiProcs"} );

    // optional : set to true to force complete destruction and creation of the grid even when lb_block hasn't changed
    ADD_SLOT( bool , force_lb_change, INPUT ,false , DocString{"Force particle packing/unpacking to and from send buffers even if a load balancing has not been triggered"} );
    
    // optional per cell set of scalar values
    ADD_SLOT( GridCellValues , grid_cell_values  , INPUT_OUTPUT , OPTIONAL , DocString{"Per grid cell scalar values to be migrated (optional)"} );

    ADD_SLOT( bool , gpu_insert , INPUT , false , DocString{"write the received particles to their cells with a GPU kernel (discrete GPUs)"} );

    ParticleBuffer m_late;
    onika::memory::CudaMMVector<ParticleTuple> m_late_particles;
    onika::memory::CudaMMVector<uint32_t> m_late_cell;
    onika::memory::CudaMMVector<uint32_t> m_late_slot;
    GpuCellsCheck m_cells_check;

    inline void insert_late_arrivals()
    {
      GridT& g = *grid;
      const size_t n = m_late.size();
      auto * cells = g.cells();
      m_late_particles.assign( m_late.begin() , m_late.end() );
      m_late_cell.resize( n );
      m_late_slot.resize( n );
#     pragma omp parallel for schedule(static)
      for(size_t i=0;i<n;i++)
      {
        const IJK loc = g.locate_cell( Vec3d{ m_late[i][field::rx] , m_late[i][field::ry] , m_late[i][field::rz] } );
        if( ! g.contains( loc ) || g.is_ghost_cell( loc ) ) fatal_error() << "migrate_cell_particles_prealloc: received particle outside of the local grid, cell " << loc << std::endl;
        m_late_cell[i] = g.cell_index( loc );
      }
      // sizes and storage on the host: only a cell that is reallocated has its particles read here
      std::vector<uint32_t> added( g.number_of_cells() , 0 );
      for(size_t i=0;i<n;i++) { const uint32_t c = m_late_cell[i]; m_late_slot[i] = cells[c].size() + ( added[c] ++ ); }
      for(size_t c=0;c<added.size();c++) if( added[c] > 0 ) cells[c].resize( cells[c].size() + added[c] , g.cell_allocator() );
      const bool on_gpu = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      bool use_kernel = true;
      m_cells_check.begin( added.size() );
      if( on_gpu ) for(size_t c=0;c<added.size() && use_kernel;c++) if( added[c] > 0 ) use_kernel = m_cells_check.addressable( cells , c , g.cell_allocator() );
      if( use_kernel )
      {
        using CellT = std::remove_reference_t< decltype( cells[0] ) >;
        using FuncT = InsertParticlesFunctor<CellT,ParticleTuple>;
        onika::parallel::block_parallel_for( ( n + FuncT::PER_BLOCK - 1 ) / FuncT::PER_BLOCK
          , FuncT{ cells , m_late_cell.data() , m_late_slot.data() , m_late_particles.data() , n }
          , parallel_execution_context("migrate_insert") );   // waits for completion
      }
      else
      {
        for(size_t i=0;i<n;i++) cells[ m_late_cell[i] ].set_tuple( m_late_slot[i] , m_late_particles[i] );
      }
      g.rebuild_particle_offsets();
      ldbg << "migrate_cell_particles_prealloc: " << n << " received particles written by the " << ( use_kernel ? "kernel" : "host" ) << std::endl;
      m_late.clear();
    }

  public:
    // -----------------------------------------------
    // -----------------------------------------------
    inline std::string documentation() const override final
    {
      return R"EOF(
migrate_cell_particles does 2 things :
1. it repartitions the data accross mpi processes, as described by lb_block.
2. it reserves space for ghost particles, but do not populate ghost cells with particles.
The ghost layer thickness (in number of cells) depends on ghost_dist.
inputs from different mpi process may have overlapping cells (but no duplicate particles).
the result grids (of every mpi processes) never have overlapping cells.
the ghost cells are always empty after this operator.
)EOF";
    }

    // -----------------------------------------------
    // -----------------------------------------------
    inline void execute () override final
    {
      /*
      const long cptask_threshold = *copy_task_threshold;
      const int comm_tag = *mpi_tag;
      MPI_Comm comm = *mpi;
      const MergeOp & merge_func = *(this->merge_func);
      GridBlock out_block = *lb_block;
      size_t comm_buffer_size = *buffer_size;
      const long extra_receive_buffers = *(this->extra_receive_buffers);
      bool force_lb_change = *(this->force_lb_change);
      ParticleBuffer& otb_particles = *(this->otb_particles);
      const Domain& domain = *(this->domain);
      GridT& grid = *(this->grid);
      const double max_nbh_dist = *ghost_dist;
      */
      
      GridCellValues * grid_cell_values_ptr = nullptr;
      if( grid_cell_values.has_value() ) grid_cell_values_ptr = & (*grid_cell_values) ;
      
      MigrateCellParticlesPreallocImpl<GridT,CellValueMergeOperatorT>::migrate_cell_particles(
          ldbg
        , *copy_task_threshold //cptask_threshold
        , *mpi_tag //comm_tag
        , *mpi //comm
        , MergeOp{}
        , *lb_block //out_block
        , *buffer_size //comm_buffer_size
        , *extra_receive_buffers
        , *force_lb_change
        , *otb_particles
        , *domain
        , *grid
        , *ghost_dist //max_nbh_dist
        , grid_cell_values_ptr
        , NullOptionalParticleDataMigrationHelper{}
        , *gpu_insert ? & m_late : nullptr
        );
      if( ! m_late.empty() ) insert_late_arrivals();
      
      if( ! otb_particles->empty() )
      {
        ldbg << otb_particles->size() << " particles left in otb_particles" << std::endl;
        otb_particles->clear();
      }
    }
    
  };


  // helper template to avoid bug in older g++ compilers
  template<class GridT> using MigrateCellParticlesPreallocTmpl = MigrateCellParticlesPrealloc<GridT>;

  // === register factory ===
  ONIKA_AUTORUN_INIT(migrate_cell_particles_prealloc)
  {
    OperatorNodeFactory::instance()->register_factory( "migrate_cell_particles_prealloc", make_grid_variant_operator<MigrateCellParticlesPreallocTmpl> );
  }

}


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
#include <exanb/core/grid.h>
#include <onika/math/basic_types.h>
#include <exanb/core/parallel_grid_algorithm.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/backup_r.h>
#include <exanb/core/domain.h>
#include <exanb/compute/compute_cell_particles.h>
#include <onika/cuda/stl_adaptors.h>

/*
 * backup_r_prealloc : copy of exaNBody v2.2.0 src/io/backup_r.cpp (operator backup_r) that keeps the per cell
 * backup arrays between calls. The original clears the outer vector, which frees every per cell array, then
 * allocates them again: with CUDA managed memory (CudaMMVector) that is one cudaMallocManaged + cudaFree per cell and
 * per rebuild (6859 on 1M LJ atoms, 19^3 cells). Here inner cells are resized (no allocation once capacity is
 * reached) and every other cell is emptied, so the backup holds exactly the same data as with backup_r.
 *
 * gpu_encode (default false): the encoding runs on the GPU (compute_cell_particles, inner cells only), like the
 * particle_displ_over kernel that reads it back, instead of the OpenMP loop. Bit-identical encoding. The per cell
 * sizing stays on the host (std::vector resize, which zero-fills the grown part on the host): on a laptop CUDA GPU
 * this is slower (rebuild +25 ms at 1M atoms, hot LJ), as that host write migrates the pages the kernel then writes.
 *
 * Selected in data/config/config_move_particles.msp and config_molecule.msp (parallel_update_particles). New
 * operator name and namespace exaStamp, as for ghost_comm_scheme_prealloc. Remove once exaNBody has the change.
 */

namespace exaStamp
{
  using namespace exanb;

  struct PositionBackupEncodeFunctor
  {
    PositionBackupData::CellPositionBackupVector * m_backup_data = nullptr;
    IJK m_dims = { 0, 0, 0 };
    IJK m_offset = { 0, 0, 0 };
    Vec3d m_origin = { 0.0 , 0.0 , 0.0 };
    double m_cell_size = 0.0;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t cell, unsigned int j, double rx, double ry, double rz ) const
    {
      const IJK loc = grid_index_to_ijk( m_dims , cell );
      const Vec3d cell_origin = m_origin + ( ( m_offset + loc ) * m_cell_size );   // = Grid::cell_position(loc)
      uint32_t * rb = onika::cuda::vector_data( m_backup_data[cell] );
      rb[j*3+0] = encode_double_u32( rx , cell_origin.x , m_cell_size );
      rb[j*3+1] = encode_double_u32( ry , cell_origin.y , m_cell_size );
      rb[j*3+2] = encode_double_u32( rz , cell_origin.z , m_cell_size );
    }
  };
}

namespace exanb
{
  template<> struct ComputeCellParticlesTraits<exaStamp::PositionBackupEncodeFunctor>
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };
}

namespace exaStamp
{
  template<typename GridT>
  struct PositionBackupPreallocNode : public OperatorNode
  {
    static constexpr FieldSet<field::_rx,field::_ry,field::_rz> encode_field_set {};

    ADD_SLOT( GridT        , grid     , INPUT );
    ADD_SLOT( Domain       , domain     , INPUT );
    ADD_SLOT( PositionBackupData , backup_r , INPUT_OUTPUT);
    ADD_SLOT( bool         , gpu_encode , INPUT , false , DocString{"encode positions on the GPU (when available) instead of the host"} );

    inline void execute ()  override final
    {
      const IJK dims = grid->dimension();
      auto cells = grid->cells();
      const double cell_size = domain->cell_size();
      const ssize_t gl = grid->ghost_layers();

      const size_t n_cells = grid->number_of_cells();
      ldbg<<"PositionBackupNode : dims="<<dims<< " , n_cells=" << n_cells<< std::endl;

      backup_r->m_xform = domain->xform();
      // keep per cell arrays (and their capacity) : no managed allocation once every cell has reached its size.
      // inner cells get 3 values per particle, the others (ghost layers) are empty, as after clear() + resize() in
      // exaNBody's backup_r
      backup_r->m_data.resize( n_cells );
#     pragma omp parallel for schedule(static)
      for(size_t i=0;i<n_cells;i++)
      {
        const IJK loc = grid_index_to_ijk( dims , i );
        const bool inner = loc.i>=gl && loc.j>=gl && loc.k>=gl && loc.i<dims.i-gl && loc.j<dims.j-gl && loc.k<dims.k-gl;
        if( inner ) backup_r->m_data[i].resize( cells[i].size() * 3 );
        else backup_r->m_data[i].clear();
      }

      if( *gpu_encode )
      {
        PositionBackupEncodeFunctor func = { backup_r->m_data.data() , dims , grid->offset() , grid->origin() , cell_size };
        compute_cell_particles( *grid , false , func , encode_field_set , parallel_execution_context() );
        return;
      }

#     pragma omp parallel
      {
        GRID_OMP_FOR_BEGIN( dims-2*gl, _, loc_no_gl )
        {
          const IJK loc = loc_no_gl + gl;
          const size_t i = grid_ijk_to_index( dims , loc );
          const size_t n_particles = cells[i].size();
          const Vec3d cell_origin = grid->cell_position( loc );
          uint32_t* rb = backup_r->m_data[i].data();
          const auto* __restrict__ rx = cells[i][field::rx];
          const auto* __restrict__ ry = cells[i][field::ry];
          const auto* __restrict__ rz = cells[i][field::rz];
#         pragma omp simd
          for(size_t j=0;j<n_particles;j++)
          {
            rb[j*3+0] = encode_double_u32( rx[j] , cell_origin.x , cell_size );
            rb[j*3+1] = encode_double_u32( ry[j] , cell_origin.y , cell_size );
            rb[j*3+2] = encode_double_u32( rz[j] , cell_origin.z , cell_size );
          }
        }
        GRID_OMP_FOR_END
      }
    }
  };

 // === register factories ===
  ONIKA_AUTORUN_INIT(backup_r_prealloc)
  {
   OperatorNodeFactory::instance()->register_factory( "backup_r_prealloc", make_grid_variant_operator< PositionBackupPreallocNode > );
  }

}

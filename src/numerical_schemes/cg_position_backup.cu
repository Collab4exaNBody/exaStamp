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
#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/grid_algorithm.h>
#include <exaStamp/minimizer_kernels.h>

namespace exaStamp
{
  using namespace exanb;

  // Saves (cg_backup_r) and restores (cg_restore_r) the positions of the inner particles, in grid coordinates,
  // around the conjugate gradient line search. The particles must not move between cells in between: the grid is
  // only rebuilt once per outer iteration, after the line search.
  template< class GridT , class = AssertGridHasFields< GridT, field::_rx, field::_ry, field::_rz > >
  struct CGPositionBackupNode : public OperatorNode
  {
    ADD_SLOT( GridT            , grid        , INPUT_OUTPUT );
    ADD_SLOT( CGPositionBackup , cg_r_backup , INPUT_OUTPUT );

    inline void execute () override final
    {
      const IJK dims = grid->dimension();
      const size_t n_cells = grid->number_of_cells();
      auto cells = grid->cells();
      auto& backup = *cg_r_backup;

      backup.m_cell_offset.assign( n_cells + 1 , 0 );
      size_t total = 0;
      GRID_FOR_BEGIN(dims,i,loc)
      {
        backup.m_cell_offset[i] = total;
        if( ! grid->is_ghost_cell(loc) ) total += cells[i].size();
      }
      GRID_FOR_END
      backup.m_cell_offset[n_cells] = total;
      backup.m_x.resize( total );
      backup.m_y.resize( total );
      backup.m_z.resize( total );
      if( n_cells == 0 ) return;

      PositionCopyFunctor func = { backup.m_cell_offset.data() , backup.m_x.data() , backup.m_y.data() , backup.m_z.data() , false };
      field_accessor_tuple_from_field_set_t< FieldSet<field::_rx,field::_ry,field::_rz> > cp_fields = {};
      compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
    }
  };

  template< class GridT , class = AssertGridHasFields< GridT, field::_rx, field::_ry, field::_rz > >
  struct CGPositionRestoreNode : public OperatorNode
  {
    ADD_SLOT( GridT            , grid        , INPUT_OUTPUT );
    ADD_SLOT( CGPositionBackup , cg_r_backup , INPUT , REQUIRED );

    inline void execute () override final
    {
      const size_t n_cells = grid->number_of_cells();
      const auto& backup = *cg_r_backup;
      if( backup.m_cell_offset.size() != n_cells + 1 )
      {
        fatal_error() << "cg_restore_r: grid changed since cg_backup_r" << std::endl;
      }
      if( n_cells == 0 ) return;

      PositionCopyFunctor func = { backup.m_cell_offset.data() , const_cast<double*>(backup.m_x.data()) , const_cast<double*>(backup.m_y.data()) , const_cast<double*>(backup.m_z.data()) , true };
      field_accessor_tuple_from_field_set_t< FieldSet<field::_rx,field::_ry,field::_rz> > cp_fields = {};
      compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
    }
  };

  template<class GridT> using CGPositionBackupNodeTmpl = CGPositionBackupNode<GridT>;
  template<class GridT> using CGPositionRestoreNodeTmpl = CGPositionRestoreNode<GridT>;

  ONIKA_AUTORUN_INIT(cg_position_backup)
  {
   OperatorNodeFactory::instance()->register_factory( "cg_backup_r", make_grid_variant_operator< CGPositionBackupNodeTmpl > );
   OperatorNodeFactory::instance()->register_factory( "cg_restore_r", make_grid_variant_operator< CGPositionRestoreNodeTmpl > );
  }

}

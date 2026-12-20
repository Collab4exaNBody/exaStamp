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

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/math/basic_types.h>

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/position_long_term_backup.h>

#include <cmath>

namespace exaStamp
{
  using namespace exanb;

  // Per-particle displacement from the reference configuration stored by backup_r_lt.
  // The backup must follow the current particle layout (backup_r_lt_move_data on this grid);
  // positions are compared in grid space and wrapped to the nearest periodic image, then
  // mapped to physical space by the current and the reference xform.
  template<class GridT>
  class ComputeDisplacement : public OperatorNode
  {
    ADD_SLOT( GridT                  , grid               , INPUT_OUTPUT );
    ADD_SLOT( Domain                 , domain             , INPUT , REQUIRED );
    ADD_SLOT( PositionLongTermBackup , backup_r_lt        , INPUT , REQUIRED , DocString{"reference configuration (backup_r_lt), in the current particle layout (backup_r_lt_move_data)"} );
    ADD_SLOT( std::string            , displacement_field , INPUT , std::string("displacement") , DocString{"Name of the resulting per-particle displacement field (Vec3d)"} );
    ADD_SLOT( bool                   , subtract_affine    , INPUT , false , DocString{"if true, remove the homogeneous displacement of the domain transformation: u = x - F_box X, F_box = xform xform_ref^-1"} );

  public:
    inline void execute () override final
    {
      if( grid->number_of_cells() == 0 ) return;
      const size_t n_cells = grid->number_of_cells();
      if( backup_r_lt->m_cell_offset.size() != n_cells + 1 )
        fatal_error() << "compute_displacement: backup_r_lt does not match the grid (run backup_r_lt first, and backup_r_lt_move_data after any particle move)" << std::endl;

      const Mat3d xform = domain->xform();
      const Mat3d xform0 = backup_r_lt->m_xform;
      const Mat3d fbox = xform * inverse( xform0 );
      const bool affine = *subtract_affine;
      const Vec3d L = domain->extent() - domain->origin();
      const bool per[3] = { domain->periodic_boundary_x(), domain->periodic_boundary_y(), domain->periodic_boundary_z() };

      auto u_acc = grid->field_accessor( field::mk_generic_vec3( *displacement_field ) );
      auto cells = grid->cells_accessor();
      const auto& off = backup_r_lt->m_cell_offset;
      const auto& r0v = backup_r_lt->m_positions;
      const auto& idv = backup_r_lt->m_ids;
      long mismatch = 0;

#     pragma omp parallel for schedule(dynamic) reduction(+:mismatch)
      for(size_t c=0;c<n_cells;c++)
      {
        const size_t np = cells[c].size();
        if( grid->is_ghost_cell(c) )
        {
          for(size_t p=0;p<np;p++) cells[c][u_acc][p] = Vec3d{0.,0.,0.};
          continue;
        }
        if( off[c+1] - off[c] != np ) { ++ mismatch; continue; }
        for(size_t p=0;p<np;p++)
        {
          const size_t k = off[c] + p;
          if( idv[k] != uint64_t( cells[c][field::id][p] ) ) { ++ mismatch; continue; }
          const Vec3d r0 = r0v[k];
          Vec3d dr = Vec3d{ cells[c][field::rx][p] , cells[c][field::ry][p] , cells[c][field::rz][p] } - r0;
          if( per[0] ) dr.x -= L.x * std::nearbyint( dr.x / L.x );
          if( per[1] ) dr.y -= L.y * std::nearbyint( dr.y / L.y );
          if( per[2] ) dr.z -= L.z * std::nearbyint( dr.z / L.z );
          const Vec3d X = xform0 * r0;
          const Vec3d x = xform * ( r0 + dr );
          cells[c][u_acc][p] = affine ? ( x - fbox * X ) : ( x - X );
        }
      }
      if( mismatch > 0 )
        fatal_error() << "compute_displacement: " << mismatch << " cells/particles do not match backup_r_lt (run backup_r_lt_move_data on this grid first)" << std::endl;
    }

    inline std::string documentation() const override final
    {
      return R"EOF(

Per-particle displacement u = x - X from the reference configuration saved by backup_r_lt
(positions and xform), nearest periodic image. The backup must be in the current particle
layout: run backup_r_lt_move_data on the same grid before. Ghost particles get u = 0, so
project or write the field before any ghost update that would need it.

With subtract_affine: true, the homogeneous part carried by the domain transformation is
removed: u = x - xform xform_ref^-1 X (non-affine displacement).

The field can be projected on the grid with atom_cell_projection (sum per subcell; divide by
the projected count for the average), like ep for the energy.

Usage example:

init_epilog:
  - backup_r_lt
analysis:
  - backup_r_lt_move_data
  - compute_displacement: { displacement_field: displacement }
  - atom_cell_projection: { fields: [ count, ep, displacement ], grid_subdiv: 3, splat_size: 0.01 ang }
  - write_grid_vtk

)EOF";
    }
  };

  ONIKA_AUTORUN_INIT(compute_displacement)
  {
    OperatorNodeFactory::instance()->register_factory( "compute_displacement", make_grid_variant_operator< ComputeDisplacement > );
  }

}

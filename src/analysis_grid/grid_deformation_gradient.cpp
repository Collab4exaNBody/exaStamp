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
#include <onika/log.h>
#include <onika/math/basic_types.h>
#include <exanb/core/domain.h>
#include <exanb/core/position_long_term_backup.h>
#include <exanb/grid_cell_particles/grid_cell_values.h>

namespace exaStamp
{
  using namespace exanb;

  // Deformation gradient on the grid from the gradient of the projected displacement.
  class GridDeformationGradient : public OperatorNode
  {
    ADD_SLOT( Domain                 , domain                , INPUT , REQUIRED );
    ADD_SLOT( PositionLongTermBackup , backup_r_lt           , INPUT , REQUIRED , DocString{"reference xform"} );
    ADD_SLOT( GridCellValues         , grid_cell_values      , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( std::string            , displacement_gradient , INPUT , REQUIRED , DocString{"Cell value field of the displacement gradient (grid_cell_values_gradient of the mean displacement, 9 values per sub-cell, G_ij = d u_i / d x_j)"} );
    ADD_SLOT( std::string            , frame                 , INPUT , std::string("current") , DocString{"current: the displacement was projected at the current positions and differentiated with respect to x (Eulerian); reference: projected at the reference positions and differentiated with respect to X (Lagrangian)"} );
    ADD_SLOT( bool                   , non_affine            , INPUT , true , DocString{"The displacement is the non-affine one (compute_displacement with subtract_affine: true): the box deformation F_box = xform xform_ref^-1 is put back"} );
    ADD_SLOT( std::string            , defgrad_field         , INPUT , std::string("F") , DocString{"Name of the result (Mat3 per sub-cell, row-major)"} );
    ADD_SLOT( std::string            , strain_field          , INPUT , std::string("") , DocString{"Optional: Green-Lagrange strain E = (F^T F - I) / 2 (Mat3 per sub-cell)"} );

  public:
    inline void execute () override final
    {
      GridCellValues& gcv = *grid_cell_values;
      if( gcv.number_of_cells() == 0 ) return;
      if( ! gcv.has_field(*displacement_gradient) ) fatal_error() << "grid_deformation_gradient: no cell value field '"<< *displacement_gradient <<"'" << std::endl;
      bool eulerian = true;
      if( *frame == "reference" ) eulerian = false;
      else if( *frame != "current" ) fatal_error() << "grid_deformation_gradient: frame must be current or reference" << std::endl;
      const GridCellField gf = gcv.field(*displacement_gradient);
      const size_t subdiv = gf.m_subdiv, nsub = subdiv*subdiv*subdiv;
      if( gf.m_components != nsub * 9 ) fatal_error() << "grid_deformation_gradient: '"<< *displacement_gradient <<"' must have 9 values per sub-cell" << std::endl;
      const bool want_strain = ! strain_field->empty();
      for( const std::string& name : { *defgrad_field , *strain_field } )
      {
        if( name.empty() ) continue;
        if( gcv.has_field(name) ) { if( gcv.field(name).m_components != nsub * 9 ) fatal_error() << "grid_deformation_gradient: existing field '"<< name <<"' has the wrong size" << std::endl; }
        else gcv.add_field( name , subdiv , 9 );
      }

      const Mat3d fbox = *non_affine ? ( domain->xform() * inverse( backup_r_lt->m_xform ) ) : make_identity_matrix();
      const size_t stride = gcv.components();
      const double* __restrict__ G = gcv.field_data(*displacement_gradient).m_data_ptr;
      double* __restrict__ Fo = gcv.field_data(*defgrad_field).m_data_ptr;
      double* __restrict__ Eo = want_strain ? gcv.field_data(*strain_field).m_data_ptr : nullptr;
      const ssize_t ncells = gcv.number_of_cells();

#     pragma omp parallel for schedule(static)
      for(ssize_t c=0;c<ncells;c++)
      {
        for(size_t s=0;s<nsub;s++)
        {
          const double* g = G + c * stride + s * 9;
          const Mat3d D = { g[0], g[1], g[2], g[3], g[4], g[5], g[6], g[7], g[8] };
          // x = F_box X + u:  current frame  dX/dx = F_box^-1 (I - du/dx)  =>  F = (I - du/dx)^-1 F_box
          //                   reference frame F = F_box + du/dX
          const Mat3d F = eulerian ? ( inverse( make_identity_matrix() - D ) * fbox ) : ( fbox + D );
          double* f = Fo + c * stride + s * 9;
          f[0]=F.m11; f[1]=F.m12; f[2]=F.m13; f[3]=F.m21; f[4]=F.m22; f[5]=F.m23; f[6]=F.m31; f[7]=F.m32; f[8]=F.m33;
          if( want_strain )
          {
            const Mat3d E = 0.5 * ( transpose(F) * F - make_identity_matrix() );
            double* e = Eo + c * stride + s * 9;
            e[0]=E.m11; e[1]=E.m12; e[2]=E.m13; e[3]=E.m21; e[4]=E.m22; e[5]=E.m23; e[6]=E.m31; e[7]=E.m32; e[8]=E.m33;
          }
        }
      }
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Deformation gradient F = dx/dX on the grid, from the gradient of the projected displacement
(grid_cell_values_gradient of displacement / count).

frame: current (default) - the atoms were projected at their current positions x (Eulerian grid) and the
gradient is du/dx. Since X = x - u(x), dX/dx = I - du/dx exactly and F = (I - du/dx)^-1 is the
deformation gradient of the material point that is at x now: no mapping of the grid is needed for the value,
the field is the spatial description F(x).
frame: reference - the atoms were projected at their reference positions X (grid copy with restore_r_lt)
and the gradient (reference_frame: true) is du/dX: F = I + du/dX, the material description F(X).

With a non-affine displacement (compute_displacement subtract_affine: true, needed in periodic boxes where
the total displacement jumps by the box strain across the boundaries) the box deformation
F_box = xform xform_ref^-1 is put back: F = (I - du/dx)^-1 F_box or F_box + du/dX.
Sub-cells without atoms, where the displacement gradient is 0, get F = F_box.
)EOF";
    }
  };

  ONIKA_AUTORUN_INIT(grid_deformation_gradient)
  {
    OperatorNodeFactory::instance()->register_factory( "grid_deformation_gradient", make_simple_operator< GridDeformationGradient > );
  }
}

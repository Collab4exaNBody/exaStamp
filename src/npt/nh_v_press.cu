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
#include <exanb/compute/compute_cell_particles.h>
#include <onika/math/basic_types.h>
#include <exaStamp/npt/npt.h>

namespace exaStamp
{
  using namespace exanb;

  // Barostat velocity update of the Nose-Hoover NPT scheme: v <- D (I - A) D v, with
  // D = diag( exp(-dt/4 (omega_dot[i] + mtk_term2)) ) and, for a triclinic barostat, A the strictly upper triangular
  // coupling (omega_dot[3..5]). Same operations, in the same order, as the former CPU loop.
  struct NHVPressFunctor
  {
    Vec3d m_factor;
    double m_dthalf = 0.0;
    double m_omega_dot_3 = 0.0;
    double m_omega_dot_4 = 0.0;
    double m_omega_dot_5 = 0.0;
    bool m_triclinic = false;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double& vx, double& vy, double& vz ) const
    {
      vx *= m_factor.x;
      vy *= m_factor.y;
      vz *= m_factor.z;
      if( m_triclinic )
      {
        vx -= m_dthalf * ( vy * m_omega_dot_5 + vz * m_omega_dot_4 );
        vy -= m_dthalf * vz * m_omega_dot_3;
      }
      vx *= m_factor.x;
      vy *= m_factor.y;
      vz *= m_factor.z;
    }
  };
}

namespace exanb
{
  template<> struct ComputeCellParticlesTraits<exaStamp::NHVPressFunctor>
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };
}

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_vx, field::_vy, field::_vz > >
  struct NHVPressNode : public OperatorNode
  {
    ADD_SLOT( GridT      , grid    , INPUT_OUTPUT );
    ADD_SLOT( NPTContext , npt_ctx , INPUT_OUTPUT );

    inline void execute () override final
    {
      if( grid->number_of_cells() == 0 ) return;

      NHVPressFunctor func;
      func.m_factor.x = exp(-npt_ctx->dt4*(npt_ctx->omega_dot[0]+npt_ctx->mtk_term2));
      func.m_factor.y = exp(-npt_ctx->dt4*(npt_ctx->omega_dot[1]+npt_ctx->mtk_term2));
      func.m_factor.z = exp(-npt_ctx->dt4*(npt_ctx->omega_dot[2]+npt_ctx->mtk_term2));
      func.m_dthalf = npt_ctx->dthalf;
      func.m_omega_dot_3 = npt_ctx->omega_dot[3];
      func.m_omega_dot_4 = npt_ctx->omega_dot[4];
      func.m_omega_dot_5 = npt_ctx->omega_dot[5];
      func.m_triclinic = ( npt_ctx->pstyle == "TRICLINIC" );

      field_accessor_tuple_from_field_set_t< FieldSet<field::_vx,field::_vy,field::_vz> > cp_fields = {};
      compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
    }
  };

  template<class GridT> using NHVPressNodeTmpl = NHVPressNode<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(nh_v_press)
  {
   OperatorNodeFactory::instance()->register_factory( "nh_v_press", make_grid_variant_operator< NHVPressNodeTmpl > );
  }

}

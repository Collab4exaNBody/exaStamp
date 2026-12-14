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
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/compute/compute_cell_particles.h>
#include <exanb/grid_cell_particles/particle_region.h>

namespace exaStamp
{
  using namespace exanb;

  // v <- 0 and f <- 0 for particles in the region (all particles without a region)
  struct FreezeParticlesFunctor
  {
    ParticleRegionCSGShallowCopy m_region;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double rx, double ry, double rz, uint64_t id,
                                                     double& vx, double& vy, double& vz, double& fx, double& fy, double& fz ) const
    {
      if( m_region.contains( Vec3d{rx,ry,rz} , id ) )
      {
        vx = 0.0; vy = 0.0; vz = 0.0;
        fx = 0.0; fy = 0.0; fz = 0.0;
      }
    }
  };
}

namespace exanb
{
  template<> struct ComputeCellParticlesTraits<exaStamp::FreezeParticlesFunctor>
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };
}

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_id, field::_vx, field::_vy, field::_vz, field::_fx, field::_fy, field::_fz > >
  class FreezeParticles : public OperatorNode
  {
    ADD_SLOT( GridT             , grid             , INPUT_OUTPUT );
    ADD_SLOT( ParticleRegions   , particle_regions , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG , region           , INPUT , OPTIONAL , DocString{"particles to freeze. all particles if not set"} );

  public:
    inline void execute () override final
    {
      if( grid->number_of_cells() == 0 ) return;

      ParticleRegionCSGShallowCopy prcsg;
      if( region.has_value() )
      {
        if( ! particle_regions.has_value() )
        {
          fatal_error() << "freeze_particles: region is defined, but particle_regions has no value" << std::endl;
        }
        if( region->m_nb_operands == 0 )
        {
          region->build_from_expression_string( particle_regions->data() , particle_regions->size() );
        }
        prcsg = *region;
      }

      FreezeParticlesFunctor func = { prcsg };
      field_accessor_tuple_from_field_set_t< FieldSet<field::_rx,field::_ry,field::_rz,field::_id,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz> > cp_fields = {};
      compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
    }

    inline void yaml_initialize(const YAML::Node& node) override final
    {
      YAML::Node tmp;
      if( node.IsScalar() ) { tmp["region"] = node; }
      else { tmp = node; }
      this->OperatorNode::yaml_initialize( tmp );
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Freeze particles: sets velocity and force to zero for the particles of a region (all particles if no region is given).
Use it in the particle_constraints hook, which runs once forces are final (after the ghost to owner force reduction
and force_to_accel), so that frozen particles do not move in the next position update, including at MPI and periodic
boundaries with symmetric potentials.

example:
========
+particle_constraints:
  - freeze_particles: { region: BOTTOM }

or, shorter:
+particle_constraints:
  - freeze_particles: BOTTOM

Note: do not process particles in ghost layers.
)EOF";
    }
  };

  template<class GridT> using FreezeParticlesTmpl = FreezeParticles<GridT>;

  ONIKA_AUTORUN_INIT(freeze_particles)
  {
    OperatorNodeFactory::instance()->register_factory( "freeze_particles", make_grid_variant_operator< FreezeParticlesTmpl > );
  }

}

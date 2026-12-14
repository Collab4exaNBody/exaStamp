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
#include <exaStamp/fields.h>
#include <exaStamp/particle_group.h>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  // For selected particles and components: v <- imposed velocity (0 by default) and f <- 0.
  // Selected = in the region (if any) and in the group (if any). Rigid molecules: angular momentum and couple <- 0.
  struct FreezeParticlesFunctor
  {
    ParticleRegionCSGShallowCopy m_region;
    ParticleGroupView m_group;
    bool m_use_group = false;
    Vec3d m_velocity = {0.,0.,0.};
    bool m_cx = true, m_cy = true, m_cz = true;

    ONIKA_HOST_DEVICE_FUNC inline bool selected( double rx, double ry, double rz, uint64_t id ) const
    {
      return m_region.contains( Vec3d{rx,ry,rz} , id ) && ( !m_use_group || m_group.contains(id) );
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double rx, double ry, double rz, uint64_t id,
                                                     double& vx, double& vy, double& vz, double& fx, double& fy, double& fz ) const
    {
      if( ! selected(rx,ry,rz,id) ) return;
      if( m_cx ) { vx = m_velocity.x; fx = 0.0; }
      if( m_cy ) { vy = m_velocity.y; fy = 0.0; }
      if( m_cz ) { vz = m_velocity.z; fz = 0.0; }
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double rx, double ry, double rz, uint64_t id,
                                                     double& vx, double& vy, double& vz, double& fx, double& fy, double& fz,
                                                     Vec3d& angmom, Vec3d& couple ) const
    {
      if( ! selected(rx,ry,rz,id) ) return;
      (*this)( rx,ry,rz,id, vx,vy,vz, fx,fy,fz );
      angmom = Vec3d{0.,0.,0.};
      couple = Vec3d{0.,0.,0.};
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
    using has_angmom_t = typename GridT::CellParticles::template HasField < field::_angmom > ;
    using has_couple_t = typename GridT::CellParticles::template HasField < field::_couple > ;
    static constexpr bool is_rigid_mol = has_angmom_t::value && has_couple_t::value;

    ADD_SLOT( GridT             , grid             , INPUT_OUTPUT );
    ADD_SLOT( ParticleRegions   , particle_regions , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG , region           , INPUT , OPTIONAL , DocString{"geometric selection, evaluated on every call"} );
    ADD_SLOT( ParticleGroups    , particle_groups  , INPUT , OPTIONAL );
    ADD_SLOT( std::string       , group            , INPUT , OPTIONAL , DocString{"particle group (see particle_group), membership fixed when the group was defined"} );
    ADD_SLOT( Vec3d             , velocity         , INPUT , Vec3d{0.,0.,0.} , DocString{"imposed velocity (0: frozen particles, non-zero: rigid piston moving at constant velocity)"} );
    ADD_SLOT( std::vector<bool> , components       , INPUT , std::vector<bool>{true,true,true} , DocString{"constrained components [x,y,z]"} );

  public:
    inline void execute () override final
    {
      if( components->size() != 3 ) fatal_error() << "freeze_particles: components must have 3 values" << std::endl;

      FreezeParticlesFunctor func = {};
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
        func.m_region = *region;
      }
      if( group.has_value() )
      {
        if( ! particle_groups.has_value() || particle_groups->find(*group) == particle_groups->end() )
        {
          fatal_error() << "freeze_particles: particle group '" << *group << "' is not defined (see particle_group)" << std::endl;
        }
        func.m_group = make_particle_group_view( particle_groups->at(*group) );
        func.m_use_group = true;
      }
      func.m_velocity = *velocity;
      func.m_cx = (*components)[0];
      func.m_cy = (*components)[1];
      func.m_cz = (*components)[2];

      if( grid->number_of_cells() == 0 ) return;

      if constexpr ( is_rigid_mol )
      {
        field_accessor_tuple_from_field_set_t< FieldSet<field::_rx,field::_ry,field::_rz,field::_id,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz,field::_angmom,field::_couple> > cp_fields = {};
        compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
      }
      else
      {
        field_accessor_tuple_from_field_set_t< FieldSet<field::_rx,field::_ry,field::_rz,field::_id,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz> > cp_fields = {};
        compute_cell_particles( *grid , false , func , cp_fields , parallel_execution_context() );
      }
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
Freezes particles, or moves them as a rigid block at constant velocity: for the selected particles and components,
sets the velocity to 'velocity' (0 by default) and the force to 0. Rigid molecules: angular momentum and couple are
also set to 0.

Selection: 'group' (fixed membership, see particle_group), 'region' (geometric, evaluated on every call), both
(intersection), or all particles if none is given. For a piston, use a group: with a region, sample particles
entering the region would be captured, and piston particles leaving it would be released.

Use it in the particle_constraints hook, which runs once forces are final (after the ghost to owner force reduction
and force_to_accel): constrained particles then move by exactly velocity*dt per step, including at MPI and periodic
boundaries with symmetric potentials.

examples:
=========
+particle_constraints:
  - freeze_particles: BOTTOM                       # frozen substrate (region)
  - freeze_particles: { group: PISTON , velocity: [ 1000 m/s , 0 m/s , 0 m/s ] }
  - freeze_particles: { region: WALL , components: [ false , false , true ] }   # z held, x and y free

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

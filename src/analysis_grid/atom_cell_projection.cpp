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
#include <exanb/grid_cell_particles/grid_cell_values.h>

#include <exaStamp/compute/physics_functors.h>
#include <exanb/analytics/particle_cell_projection.h>
#include <exanb/core/grid_particle_field_accessor.h>
#include <exanb/core/grid_additional_fields.h>

#include <exaStamp/compute/physics_functors.h>
#include <exanb/compute/field_combiners.h>
#include <exaStamp/compute/field_combiners.h>
#include <exaStamp/particle_species/particle_specie.h>

#include <mpi.h>
#include <regex>

namespace exaStamp
{
  using namespace exanb;

  template< class GridT >
  class AtomCellProjection : public OperatorNode
  {    
    using StringList = std::vector<std::string>;
    using has_field_type_t = typename GridT:: template HasField < field::_type >;
    static constexpr bool has_field_type = has_field_type_t::value;

    using KineticEnergyCombiner = std::conditional_t< has_field_type , MultimatKineticEnergyCombiner , MonomatKineticEnergyCombiner >;
    using MassCombiner = std::conditional_t< has_field_type , MultimatMassCombiner , MonomatMassCombiner >;
    using MomentumCombiner = std::conditional_t< has_field_type , MultimatMomentumCombiner , MonomatMomentumCombiner >;
    using KineticEnergyTensorCombiner = std::conditional_t< has_field_type , MultimatKineticEnergyTensorCombiner , MonomatKineticEnergyTensorCombiner >;

    ADD_SLOT( MPI_Comm       , mpi              , INPUT );
    ADD_SLOT( ParticleSpecies, species          , INPUT , REQUIRED );    
    ADD_SLOT( GridT          , grid             , INPUT , REQUIRED );
    ADD_SLOT( double         , splat_size       , INPUT , 1.0 , DocString{"Size of the atom shape: cube side (box), half-width (tent), knot spacing (quadratic), standard deviation (gaussian) or radius (sphere)"} );
    ADD_SLOT( std::string    , splat_kernel     , INPUT , std::string("box") , DocString{"Atom shape: box (default), tent (cic), quadratic (tsc), gaussian or sphere"} );
    ADD_SLOT( StringList     , fields           , INPUT , StringList({".*"}) , DocString{"List of regular expressions to select fields to project"} );

    ADD_SLOT( long           , grid_subdiv      , INPUT_OUTPUT , 1 );
    ADD_SLOT( GridCellValues , grid_cell_values , INPUT_OUTPUT );
    
  public:

    // -----------------------------------------------
    inline void execute ()  override final
    {
      using namespace ParticleCellProjectionTools;

      if( grid->number_of_cells() == 0 ) return;

      int rank=0;
      MPI_Comm_rank(*mpi, &rank);

      // size the cell values on the current sub-domain (first call, or after load balancing),
      // so that the projection does not depend on another operator having done it
      if( grid_cell_values->grid_dims() != grid->dimension() ) grid_cell_values->set_grid_dims( grid->dimension() );
      grid_cell_values->set_ghost_layers( grid->ghost_layers() );
      grid_cell_values->set_grid_offset( grid->offset() );

      ProjectionKernel kernel = { ProjectionKernel::BOX , *splat_size };
      if( ! ProjectionKernel::from_string( *splat_kernel , kernel.m_type ) ) fatal_error() << "atom_cell_projection: unknown splat_kernel '"<< *splat_kernel <<"' (box, tent, quadratic, gaussian, sphere)" << std::endl;

      VelocityVec3Combiner velocity = {};
      ForceVec3Combiner force = {};
      VelocityNormCombiner vnorm = {};
      ParticleCountCombiner count = {};
      KineticEnergyCombiner mv2 = { { species->data() , 0 } };
      MassCombiner mass = { { species->data() , 0 } };
      MomentumCombiner momentum = { { species->data() , 0 } };
      KineticEnergyTensorCombiner mv2tensor = { { species->data() , 0 } };
      
      auto proj_fields = make_field_tuple_from_field_set( grid->field_set, count, vnorm, mv2, mass, momentum, mv2tensor, velocity, force );
      auto field_selector = [flist = *fields] ( const std::string& name ) -> bool { for(const auto& f:flist) if( std::regex_match(name,std::regex(f)) ) return true; return false; } ;
      project_particle_fields_to_grid( ldbg, *grid, *grid_cell_values, *grid_subdiv, kernel, field_selector, proj_fields );

      // Also project any currently-registered dynamic (runtime-named) particle fields
      // matching the same selector -- e.g. defgrad/green_lagrange/etc from the
      // analysis_particle pointwise operators. project_particle_fields_to_grid only
      // accepts a fixed-size compile-time tuple, so a runtime-sized collection of
      // dynamic fields can't be fed to it in one call; instead call it once per
      // dynamic field. GridCellValues::add_fields() is additive (extends storage,
      // never clobbers what's already there), so repeated calls accumulate correctly
      // into the same grid_cell_values.
      
      GridAdditionalFields dyn_fields( grid );
      for( const auto& f : dyn_fields.m_opt_real_fields )
      {
        auto acc = grid->field_accessor( f );
        auto t = onika::make_flat_tuple( acc );
        project_particle_fields_to_grid( ldbg, *grid, *grid_cell_values, *grid_subdiv, kernel, field_selector, t );
      }
      for( const auto& f : dyn_fields.m_opt_vec3_fields )
      {
        auto acc = grid->field_accessor( f );
        auto t = onika::make_flat_tuple( acc );
        project_particle_fields_to_grid( ldbg, *grid, *grid_cell_values, *grid_subdiv, kernel, field_selector, t );
      }
      for( const auto& f : dyn_fields.m_opt_mat3_fields )
      {
        auto acc = grid->field_accessor( f );
        auto t = onika::make_flat_tuple( acc );
        project_particle_fields_to_grid( ldbg, *grid, *grid_cell_values, *grid_subdiv, kernel, field_selector, t );
      }
    }

    // -----------------------------------------------
    // -----------------------------------------------
    inline std::string documentation() const override final
    {
      return R"EOF(
Project atom quantities onto the sub-cells of the grid (grid_cell_values): count, mass, momentum, mv2,
mv2tensor, vnorm, velocity, force, every grid field (e.g. ep) and every dynamic per-atom field (e.g.
displacement, defgrad). Each atom is given a shape (splat_kernel, splat_size) whose integral over a
sub-cell is its weight there; the weights of an atom sum to 1, so cell sums are conserved. Shapes: box
(cube of side splat_size), tent (cloud-in-cell, half-width splat_size), quadratic (knot spacing
splat_size), gaussian (standard deviation splat_size, truncated at 3 sigma), sphere (uniform ball of
radius splat_size, e.g. the averaging sphere of compute_stress_grid_mdstresslab).
The cell values are sized here for the current sub-domain. Deposits in ghost cells must be summed back
into their owners with update_gcv_from_ghost (it sums every cell value field: run it before other
operators add fields). Local means are ratios of sums, e.g. displacement / count.
)EOF";
    }    

  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(atom_cell_projection)
  {
    OperatorNodeFactory::instance()->register_factory("atom_cell_projection", make_grid_variant_operator< AtomCellProjection > );
  }

}

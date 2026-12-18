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

#include <mpi.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exaStamp/thermo_reduce.h>

namespace exaStamp
{
  using namespace exanb;

  template <
    typename GridT,
    class = AssertGridHasFields<GridT, field::_vx, field::_vy, field::_vz>
    >
  class GetAvgVelMass : public OperatorNode
  {
    ADD_SLOT( MPI_Comm        , mpi     , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT           , grid    , INPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies , species , INPUT , REQUIRED );
    ADD_SLOT( ParticleGroups  , particle_groups , INPUT , OPTIONAL );
    ADD_SLOT( std::vector<std::string> , groups , INPUT , std::vector<std::string>{} , DocString{"if not empty, only the members of these particle groups (see particle_group) are counted"} );
    ADD_SLOT( std::vector<std::string> , exclude_groups , INPUT , std::vector<std::string>{} , DocString{"particle groups (see particle_group) left out of the sums, e.g. frozen particles"} );
    ADD_SLOT( ParticleRegions   , particle_regions , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG , region           , INPUT , OPTIONAL , DocString{"keep only the particles inside this region expression (see particle_regions)"} );
    ADD_SLOT( Vec3d           , out     , OUTPUT , DocString("-Sum[v_i*m_i] / mass_{system}") );

    ThermoTypeTables m_tables;
    ThermoGroupIdCache m_include;
    ThermoGroupIdCache m_exclude;

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
This operator returns out = - Sum_{particles p}(v_p*m_p) / mass_{system}, i.e. the opposite of the center of mass
velocity (to be used with shift_v to remove it). Runs on the GPU when available.
groups, exclude_groups (see particle_group) and region (see particle_regions) restrict the sums to a subset of the
particles, e.g. to remove the drift of a sample but not of frozen walls (give the same region to shift_v).
Remark: do not hesitate to use rebind to rename the output variable
YAML example [no option]:
  opex:
    rebind:
      out: output_name
    body:
      - avg_v_m
YAML example [region]:
  - avg_v_m: { region: "not WALL" , rebind: { out: vshift } }
  - shift_v: { region: "not WALL" , rebind: { value: vshift } }
)EOF";
    }

    inline void execute() override final
    {
      static const char* caller = "avg_v_m";
      m_tables.update( *species );
      const ThermoParticleFilter filter = thermo_make_filter( m_include , *groups , m_exclude , particle_groups.has_value() ? particle_groups.get_pointer() : nullptr , *exclude_groups ,
                                                              region.has_value() ? region.get_pointer() : nullptr ,
                                                              particle_regions.has_value() ? particle_regions.get_pointer() : nullptr , caller );
      ThermoSums sums = thermo_reduce_local<ThermoReduceMode::MOMENTUM>( *grid , m_tables , filter , parallel_execution_context() , caller );
      thermo_sums_allreduce<ThermoReduceMode::MOMENTUM>( &sums , 1 , *mpi );
      const double mass = sums.s[ThermoSums::MASS];
      if( mass <= 0.0 ) { *out = Vec3d{0.,0.,0.}; return; }
      *out = - Vec3d{ sums.s[ThermoSums::PX] / mass , sums.s[ThermoSums::PY] / mass , sums.s[ThermoSums::PZ] / mass };
    }
  };

  // make_grid_variant_operator expects a template<class> class (the defaulted 2nd parameter is not matched by clang)
  template<class GridT> using GetAvgVelMassTmpl = GetAvgVelMass<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(avg_vel_m)
  {
    OperatorNodeFactory::instance()->register_factory("avg_v_m", make_grid_variant_operator<GetAvgVelMassTmpl>);
  }

}

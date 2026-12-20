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
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>

#include "mdstresslab_context.h"

#include <stdexcept>
#include <algorithm>

namespace exaStamp
{
  using namespace exanb;

  class MDStressLabInit : public OperatorNode
  {
    ADD_SLOT( std::string        , model           , INPUT , REQUIRED , DocString{"OpenKIM model used by MDStressLab++ to evaluate the bond forces"} );
    ADD_SLOT( double             , radius          , INPUT , REQUIRED , DocString{"Radius of the averaging sphere"} );
    ADD_SLOT( std::string        , weight          , INPUT , std::string("hardy") , DocString{"Weighting function of the averaging sphere: hardy or virial"} );
    ADD_SLOT( double             , displacement_margin , INPUT , 0.0 , DocString{"Piola stress only: largest expected displacement from the reference configuration, added to the ghost layer"} );
    ADD_SLOT( bool               , verbose         , INPUT , false );
    ADD_SLOT( double             , ghost_dist_max  , INPUT_OUTPUT , 0.0 , DocString{"Raised to radius + 2 x model influence distance + displacement_margin"} );
    ADD_SLOT( MDStressLabContext , mdstresslab_ctx , INPUT_OUTPUT );

  public:
    inline void execute() override final
    {
      auto& ctx = *mdstresslab_ctx;
      if( ctx.initialized() && ctx.model == *model ) return;   // init_parameters may run more than once

      if( *weight != "hardy" && *weight != "virial" )
        fatal_error() << "mdstresslab_init: weight must be hardy or virial, not '" << *weight << "'" << std::endl;
      if( *radius <= 0.0 ) fatal_error() << "mdstresslab_init: radius must be > 0" << std::endl;

      ctx.model = *model;
      ctx.weight = *weight;
      ctx.radius = *radius;
      ctx.displacement_margin = std::max( 0.0 , *displacement_margin );
      {
        MDStressLabMuteStdout mute( ! *verbose );
        try { ctx.kim = std::make_shared<Kim>( ctx.model ); }
        catch( const std::exception& e )
        {
          fatal_error() << "mdstresslab_init: cannot load OpenKIM model '" << ctx.model << "' (" << e.what()
                        << "). Is it installed? (kim-api-collections-management list)" << std::endl;
        }
      }
      ctx.influence_distance = ctx.kim->influenceDistance;
      *ghost_dist_max = std::max( *ghost_dist_max , ctx.halo() + ctx.displacement_margin );

      lout << "MDStressLab++: model " << ctx.model << ", " << ctx.weight << " sphere radius " << ctx.radius
           << " ang, influence distance " << ctx.influence_distance << " ang, ghost layer >= " << ctx.halo() + ctx.displacement_margin << " ang" << std::endl;
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Loads the OpenKIM model used by compute_stress_grid_mdstresslab and sets the averaging
sphere. Raises ghost_dist_max to radius + 2 x influence distance: the ghost layer then holds
every atom that contributes to the stress at a point of the local sub-domain. Put it in
init_parameters, after the potential.

The Piola stress at a point gathers atoms by their reference positions, while sub-domains
hold atoms by their current positions: displacement_margin, the largest expected
displacement, widens the ghost layer accordingly (compute_stress_grid_mdstresslab reports
the actual largest displacement).

init_parameters:
  - mdstresslab_init:
      model: EAM_Dynamo_RaveloGermannGuerrero_2013Ta1_Ta__MO_816821594689_001
      radius: 6.0 ang
      weight: hardy
)EOF";
    }
  };

  ONIKA_AUTORUN_INIT(mdstresslab_init)
  {
    OperatorNodeFactory::instance()->register_factory( "mdstresslab_init", make_simple_operator<MDStressLabInit> );
  }
}

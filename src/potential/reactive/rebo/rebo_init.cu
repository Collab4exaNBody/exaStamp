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

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <exaStamp/particle_species/particle_specie.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <onika/log.h>
#include <onika/cpp_utils.h>
#include <onika/file_utils.h>

#include "rebo_params.h"

namespace exaStamp
{

  using namespace exanb;

  class ReboInit : public OperatorNode
  {
    ADD_SLOT( ReboParams      , parameters     , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies , species        , INPUT        , REQUIRED );
    ADD_SLOT( double          , rcut_max       , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( double          , ghost_dist_max , INPUT_OUTPUT , 0.0 );

  public:

    // neighbor list at rcmax (REBO bonds only); the ghost layer of 3 rcmax holds the complete bond neighbourhood of
    // every atom up to 2 rcmax from an owned atom (k, l and their neighbours in the bond order of an owned bond)
    inline void execute() override final
    {
      const auto& p = *parameters;
      double rcmax_max = 0.0;
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
          rcmax_max = std::max(rcmax_max, p.rcmax[i][j]);
      *rcut_max = std::max( *rcut_max , rcmax_max );
      *ghost_dist_max = std::max( *ghost_dist_max , 3.0 * rcmax_max );
      lout << "REBO rcut_max = " << *rcut_max << " , ghost_dist_max = " << *ghost_dist_max << std::endl;
    }

  };

  ONIKA_AUTORUN_INIT(rebo_init)
  {
    OperatorNodeFactory::instance()->register_factory("rebo_init", make_simple_operator<ReboInit>);
  }

}

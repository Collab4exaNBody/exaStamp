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
#include <exaStamp/thermo_state/thermodynamic_state_subsets.h>

#include <algorithm>

namespace exaStamp
{
  using namespace exanb;

  // copies the state of one subset (computed by thermodynamic_state_subsets) into a ThermodynamicState
  class SelectThermodynamicStateSubset : public OperatorNode
  {
    ADD_SLOT( ThermodynamicStateSubsets , thermodynamic_state_subsets , INPUT , REQUIRED );
    ADD_SLOT( std::string        , subset              , INPUT , REQUIRED , DocString{"subset name: species name or particle group name"} );
    ADD_SLOT( ThermodynamicState , thermodynamic_state , OUTPUT );

  public:
    inline void execute () override final
    {
      const auto& names = thermodynamic_state_subsets->m_names;
      auto it = std::find( names.begin(), names.end(), *subset );
      if( it == names.end() )
      {
        fatal_error() << "select_thermodynamic_state_subset: no subset '" << *subset << "' (computed by thermodynamic_state_subsets)" << std::endl;
      }
      *thermodynamic_state = thermodynamic_state_subsets->m_states[ it - names.begin() ];
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Copies the thermodynamic state of one particle subset, computed by thermodynamic_state_subsets, into a
ThermodynamicState, so that any operator using a thermodynamic state (print_thermodynamic_state,
check_thermodynamic_state, ...) can use it. Rebind the output so that the system's state is not overwritten.

example:
  cu_thermo:
    rebind: { thermodynamic_state: thermodynamic_state_cu }
    body:
      - select_thermodynamic_state_subset: { subset: Cu }
)EOF";
    }
  };

  ONIKA_AUTORUN_INIT(select_thermodynamic_state_subset)
  {
   OperatorNodeFactory::instance()->register_factory( "select_thermodynamic_state_subset", make_simple_operator<SelectThermodynamicStateSubset> );
  }

}

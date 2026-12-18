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
#include <onika/string_utils.h>
#include <exanb/core/domain.h>
#include <exaStamp/io/thermodynamic_subsets_log.h>

#include <sstream>

namespace exaStamp
{
  using namespace exanb;

  class PrintThermodynamicStateSubsetsNode : public OperatorNode
  {
    ADD_SLOT( long               , timestep            , INPUT , REQUIRED );
    ADD_SLOT( double             , physical_time       , INPUT , REQUIRED );
    ADD_SLOT( ThermodynamicStateSubsets , thermodynamic_state_subsets , INPUT , REQUIRED );
    ADD_SLOT( Domain             , domain              , INPUT , REQUIRED );
    ADD_SLOT( bool               , print_header        , INPUT , false , DocString{"print the column header (it is always printed on the first call)"} );
    ADD_SLOT( bool               , internal_units      , INPUT , false );
    ADD_SLOT( std::string        , log_mode            , INPUT , "default" , DocString{"same column presets and keyword lists as print_thermodynamic_state"} );
    ADD_SLOT( std::string        , log_format          , INPUT , OPTIONAL , DocString{"optional ';'-separated printf-style format overrides applied positionally to the active columns"} );
    ADD_SLOT( ThermodynamicLogConfig, log_config       , PRIVATE );

    bool m_header_done = false;

  public:
    inline bool is_sink() const override final { return true; }

    inline void execute () override final
    {
      if( log_config->m_active_items.empty() )
      {
        thermodynamic_subsets_log_setup( *log_config, thermodynamic_log_config_default, *log_mode, log_format.has_value() ? log_format.get_pointer() : nullptr, "print_thermodynamic_state_subsets" );
      }
      const auto& subsets = *thermodynamic_state_subsets;
      size_t name_len = 6;
      for(const auto& n : subsets.m_names) name_len = std::max( name_len , n.length() );

      const bool header = *print_header || ! m_header_done;
      for(size_t i=0;i<subsets.size();i++)
      {
        double values[ThermodynamicLogConfig::LOG_ITEM_COUNT];
        thermodynamic_subsets_fill_values( values, subsets.m_states[i], *domain, *timestep, *physical_time, *internal_units );
        std::ostringstream oss;
        log_config->print_log( oss, values, header && i==0, 0, 0, 0.0, false );
        std::string text = oss.str();
        // prefix every line with the subset name (the header line with "Subset")
        std::istringstream lines( text );
        std::string line;
        bool first = true;
        while( std::getline( lines, line ) )
        {
          const bool is_header = header && i==0 && first;
          lout << onika::format_string("%-*s", int(name_len), is_header ? "Subset" : subsets.m_names[i].c_str() ) << line << std::endl;
          first = false;
        }
      }
      m_header_done = true;
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Prints the thermodynamic states of particle subsets computed by thermodynamic_state_subsets, one line per subset,
prefixed by the subset name. Columns: log_mode, same keywords as print_thermodynamic_state (the load balancing
status column is dropped, the particle count is added).

example:
  print_thermodynamic_state_subsets: { log_mode: "stp;prt;tmp;kie;poe;pre" }
)EOF";
    }
  };

  ONIKA_AUTORUN_INIT(print_thermodynamic_state_subsets)
  {
   OperatorNodeFactory::instance()->register_factory( "print_thermodynamic_state_subsets", make_simple_operator<PrintThermodynamicStateSubsetsNode> );
  }

}

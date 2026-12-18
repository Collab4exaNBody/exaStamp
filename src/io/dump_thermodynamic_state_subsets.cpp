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
#include <onika/print_utils.h>
#include <exanb/core/domain.h>
#include <exaStamp/io/thermodynamic_subsets_log.h>

#include <mpi.h>
#include <set>
#include <sstream>

namespace exaStamp
{
  using namespace exanb;

  class DumpThermodynamicStateSubsetsNode : public OperatorNode
  {
    ADD_SLOT( MPI_Comm           , mpi                 , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( long               , timestep            , INPUT , REQUIRED );
    ADD_SLOT( double             , physical_time       , INPUT , REQUIRED );
    ADD_SLOT( ThermodynamicStateSubsets , thermodynamic_state_subsets , INPUT , REQUIRED );
    ADD_SLOT( Domain             , domain              , INPUT , REQUIRED );
    ADD_SLOT( bool               , internal_units      , INPUT , false );
    ADD_SLOT( std::string        , log_mode            , INPUT , "dump_default" , DocString{"same column presets and keyword lists as dump_thermodynamic_state"} );
    ADD_SLOT( std::string        , log_format          , INPUT , OPTIONAL , DocString{"optional ';'-separated printf-style format overrides applied positionally to the active columns"} );
    ADD_SLOT( std::string        , thermostate_subsets_file , INPUT , "thermodynamic_state" , DocString{"file name prefix: one file <prefix>_<subset>.csv per subset"} );
    ADD_SLOT( bool               , force_append_thermo , INPUT , false , DocString{"append to existing files (restarts) instead of starting new ones"} );
    ADD_SLOT( bool               , force_flush_file    , INPUT , false );
    ADD_SLOT( ThermodynamicLogConfig, log_config       , PRIVATE );

    std::set<std::string> m_started_files;

  public:
    inline bool is_sink() const override final { return true; }

    inline void execute () override final
    {
      int rank = 0;
      MPI_Comm_rank( *mpi, &rank );
      if( rank != 0 ) return;

      if( log_config->m_active_items.empty() )
      {
        thermodynamic_subsets_log_setup( *log_config, thermodynamic_dump_config_default, *log_mode, log_format.has_value() ? log_format.get_pointer() : nullptr, "dump_thermodynamic_state_subsets" );
      }

      const auto& subsets = *thermodynamic_state_subsets;
      for(size_t i=0;i<subsets.size();i++)
      {
        const std::string file_name = *thermostate_subsets_file + "_" + subsets.m_names[i] + ".csv";
        const bool first = m_started_files.insert( file_name ).second;

        double values[ThermodynamicLogConfig::LOG_ITEM_COUNT];
        thermodynamic_subsets_fill_values( values, subsets.m_states[i], *domain, *timestep, *physical_time, *internal_units );
        std::ostringstream oss;
        log_config->print_log( oss, values, first && ! *force_append_thermo, 0, 0, 0.0, false );
        // the first write of a file truncates it, unless appending to a restarted run's files
        onika::FileAppendWriteBuffer::instance().append_to_file( file_name, oss.str(), *force_append_thermo );
      }
      if( *force_flush_file ) { onika::FileAppendWriteBuffer::instance().flush(); }
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Writes the thermodynamic states of particle subsets computed by thermodynamic_state_subsets, one file per subset:
<thermostate_subsets_file>_<subset name>.csv (header written once per file). Columns: log_mode, same keywords as
dump_thermodynamic_state (the load balancing status column is dropped, the particle count is added).

example:
  dump_thermodynamic_state_subsets: { thermostate_subsets_file: "thermo" , log_mode: "stp;pht;prt;tmp;kie;poe;pre" }
)EOF";
    }
  };

  ONIKA_AUTORUN_INIT(dump_thermodynamic_state_subsets)
  {
   OperatorNodeFactory::instance()->register_factory( "dump_thermodynamic_state_subsets", make_simple_operator<DumpThermodynamicStateSubsetsNode> );
  }

}

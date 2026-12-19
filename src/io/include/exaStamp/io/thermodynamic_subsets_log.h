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

#pragma once

#include <exaStamp/io/thermodynamic_log_config.h>
#include <exaStamp/thermo_state/thermodynamic_state_subsets.h>
#include <algorithm>
#include <cmath>

namespace exaStamp
{
  // Column setup shared by print/dump_thermodynamic_state_subsets: the log_mode columns, without the load balancing
  // status column, and with the particle count.
  inline void thermodynamic_subsets_log_setup( ThermodynamicLogConfig& cfg, const ThermodynamicLogConfig& defaults, const std::string& mode, const std::string* format, const char* caller )
  {
    cfg = defaults;
    thermodynamic_log_apply_mode( cfg, mode, caller );
    auto& items = cfg.m_active_items;
    items.erase( std::remove( items.begin(), items.end(), ThermodynamicLogConfig::SIM_STATUS ), items.end() );
    if( std::find( items.begin(), items.end(), ThermodynamicLogConfig::NB_PARTICLES ) == items.end() )
    {
      auto pos = std::find( items.begin(), items.end(), ThermodynamicLogConfig::PHYS_TIME );
      items.insert( pos == items.end() ? items.begin() : pos + 1 , ThermodynamicLogConfig::NB_PARTICLES );
    }
    if( format != nullptr ) { thermodynamic_log_apply_format( cfg, *format ); }
  }

  // values for one subset; an empty subset prints zeros (instead of divisions by zero)
  inline void thermodynamic_subsets_fill_values( double values[ThermodynamicLogConfig::LOG_ITEM_COUNT], const ThermodynamicState& st, const Domain& domain,
                                                 long timestep, double physical_time, bool internal_units )
  {
    double conv_temperature, conv_energy, conv_pressure, conv_density;
    thermodynamic_log_conversion_factors( internal_units, conv_temperature, conv_energy, conv_pressure, conv_density );
    thermodynamic_log_fill_values( values, st, domain, timestep, physical_time, 0.0, 0.0, 0.0, conv_temperature, conv_energy, conv_pressure, conv_density );
    if( st.particle_count() == 0 )
    {
      for(int i=0;i<ThermodynamicLogConfig::LOG_ITEM_COUNT;i++)
      {
        if( ! std::isfinite(values[i]) ) values[i] = 0.0;
      }
    }
  }
}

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
#include <exanb/core/grid_fields.h>
#include <onika/log.h>
#include <exaStamp/thermo_reduce.h>

#include <mpi.h>
#include <cstdlib>

namespace exaStamp
{
  using namespace exanb;

  // Aborts if the system temperature is out of [temperature*(1-tolerance);temperature*(1+tolerance)].
  // Same sums as simulation_thermodynamic_state (GPU when available).
  template<
    class GridT ,
    class = AssertGridHasFields< GridT, field::_vx, field::_vy, field::_vz >
    >
  struct CheckInitTemperatureNode : public OperatorNode
  {
    ADD_SLOT( MPI_Comm           , mpi                 , INPUT , REQUIRED);
    ADD_SLOT( ParticleSpecies    , species             , INPUT , REQUIRED);
    ADD_SLOT( double             , temperature         , INPUT , REQUIRED );
    ADD_SLOT( double             , tolerance           , INPUT , 0.01 ); // default 1% tolerance
    ADD_SLOT( GridT              , grid                , INPUT , REQUIRED );

    ThermoTypeTables m_tables;

    inline void execute () override final
    {
      static const char* caller = "check_temperature";
      m_tables.update( *species );
      ThermoSums sums = thermo_reduce_local<ThermoReduceMode::ATOMS>( *grid , m_tables , ThermoParticleFilter{} , parallel_execution_context() , caller );
      thermo_sums_allreduce<ThermoReduceMode::ATOMS>( &sums , 1 , *mpi );

      // the volume does not matter for the temperature
      ThermodynamicState st;
      thermo_sums_to_state( sums , 1.0 , 0.0 , st );

      static constexpr double conv_temperature = 1.202712206318418424189076176845;
      const Vec3d temp = st.temperature();
      const double temp_scale = ( conv_temperature * ( temp.x + temp.y + temp.z ) / 3. ) / st.temperature_dof_count(); // COM-removed KE -> 3N-3 dof

      const double min_temp = (*temperature)*(1.0-(*tolerance));
      const double max_temp = (*temperature)*(1.0+(*tolerance));
      lout << "System temperature "<<temp_scale<<" K, target temperature range ["<<min_temp<<";"<<max_temp<<"]"<<std::endl;
      if( temp_scale < min_temp || temp_scale > max_temp )
      {
        std::abort();
      }
    }

   inline void yaml_initialize(const YAML::Node& node) override final
   {
      YAML::Node tmp;
      if( node.IsScalar() )
      {
        tmp["temperature"] = node;
      }
      else { tmp = node; }
      this->OperatorNode::yaml_initialize( tmp );
   }

  };
    
  template<class GridT> using CheckTemperatureTmpl = CheckInitTemperatureNode<GridT>;
    
  // === register factories ===  
  ONIKA_AUTORUN_INIT(check_temperature)
  {
   OperatorNodeFactory::instance()->register_factory( "check_temperature", make_grid_variant_operator< CheckTemperatureTmpl > );
  }

}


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
#include <exanb/core/parallel_grid_algorithm.h>
#include <exanb/core/histogram.h>
#include <exaStamp/histogram_reduce.h>

#include <mpi.h>
#include <onika/mpi/data_types.h>

#include <memory>
#include <vector>
#include <type_traits>
#include <limits>

namespace exaStamp
{

  template<
    class GridT,
    class HistField,
    class = std::enable_if_t< GridHasField<GridT,HistField>::value >
    >
  struct HistogramOperator : public OperatorNode
  {
    using ValueType = typename onika::soatl::FieldId<HistField>::value_type ;
      
    ADD_SLOT( MPI_Comm  , mpi       , INPUT , REQUIRED );
    ADD_SLOT( GridT     , grid      , INPUT , REQUIRED );
    ADD_SLOT( long      , samples   , INPUT , 1000 );
    ADD_SLOT( bool      , ghost     , INPUT , false );
    ADD_SLOT( ValueType , hist_min  , INPUT , OPTIONAL , DocString{"if set together with hist_max, clamps the histogram interval instead of computing it from the data"} );
    ADD_SLOT( ValueType , hist_max  , INPUT , OPTIONAL , DocString{"if set together with hist_min, clamps the histogram interval instead of computing it from the data"} );
    ADD_SLOT( Histogram<> , histogram , OUTPUT );

    onika::memory::CudaMMVector<double> m_bins;

    inline void execute () override final
    {
      static_assert( std::is_arithmetic_v<ValueType> );
      const double hmin = hist_min.has_value() ? double(*hist_min) : 0.0;
      const double hmax = hist_max.has_value() ? double(*hist_max) : 0.0;
      particle_histogram( *mpi , *grid , *ghost , onika::soatl::FieldId<HistField>{} , *samples ,
                          hist_min.has_value() ? &hmin : nullptr , hist_max.has_value() ? &hmax : nullptr ,
                          m_bins , *histogram , parallel_execution_context("minmax") , parallel_execution_context("bins") );
    }
  };

  template<typename GridT> using HistogramEnergy = HistogramOperator<GridT,field::_ep>;
  
  template<typename GridT> using HistogramCharge = HistogramOperator<GridT,field::_charge>;
  
  template<typename GridT> using HistogramVx = HistogramOperator<GridT,field::_vx>;
  template<typename GridT> using HistogramVy = HistogramOperator<GridT,field::_vy>;
  template<typename GridT> using HistogramVz = HistogramOperator<GridT,field::_vz>;
  
  template<typename GridT> using HistogramFx = HistogramOperator<GridT,field::_fx>;
  template<typename GridT> using HistogramFy = HistogramOperator<GridT,field::_fy>;
  template<typename GridT> using HistogramFz = HistogramOperator<GridT,field::_fz>;
  
  template<typename GridT> using HistogramRx = HistogramOperator<GridT,field::_rx>;
  template<typename GridT> using HistogramRy = HistogramOperator<GridT,field::_ry>;
  template<typename GridT> using HistogramRz = HistogramOperator<GridT,field::_rz>;

  // === register factories ===  
  ONIKA_AUTORUN_INIT(histogram)
  {
   OperatorNodeFactory::instance()->register_factory( "histogram_energy" , make_grid_variant_operator< HistogramEnergy > );
   
   OperatorNodeFactory::instance()->register_factory( "histogram_charge" , make_grid_variant_operator< HistogramCharge > );
   
   OperatorNodeFactory::instance()->register_factory( "histogram_vx" , make_grid_variant_operator< HistogramVx > );
   OperatorNodeFactory::instance()->register_factory( "histogram_vy" , make_grid_variant_operator< HistogramVy > );
   OperatorNodeFactory::instance()->register_factory( "histogram_vz" , make_grid_variant_operator< HistogramVz > );
   
   OperatorNodeFactory::instance()->register_factory( "histogram_fx" , make_grid_variant_operator< HistogramFx > );
   OperatorNodeFactory::instance()->register_factory( "histogram_fy" , make_grid_variant_operator< HistogramFy > );
   OperatorNodeFactory::instance()->register_factory( "histogram_fz" , make_grid_variant_operator< HistogramFz > );
   
   OperatorNodeFactory::instance()->register_factory( "histogram_rx" , make_grid_variant_operator< HistogramRx > );
   OperatorNodeFactory::instance()->register_factory( "histogram_ry" , make_grid_variant_operator< HistogramRy > );
   OperatorNodeFactory::instance()->register_factory( "histogram_rz" , make_grid_variant_operator< HistogramRz > );
  }

}


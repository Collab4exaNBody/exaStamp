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
#include <exaStamp/compute/field_combiners.h>
#include <exaStamp/histogram_reduce.h>

#include <onika/mpi/data_types.h>

#include <memory>
#include <vector>
#include <type_traits>
#include <limits>

#include <mpi.h>

namespace exaStamp
{

  template<
    class GridT,
    class HistFieldX,
    class HistFieldY,
    class HistFieldZ,
    class NormCombiner,
    class = AssertGridHasFields< GridT, HistFieldX, HistFieldY, HistFieldZ > 
    >
  struct HistogramVecNorm : public OperatorNode
  {
    using ValueXType = typename onika::soatl::FieldId<HistFieldX>::value_type ;
    using ValueYType = typename onika::soatl::FieldId<HistFieldY>::value_type ;
    using ValueZType = typename onika::soatl::FieldId<HistFieldZ>::value_type ;
    using ValueType = decltype( std::sqrt( ValueXType()*ValueXType() + ValueYType()*ValueYType() + ValueZType()*ValueZType() ) );
      
    ADD_SLOT( MPI_Comm  , mpi       , INPUT , REQUIRED);
    ADD_SLOT( GridT     , grid      , INPUT , REQUIRED );
    ADD_SLOT( long      , samples   , INPUT , 1000 );
    ADD_SLOT( bool      , ghost     , INPUT , false );
    ADD_SLOT( ValueType , hist_min  , INPUT , OPTIONAL , DocString{"if set together with hist_max, clamps the histogram interval instead of computing it from the data"} );
    ADD_SLOT( ValueType , hist_max  , INPUT , OPTIONAL , DocString{"if set together with hist_min, clamps the histogram interval instead of computing it from the data"} );
    ADD_SLOT( Histogram<> , histogram , OUTPUT );

    onika::memory::CudaMMVector<double> m_bins;

    inline void execute () override final
    {
      const double hmin = hist_min.has_value() ? double(*hist_min) : 0.0;
      const double hmax = hist_max.has_value() ? double(*hist_max) : 0.0;
      particle_histogram( *mpi , *grid , *ghost , NormCombiner{} , *samples ,
                          hist_min.has_value() ? &hmin : nullptr , hist_max.has_value() ? &hmax : nullptr ,
                          m_bins , *histogram , parallel_execution_context("minmax") , parallel_execution_context("bins") );
    }
  };

  template<typename GridT> using HistogramVelocityNorm = HistogramVecNorm<GridT,field::_vx,field::_vy,field::_vz,VelocityNormCombiner>;
  template<typename GridT> using HistogramForceNorm = HistogramVecNorm<GridT,field::_fx,field::_fy,field::_fz,ForceNormCombiner>;

  // === register factories ===  
  ONIKA_AUTORUN_INIT(histogram_vecnorm)
  {
   OperatorNodeFactory::instance()->register_factory( "histogram_v" , make_grid_variant_operator< HistogramVelocityNorm > );
   OperatorNodeFactory::instance()->register_factory( "histogram_f" , make_grid_variant_operator< HistogramForceNorm > );
  }

}


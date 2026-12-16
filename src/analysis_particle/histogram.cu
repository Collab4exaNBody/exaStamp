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
#include <exanb/core/make_grid_variant_operator.h>
#include <exaStamp/analysis_particle/histogram_operator.h>

namespace exaStamp
{
  template<typename GridT> using HistogramEnergy = HistogramQuantityOperator<GridT,int(HistogramQuantity::EP)>;
  template<typename GridT> using HistogramCharge = HistogramQuantityOperator<GridT,int(HistogramQuantity::CHARGE)>;
  template<typename GridT> using HistogramVx = HistogramQuantityOperator<GridT,int(HistogramQuantity::VX)>;
  template<typename GridT> using HistogramVy = HistogramQuantityOperator<GridT,int(HistogramQuantity::VY)>;
  template<typename GridT> using HistogramVz = HistogramQuantityOperator<GridT,int(HistogramQuantity::VZ)>;
  template<typename GridT> using HistogramFx = HistogramQuantityOperator<GridT,int(HistogramQuantity::FX)>;
  template<typename GridT> using HistogramFy = HistogramQuantityOperator<GridT,int(HistogramQuantity::FY)>;
  template<typename GridT> using HistogramFz = HistogramQuantityOperator<GridT,int(HistogramQuantity::FZ)>;
  template<typename GridT> using HistogramRx = HistogramQuantityOperator<GridT,int(HistogramQuantity::RX)>;
  template<typename GridT> using HistogramRy = HistogramQuantityOperator<GridT,int(HistogramQuantity::RY)>;
  template<typename GridT> using HistogramRz = HistogramQuantityOperator<GridT,int(HistogramQuantity::RZ)>;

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

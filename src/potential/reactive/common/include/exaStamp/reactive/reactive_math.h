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

// Fast forms of functions that dominate the pair kernels in double precision on GPUs. Same values as the standard
// functions to a few units in the last place.

#include <onika/cuda/cuda.h>
#include <cmath>

namespace exaStamp
{
  namespace reactive
  {
    // x^y, x > 0 (the standard pow keeps an extended precision logarithm)
    ONIKA_HOST_DEVICE_FUNC inline double pow_pos( double x, double y ) { return exp( y * log( x ) ); }

    // x^(-1/3), x > 0 within the range of a float: single precision estimate, then one third order step
    ONIKA_HOST_DEVICE_FUNC inline double inv_cbrt( double x )
    {
      const double y = double( 1.0f / cbrtf( float( x ) ) );
      const double e = 1.0 - x * y * y * y;
      return y + y * e * ( 1.0/3.0 + e * ( 2.0/9.0 ) );
    }
  }
}

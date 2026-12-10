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

// YE3T names of the shared ACE math (exaStamp/mlip_utils/ace/ace_math.h), used by the tagged-Cauchy correction.

#include <exaStamp/mlip_ye3t/ye3t_tables.h>
#include <exaStamp/mlip_utils/ace/ace_math.h>

namespace exaStamp
{
  namespace mlip_ye3t
  {
    using mlip_ace::cheb_exp_cos;
    using mlip_ace::SplinePos;
    using mlip_utils::lmh;
    using mlip_utils::ylm;
    using mlip_utils::ylm_coefficients;
  }
}

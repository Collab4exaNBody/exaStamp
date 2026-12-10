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

// YE3T names of the shared ACE engine (exaStamp/mlip_utils/ace): tables, views and buffers of the linear ACE backbone.

#include <exaStamp/mlip_utils/ace/ace_tables.h>

namespace exaStamp
{
  namespace mlip_ye3t
  {
    using Ye3tBond = mlip_ace::AceBond;
    using Ye3tTables = mlip_ace::AceTables;
    using Ye3tView = mlip_ace::AceView;
    using Ye3tBuffers = mlip_ace::AceBuffers;
    static constexpr int kYe3tMaxLmax = mlip_ace::kAceMaxLmax;
    static constexpr int kYe3tMaxRank = mlip_ace::kAceMaxRank;
  }
}

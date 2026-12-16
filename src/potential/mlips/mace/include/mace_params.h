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

#include <yaml-cpp/yaml.h>
#include <exaStamp/yaml_check_keys.h>
#include <string>

struct MaceParams
{
  std::string file;        // TurboMACE .tmace model (turbomace-export)
  std::string head;        // head of a multi-head model, empty: the file's
};

namespace YAML
{
  template<> struct convert<MaceParams>
  {
    static bool decode(const Node& node, MaceParams& v)
    {
      if( !node.IsMap() ) { return false; }
      exaStamp::check_yaml_keys( node , { "file", "head" } , "mace parameters" );
      if( !node["file"] ) { return false; }
      v.file = node["file"].as<std::string>();
      if( node["head"] ) v.head = node["head"].as<std::string>();
      return true;
    }
  };
}

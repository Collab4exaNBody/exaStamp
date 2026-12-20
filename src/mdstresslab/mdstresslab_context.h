/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements.  See the NOTICE file
distributed with this work for additional information
regarding copyright ownership.  The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License.  You may obtain a copy of the License at

  http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied.  See the License for the
specific language governing permissions and limitations
under the License.
*/
#pragma once

#include <memory>
#include <string>
#include <iostream>
#include <streambuf>

#include "kim.h"   // MDStressLab++ Kim model wrapper

namespace exaStamp
{
  // State shared by mdstresslab_init and compute_stress_grid_mdstresslab: the KIM model,
  // loaded once, and the averaging domain.
  struct MDStressLabContext
  {
    std::string model;                // OpenKIM model name
    std::string weight = "hardy";     // MethodSphere weighting function: hardy or virial
    double radius = 0.0;              // averaging sphere radius, angstrom
    double influence_distance = 0.0;  // model influence distance, angstrom
    double displacement_margin = 0.0; // Piola: extra ghost thickness for displaced atoms, angstrom
    std::shared_ptr<Kim> kim;
    mutable bool dedr_checked = false;        // method dedr checked against projected on a cluster (first call)
    inline bool initialized() const { return kim != nullptr; }
    // atoms farther than this from a grid point do not contribute to its stress
    inline double halo() const { return radius + 2.0 * influence_distance; }
  };

  // MDStressLab++ reports its progress on std::cout; mute it unless verbose.
  class MDStressLabMuteStdout
  {
    struct NullBuf : public std::streambuf { int overflow(int c) override { return c; } };
    NullBuf m_null;
    std::streambuf* m_saved = nullptr;
  public:
    explicit MDStressLabMuteStdout(bool mute) { if( mute ) m_saved = std::cout.rdbuf( &m_null ); }
    ~MDStressLabMuteStdout() { if( m_saved != nullptr ) std::cout.rdbuf( m_saved ); }
    MDStressLabMuteStdout(const MDStressLabMuteStdout&) = delete;
    MDStressLabMuteStdout& operator=(const MDStressLabMuteStdout&) = delete;
  };
}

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

#include <onika/log.h>

#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

// Time series files of the analysis operators, slots stats_file / stats_append.
namespace exaStamp
{
  // Appends the lines "timestep,time,values" of one call to a CSV file, call it on one rank only.
  // First call of the run for this file: new file with a header, or, if append is set and the file exists, continues it
  // without its lines at or after timestep (a restart repeats them).
  inline void write_stats_lines( const char* caller, const std::string& filename, bool append, long timestep, double time
                               , const std::string& columns, const std::vector<std::string>& values )
  {
    static std::map<std::string,std::string> started; // file -> header, shared by all the operators of the simulation graph
    const std::string header = "timestep,time_ps," + columns;

    const auto it = started.find( filename );
    if( it == started.end() )
    {
      std::vector<std::string> kept;
      std::ifstream in;
      if( append ) in.open( filename );
      std::string line;
      if( in.is_open() && std::getline( in , line ) )
      {
        if( line != header ) exanb::fatal_error() << caller << ": cannot continue " << filename << ", its columns are different" << std::endl;
        while( std::getline( in , line ) )
        {
          std::istringstream iss( line );
          long t = 0;
          if( iss >> t && t < timestep ) kept.push_back( line );
        }
      }
      in.close();
      std::ofstream out( filename );
      out << header << "\n";
      for(const auto& l : kept) out << l << "\n";
      if( ! out ) exanb::fatal_error() << caller << ": cannot write " << filename << std::endl;
      started[ filename ] = header;
    }
    else if( it->second != header )
    {
      exanb::fatal_error() << caller << ": " << filename << " already receives other columns in this run, use another file" << std::endl;
    }

    char t[64];
    std::snprintf( t , sizeof(t) , "%ld,%.9g," , timestep , time );
    std::ofstream out( filename , std::ios::app );
    for(const auto& v : values) out << t << v << "\n";
    if( ! out ) exanb::fatal_error() << caller << ": cannot write " << filename << std::endl;
  }

  // one line per call
  inline void write_stats_line( const char* caller, const std::string& filename, bool append, long timestep, double time
                              , const std::string& columns, const std::string& values )
  {
    write_stats_lines( caller, filename, append, timestep, time, columns, { values } );
  }
}

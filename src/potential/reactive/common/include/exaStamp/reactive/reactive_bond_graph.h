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

// Local bond-graph environments of the reactive potentials (bond analysis, NMF pseudo-species concentrations).
// An atom's environment is its species and the species of its (up to) max_bonds strongest bonds above a bond order
// cutoff, e.g. C[HHNN]. Rows are numbered as in the HMX analysis scripts (2_bonds_to_graph.py, environment_rows):
//   for species i, for total coordination cn = 0 .. max_bonds, compositions (c_1 .. c_n) of cn, c_1 outermost,
//   c_n = remainder
// so that for 4 species and max_bonds 4 the 280 rows and their labels are those of the scripts.
// The graph file has one row per environment and one column per frame:
//   type t0 t1 ...        (ps)
//   C[] n00 n01 ...

#include <onika/memory/allocator.h>

#include <cstdint>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace exaStamp
{
  namespace reactive
  {
    struct BondEnvironmentTable
    {
      int nspecies = 0;
      int max_bonds = 4;
      int nenv = 0;                                   // environments per species
      std::vector<std::string> labels;                // [nspecies * nenv]
      onika::memory::CudaMMVector<int> code_to_env;   // composition code (base max_bonds+1, c_1 most significant) -> env index, -1 if cn > max_bonds

      inline int nrows() const { return nspecies * nenv; }

      inline void build( const std::vector<std::string>& names, int mb )
      {
        nspecies = int( names.size() );
        max_bonds = mb;
        labels.clear();
        std::vector< std::vector<int> > comps;
        std::vector<int> c( nspecies, 0 );
        // compositions of cn into nspecies parts, c_1 .. c_(n-1) nested increasing, c_n remainder
        auto rec = [&](auto&& self, int k, int left) -> void
        {
          if( k == nspecies - 1 ) { c[k] = left; comps.push_back( c ); return; }
          for(int v=0;v<=left;v++) { c[k] = v; self( self, k+1, left - v ); }
        };
        for(int cn=0;cn<=max_bonds;cn++) if( nspecies > 0 ) rec( rec, 0, cn );
        nenv = int( comps.size() );
        size_t ncodes = 1;
        for(int k=0;k<nspecies;k++) ncodes *= size_t( max_bonds + 1 );
        code_to_env.assign( ncodes, -1 );
        for(int e=0;e<nenv;e++) code_to_env[ code( comps[e].data() ) ] = e;
        for(int i=0;i<nspecies;i++)
          for(int e=0;e<nenv;e++)
          {
            std::string l = names[i] + "[";
            for(int j=0;j<nspecies;j++) for(int r=0;r<comps[e][j];r++) l += names[j];
            labels.push_back( l + "]" );
          }
      }
      inline size_t code( const int* counts ) const
      {
        size_t cd = 0;
        for(int k=0;k<nspecies;k++) cd = cd * size_t( max_bonds + 1 ) + size_t( counts[k] );
        return cd;
      }
    };

    // time series of environment counts (rank 0 holds the frames; every rank holds the labels)
    struct BondGraphData
    {
      std::vector<std::string> labels;
      std::vector<double> times;                      // ps
      std::vector< std::vector<double> > frames;      // [frame][row]
      onika::memory::CudaMMVector<int> env_row;       // last frame: row of each flat atom (ghosts included), -1 if not counted
      size_t n_atoms = 0;                             // flat atoms of the last frame
      long timestep = -1;                             // time step of the last frame
      bool started = false;                           // series started (shared by the operator instances of a run)
      double t0 = 0.0;                                // physical time of the first frame (ps)
    };

    // graph file (2_bonds_to_graph.py format)
    static inline void write_bond_graph_file( const std::string& fname, const BondGraphData& g )
    {
      std::ofstream out( fname );
      out << "type ";
      char buf[64];
      for(double t : g.times) { std::snprintf( buf, sizeof(buf), "%0.3f ", t ); out << buf; }
      out << "\n";
      for(size_t r=0;r<g.labels.size();r++)
      {
        out << g.labels[r] << ' ';
        for(const auto& f : g.frames) { std::snprintf( buf, sizeof(buf), "%lld ", static_cast<long long>( f[r] ) ); out << buf; }
        out << "\n";
      }
    }

    static inline bool read_bond_graph_file( const std::string& fname, BondGraphData& g )
    {
      std::ifstream in( fname );
      if( ! in ) return false;
      std::string line;
      if( ! std::getline( in, line ) ) return false;
      std::istringstream hs( line );
      std::string w;
      hs >> w;
      if( w != "type" ) return false;
      g.times.clear(); g.labels.clear(); g.frames.clear();
      double t;
      while( hs >> t ) g.times.push_back( t );
      g.frames.assign( g.times.size(), {} );
      while( std::getline( in, line ) )
      {
        std::istringstream ls( line );
        std::string label;
        if( ! ( ls >> label ) ) continue;
        g.labels.push_back( label );
        for(size_t f=0;f<g.times.size();f++) { double v = 0.0; ls >> v; g.frames[f].push_back( v ); }
      }
      return true;
    }
  }
}

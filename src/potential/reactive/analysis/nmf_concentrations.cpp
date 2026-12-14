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

// nmf_concentrations: pseudo-species concentrations C_1..C_k(t) by non-negative matrix factorisation of a bond-graph
// time series (rows: frames, columns: local bond environments), identical to the HMX analysis script
// 3_nmf_concentrations.py (sklearn NMF, init='random', random_state=seed, coordinate descent), for each k of ncomp.
// Input: the in-memory series of reaxff_bond_graph (bond_graph, e.g. in simulation_epilog), or a graph file
// (graph_file, standalone use without MD).
// Output (rank 0): <prefix>concentrations_<k>comp.dat ("t[ps] C1..Ck", %.6f as the script) and
// <prefix>nmf_basis_<k>comp.dat (environment composition of each component, the basis of nmf_project).

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>

#include <exaStamp/reactive/reactive_bond_graph.h>
#include <exaStamp/reactive/nmf.h>

#include <mpi.h>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  class NMFConcentrations : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                , mpi        , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( reactive::BondGraphData , bond_graph , INPUT , OPTIONAL , DocString{"time series of reaxff_bond_graph"} );
    ADD_SLOT( std::string             , graph_file , INPUT , std::string("") , DocString{"graph file to read instead of bond_graph"} );
    ADD_SLOT( std::vector<long>       , ncomp      , INPUT , std::vector<long>{2,3,4} , DocString{"numbers of components"} );
    ADD_SLOT( long                    , max_iter   , INPUT , 50000 );
    ADD_SLOT( double                  , tol        , INPUT , 1.0e-4 );
    ADD_SLOT( long                    , seed       , INPUT , 0 , DocString{"random_state of the initialisation"} );
    ADD_SLOT( std::string             , prefix     , INPUT , std::string("") , DocString{"output file prefix (directory and/or run tag)"} );

  public:
    inline bool is_sink() const override final { return true; }

    inline void execute() override final
    {
      int rank = 0; MPI_Comm_rank( *mpi, &rank );
      if( rank != 0 ) return;
      reactive::BondGraphData file_graph;
      const reactive::BondGraphData* g = nullptr;
      if( ! graph_file->empty() )
      {
        if( ! reactive::read_bond_graph_file( *graph_file, file_graph ) ) fatal_error() << "nmf_concentrations: cannot read " << *graph_file << std::endl;
        g = &file_graph;
      }
      else if( bond_graph.has_value() ) g = bond_graph.get_pointer();
      else fatal_error() << "nmf_concentrations: no bond_graph and no graph_file" << std::endl;

      const size_t m = g->frames.size(), n = g->labels.size();
      if( m == 0 || n == 0 ) { lout << "nmf_concentrations: empty bond graph, nothing done" << std::endl; return; }
      nmf::Matrix X( m, n );
      for(size_t i=0;i<m;i++) for(size_t j=0;j<n;j++) X(i,j) = g->frames[i][j];

      for(long k : *ncomp)
      {
        if( k < 1 || k > nmf::kMaxComp ) fatal_error() << "nmf_concentrations: ncomp must be in 1.." << nmf::kMaxComp << std::endl;
        const auto t0 = std::chrono::steady_clock::now();
        const nmf::NMFResult r = nmf::fit( X, int(k), uint32_t(*seed), int(*max_iter), *tol );
        nmf::Matrix C, B;
        nmf::concentrations( r, C, B );
        const double dt = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();

        const std::string cname = *prefix + "concentrations_" + std::to_string(k) + "comp.dat";
        FILE* fp = std::fopen( cname.c_str(), "w" );
        if( fp == nullptr ) fatal_error() << "nmf_concentrations: cannot open " << cname << std::endl;
        std::fprintf( fp, "# t[ps]" );
        for(long c=0;c<k;c++) std::fprintf( fp, " C%ld", c+1 );
        std::fprintf( fp, "\n" );
        for(size_t i=0;i<m;i++)
        {
          std::fprintf( fp, "%.6f", g->times[i] );
          for(long c=0;c<k;c++) std::fprintf( fp, " %.6f", C(i,c) );
          std::fprintf( fp, "\n" );
        }
        std::fclose( fp );
        nmf::write_basis_file( *prefix + "nmf_basis_" + std::to_string(k) + "comp.dat", g->labels, B );
        lout << "nmf_concentrations: " << k << " components, " << m << " frames x " << n << " environments, "
             << r.n_iter << " iterations" << ( r.n_iter >= *max_iter ? " (max_iter reached)" : "" ) << ", " << dt << " s -> " << cname << std::endl;
      }
    }
  };

  ONIKA_AUTORUN_INIT(nmf_concentrations)
  {
    OperatorNodeFactory::instance()->register_factory( "nmf_concentrations", make_simple_operator<NMFConcentrations> );
  }
}

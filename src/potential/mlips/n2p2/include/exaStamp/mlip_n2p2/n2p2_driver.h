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

// Host driver of the n2p2 kernels (n2p2_kernels.h): central atoms cut into chunks that fit the memory budget, the
// three stages per chunk.

#include <exaStamp/mlip_n2p2/n2p2_kernels.h>

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_error.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>

namespace exaStamp
{
  namespace mlip_n2p2
  {
    // forces, per-atom energies and virials added into out. gpu: the kernels run on the GPU (bv / out device
    // addressable); mem_gb: budget of the per-chunk buffers; pec: launcher (mlip_onika_launch.h)
    template<class LaunchT>
    inline void n2p2_onika_compute( const N2p2Tables& T, N2p2Buffers& buf, const mlip_utils::BondsView& bv, mlip_utils::OutputsView& out,
                                    bool gpu, double mem_gb, const LaunchT& pec )
    {
      using namespace n2p2_onika;
      const int n_central = bv.n_central;
      if( n_central <= 0 ) return;
      const N2p2View tv = make_view( T );
      const size_t per_atom = size_t( T.nsf_max ) + 2 * size_t( T.nhid_max );
      const double budget = ( mem_gb > 0 ? mem_gb : 1.0 ) * 1e9 / 8.0;
      const int chunk = std::max( 1 , std::min( n_central , int( std::min( budget / double(per_atom) , 2.0e9 ) ) ) );
      buf.G.resize( size_t( T.nsf_max ) * chunk );
      buf.H.resize( 2 * size_t( T.nhid_max ) * chunk );
      N2p2Chunk ch;
      ch.order = bv.central_atoms;
      ch.G = buf.G.data();
      ch.H = buf.H.data();

      // N2P2_PROF=1: cumulative stage wall times (host, synchronous launches) printed to stderr after each call
      static const bool prof = std::getenv( "N2P2_PROF" ) != nullptr;
      static double tprof[3] = { 0.0, 0.0, 0.0 };
      using clk = std::chrono::steady_clock;
      auto t0 = clk::now();
      auto lap = [&](int k) { if( !prof ) return; if( gpu ) ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() ); const auto t1 = clk::now(); tprof[k] += std::chrono::duration<double>( t1 - t0 ).count(); t0 = t1; };
      for(int c0=0;c0<n_central;c0+=chunk)
      {
        const int nc = std::min( chunk , n_central - c0 );
        ch.c0 = c0;
        if( gpu ) pec.block( nc , SymFuncFunctor<false>{ tv, bv, ch } , "n2p2_symfunc" );
        else pec.flat( nc , SymFuncFunctor<true>{ tv, bv, ch } , "n2p2_symfunc" );
        lap(0);
        pec.flat( nc , NetworkFunctor{ tv, bv, ch, out } , "n2p2_network" );
        lap(1);
        if( gpu ) pec.block( nc , ForcesFunctor<false>{ tv, bv, ch, out } , "n2p2_forces" );
        else pec.flat( nc , ForcesFunctor<true>{ tv, bv, ch, out } , "n2p2_forces" );
        lap(2);
      }
      if( prof ) std::fprintf( stderr, "N2P2_PROF symfunc %.3f s network %.3f s forces %.3f s\n", tprof[0], tprof[1], tprof[2] );
      if( gpu ) ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() );
    }
  }
}

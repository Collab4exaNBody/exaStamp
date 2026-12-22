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

// Host tables of the register-resident PACE GPU kernels (pace_gpu.h): single-element models whose shape (lmax, nradmax,
// nradbase) fits a compiled shape LM >= lmax, NR >= nradmax, NB >= nradbase. Dense per-atom orderings:
//   W dense position of a rank-1 source k: k; of a source (n, l, m >= 0): NB + 2 (lmh(l, m) NR + n) (+1: imaginary part)
//   radial table [nint+1][PaceRow::SIZE] (pace_gpu_bond.h): spline coefficients of R_nl, g_k and the core repulsion, zero
//   outside the model
// PaceGpuWork: radial table and per-chunk arrays of these kernels, in device memory (EllBuffer)

#include <exaStamp/mlip_utils/ace/ace_tables.h>
#include <exaStamp/mlip_utils/mlip_ylm.h>
#include <exaStamp/ell_neighbors.h>
#include "pace_gpu_bond.h"
#include "pace_gpu_readout.h"

#include <onika/memory/allocator.h>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

namespace exaStamp
{
  namespace pace_gpu
  {
    struct PaceGpuTables
    {
      bool built = false;          // build attempted
      bool ok = false;             // the model fits shape (LM, NR, NB)
      int LM = 0, NR = 0, NB = 0;
      std::string why;             // reason when not ok
      onika::memory::CudaMMVector<int> qmap;     // [NR][nlh(LM)] local source of (n, lm), -1: none
      onika::memory::CudaMMVector<int> q1map;    // [NB] local rank-1 source of k, -1: none
      onika::memory::CudaMMVector<int> wmap;     // [NW] dense W position -> local source, -1: zero
      onika::memory::CudaMMVector<double> wnorm;   // [NW] norm N_lm of a dense W position (rank 1: 1)
      onika::memory::CudaMMVector<double> norm;    // [nlh(LM)] N_lm
      PaceReadoutTables readout;   // regrouped products (pace_gpu_readout.h), host copy
      std::vector<double> rtab;    // radial table, host copy (freed once on the device)
    };

    struct PaceGpuWork
    {
      EllBuffer<double> rtab;
      EllBuffer<double> A, W, C, G, H;   // as mlip_ace::AceBuffers
      PaceReadoutWork readout;
      bool ready = false;                // tables uploaded
      inline void upload( std::vector<double>& h, const PaceReadoutTables& r )
      {
        if( ready ) return;
        PaceReadoutWork::copy( rtab , h );
        if( r.ok ) readout.upload( r );
        std::vector<double>().swap( h );
        ready = true;
      }
    };

    // coefficients of the radial table (see pace_gpu_bond.h)
    template<int LM, int NR, int NB>
    inline void fill_pace_rtab( const mlip_ace::AceTables& T, const mlip_ace::AceBond& b, std::vector<double>& rtab )
    {
      using Row = PaceRow<LM,NR,NB>;
      const double* base = T.pool.data() + b.bspl;    // [nint+1][nbase][4]
      const double* c = T.pool.data() + b.crad;       // [nrad (lb+1)][nbase]
      rtab.assign( size_t( b.nint + 1 ) * Row::SIZE , 0.0 );
#     pragma omp parallel for schedule(static)
      for(int k=0;k<=b.nint;k++)
      {
        double* row = rtab.data() + size_t(k) * Row::SIZE;
        const double* bs = base + size_t(k) * b.nbase * 4;
        for(int n=0;n<b.nrad;n++) for(int l=0;l<=b.lb;l++) for(int g=0;g<b.nbase;g++)
        {
          const double cg = c[ size_t( n * ( b.lb + 1 ) + l ) * b.nbase + g ];
          for(int p=0;p<4;p++) row[ Row::R(l,n) + p ] += cg * bs[ 4 * g + p ];
        }
        for(int p=0;p<4*b.nbase;p++) row[ Row::BASE + p ] = bs[p];
        if( b.hspl >= 0 ) for(int p=0;p<4;p++) row[ Row::CORE + p ] = T.pool[ b.hspl + size_t(k) * 4 + p ];
      }
    }

    // shape compiled in pace_gpu.h (PACE_GPU_SHAPES)
    template<int LM, int NR, int NB>
    inline bool build_pace_gpu_tables( const mlip_ace::AceTables& T, PaceGpuTables& F )
    {
      using mlip_utils::lmh;
      F.built = true; F.ok = false; F.LM = LM; F.NR = NR; F.NB = NB;
      if( T.nel != 1 ) { F.why = "more than one element"; return false; }
      if( T.analytic ) { F.why = "analytic radial functions"; return false; }
      const mlip_ace::AceBond& b = T.bonds[0];
      if( b.lb > LM || b.nrad > NR || b.nbase > NB ) { F.why = "model shape larger than the compiled shapes"; return false; }
      const int nlh = ( LM + 1 ) * ( LM + 2 ) / 2;
      const int NW = NB + 2 * NR * nlh;
      F.qmap.assign( size_t(NR) * nlh , -1 );
      F.q1map.assign( NB , -1 );
      F.wmap.assign( NW , -1 );
      const int s0 = T.src0[0], ns = T.src0[1] - s0;
      for(int q=0;q<ns;q++)
      {
        const int sq = s0 + q;
        if( T.src_nu[sq] != 0 ) { F.why = "unexpected source element"; return false; }
        if( T.src_kind[sq] == 0 )
        {
          const int k = T.src_r[sq];
          if( k < 0 || k >= NB || F.q1map[k] >= 0 ) { F.why = "rank-1 source out of the shape"; return false; }
          F.q1map[k] = q;
          F.wmap[k] = q;
        }
        else
        {
          const int rr = T.src_r[sq], n = rr / ( b.lb + 1 ), l = rr % ( b.lb + 1 ), lm = T.src_lm[sq];
          const int m = lm - l * ( l + 1 ) / 2;
          if( n >= NR || l > LM || m < 0 || m > l || F.qmap[ size_t(n) * nlh + lm ] >= 0 ) { F.why = "source out of the shape"; return false; }
          F.qmap[ size_t(n) * nlh + lm ] = q;
          F.wmap[ NB + 2 * ( lm * NR + n ) ] = q;
          F.wmap[ NB + 2 * ( lm * NR + n ) + 1 ] = q;
        }
      }
      // norms N_mm = prod a_kk, N_lm = a_lm N_{l-1,m}; the recurrence of mlip_ylm.h must be the one of pace_gpu_bond.h
      F.norm.assign( nlh , 1.0 );
      for(int l=1;l<=T.lmax;l++) for(int m=0;m<=l;m++)
      {
        const double a = T.ylm_a[ lmh(l,m) ];
        F.norm[ lmh(l,m) ] = a * ( m == l ? F.norm[ lmh(l-1,l-1) ] : F.norm[ lmh(l-1,m) ] );
        if( l - m >= 2 && std::abs( T.ylm_b[ lmh(l,m) ] - a * T.ylm_a[ lmh(l-1,m) ] * pace_cq(l,m) ) > 1e-12 ) { F.why = "unexpected Y_lm recurrence"; return false; }
      }
      F.wnorm.assign( NW , 1.0 );
      for(int lm=0;lm<nlh;lm++) for(int p=0;p<2*NR;p++) F.wnorm[ NB + 2 * lm * NR + p ] = F.norm[lm];
      fill_pace_rtab<LM,NR,NB>( T, b, F.rtab );
      build_pace_readout_tables( T, NB + NR * nlh, F.readout );
      F.ok = true;
      return true;
    }
  }
}

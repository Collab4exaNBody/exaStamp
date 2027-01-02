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

// Readout of the PACE GPU kernels (densities, energy, dE/dA): a block of 64 threads per atom, the sources A and their
// adjoints W of the atom in shared memory (a few KB), the threads sharing the products. The one-thread-per-atom walk of
// the product tree (ReadoutFunctor of ace_kernels.h) keeps 8 KB of channels per thread in global memory: 0.5 MB per wave,
// far more than the L2 cache for all the waves in flight.
//
// The monomials of the model (AceTables nodes) are regrouped as
//   rank <= 3: P_ab (c_ab + sum_c c_abc A_c), P_ab = A_a A_b a pair shared by several monomials (chosen greedily: most
//              uncovered monomials first), rank 1 and 2 being the c_ab term (b = 1 for rank 1)
//   rank 4 .. kPaceMaxHigh: one by one
// in rows of 64 entries, a thread per entry, sorted by number of leaves (rank): a row is padded to its longest entry with
// the constant source 1 and zero coefficients, so that all threads run the same loop.
// A factor is encoded as source index, + kPaceConj for its complex conjugate; the signs of the m < 0 channels are in the
// coefficients.

#include <exaStamp/mlip_utils/ace/ace_kernels.h>
#include <exaStamp/ell_neighbors.h>

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_error.h>
#include <onika/parallel/block_parallel_for.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <map>
#include <queue>
#include <string>
#include <type_traits>
#include <vector>

namespace exaStamp
{
  namespace pace_gpu
  {
    static constexpr int kPaceRow = 64;                // entries per row = threads per block
    static constexpr uint16_t kPaceConj = 0x8000;
    static constexpr int kPaceMaxHigh = 8;             // largest rank

    // host tables; NS: source slots of the kernel (slot NS holds the constant 1)
    struct PaceReadoutTables
    {
      bool ok = false;
      std::string why;
      int NS = 0, np = 0;                   // np: densities
      int npair = 0, nleaf = 0, nhigh = 0;  // before padding (information)
      int max_rank = 0;                     // of the monomials taken one by one
      std::vector<uint16_t> pair_f;         // [row][2][64] factors a, b
      std::vector<double> pair_c;           // [row][np][64]
      std::vector<int> pair_row;            // [row][2] first leaf line, number of leaf lines
      std::vector<uint16_t> leaf_f;         // [line][64]
      std::vector<double> leaf_c;           // [line][np][64]
      std::vector<uint16_t> high_f;         // [row][kPaceMaxHigh][64]
      std::vector<double> high_c;           // [row][np][64]
      std::vector<int> high_rank;           // [row]
    };

    inline void build_pace_readout_tables( const mlip_ace::AceTables& T, int NS, PaceReadoutTables& F )
    {
      F = PaceReadoutTables{};
      F.NS = NS; F.np = T.ndens;
      const int np = F.np;
      if( T.nel != 1 ) { F.why = "more than one element"; return; }
      if( np > 2 ) { F.why = "more than two densities"; return; }
      if( T.src0[1] - T.src0[0] > NS || NS >= int(kPaceConj) ) { F.why = "too many sources"; return; }
      const uint16_t ONE = uint16_t(NS);
      using Coef = std::array<double,2>;
      struct Mono { std::vector<uint16_t> f; Coef c; };
      std::vector<Mono> low, high;
      std::map< std::array<uint16_t,2> , Coef > pairs;
      // monomials from the prefix tree
      std::vector<int> path;
      for(int n=T.no0[0];n<T.no0[1];n++)
      {
        const int d = T.node_depth[n];
        path.resize( d ); path[d-1] = T.node_ch[n];
        Coef c = { 0.0, 0.0 };
        bool zero = true;
        for(int p=0;p<np;p++) { c[p] = T.node_coef[ size_t(n) * np + p ]; zero = zero && c[p] == 0.0; }
        if( zero ) continue;
        Mono m;
        for(int ch : path)
        {
          const int tr = T.ch_tr[ T.ch0[0] + ch ];
          m.f.push_back( uint16_t( T.ch_src[ T.ch0[0] + ch ] ) | ( tr == 0 ? uint16_t(0) : kPaceConj ) );
          if( tr < 0 ) for(double& v : c) v = -v;
        }
        m.c = c;
        std::sort( m.f.begin(), m.f.end() );
        if( d > kPaceMaxHigh ) { F.why = "rank larger than " + std::to_string( kPaceMaxHigh ); return; }
        if( d <= 2 )
        {
          Coef& e = pairs[ { m.f[0] , d == 2 ? m.f[1] : ONE } ];
          for(int p=0;p<np;p++) e[p] += c[p];
        }
        else if( d == 3 ) low.push_back( m );
        else high.push_back( m );
      }
      // greedy choice of the shared pair of the rank-3 monomials
      using Pair = std::array<uint16_t,2>;
      std::map< Pair , std::vector<int> > users;
      static constexpr int A[3] = { 0, 0, 1 }, B[3] = { 1, 2, 2 }, C[3] = { 2, 1, 0 };
      for(size_t i=0;i<low.size();i++) for(int s=0;s<3;s++)
      {
        auto& u = users[ Pair{ low[i].f[A[s]] , low[i].f[B[s]] } ];
        if( u.empty() || u.back() != int(i) ) u.push_back( int(i) );
      }
      std::vector<bool> done( low.size() , false );
      std::map< Pair , std::vector<std::pair<uint16_t,Coef>> > leaves;
      for(const auto& p : pairs) leaves[p.first];
      std::priority_queue< std::pair<int,Pair> > heap;
      for(const auto& u : users) heap.push( { int(u.second.size()) , u.first } );
      while( !heap.empty() )
      {
        const auto [ n , p ] = heap.top(); heap.pop();
        int left = 0;
        for(int i : users[p]) left += done[i] ? 0 : 1;
        if( left == 0 ) continue;
        if( left < n ) { heap.push( { left , p } ); continue; }
        for(int i : users[p]) if( !done[i] )
        {
          done[i] = true;
          for(int s=0;s<3;s++) if( low[i].f[A[s]] == p[0] && low[i].f[B[s]] == p[1] ) { leaves[p].push_back( { low[i].f[C[s]] , low[i].c } ); break; }
        }
      }
      // rows of pairs
      std::vector< std::pair<Pair,int> > order;
      for(const auto& l : leaves) { order.push_back( { l.first , int(l.second.size()) } ); F.nleaf += int(l.second.size()); }
      std::stable_sort( order.begin(), order.end(), [](const auto& a, const auto& b) { return a.second > b.second; } );
      F.npair = int( order.size() );
      const int R = kPaceRow;
      for(int r=0;r*R<F.npair;r++)
      {
        const int nl = order[r*R].second, l0 = int( F.leaf_f.size() ) / R;
        F.pair_row.push_back( l0 ); F.pair_row.push_back( nl );
        F.pair_f.resize( F.pair_f.size() + 2 * R , ONE );
        F.pair_c.resize( F.pair_c.size() + np * R , 0.0 );
        F.leaf_f.resize( F.leaf_f.size() + size_t(nl) * R , ONE );
        F.leaf_c.resize( F.leaf_c.size() + size_t(nl) * np * R , 0.0 );
        for(int s=0;s<R && r*R+s<F.npair;s++)
        {
          const Pair& p = order[r*R+s].first;
          F.pair_f[ size_t(r) * 2 * R + s ] = p[0];
          F.pair_f[ size_t(r) * 2 * R + R + s ] = p[1];
          const auto it = pairs.find( p );
          if( it != pairs.end() ) for(int q=0;q<np;q++) F.pair_c[ ( size_t(r) * np + q ) * R + s ] = it->second[q];
          const auto& lv = leaves[p];
          for(size_t l=0;l<lv.size();l++)
          {
            F.leaf_f[ ( l0 + l ) * R + s ] = lv[l].first;
            for(int q=0;q<np;q++) F.leaf_c[ ( ( l0 + l ) * np + q ) * R + s ] = lv[l].second[q];
          }
        }
      }
      // rows of higher ranks
      std::stable_sort( high.begin(), high.end(), [](const Mono& a, const Mono& b) { return a.f.size() > b.f.size(); } );
      F.nhigh = int( high.size() );
      F.max_rank = high.empty() ? 0 : int( high[0].f.size() );
      for(int r=0;r*R<F.nhigh;r++)
      {
        F.high_rank.push_back( int( high[r*R].f.size() ) );
        F.high_f.resize( F.high_f.size() + kPaceMaxHigh * R , ONE );
        F.high_c.resize( F.high_c.size() + np * R , 0.0 );
        for(int s=0;s<R && r*R+s<F.nhigh;s++)
        {
          const Mono& m = high[r*R+s];
          for(size_t t=0;t<m.f.size();t++) F.high_f[ ( size_t(r) * kPaceMaxHigh + t ) * R + s ] = m.f[t];
          for(int q=0;q<np;q++) F.high_c[ ( size_t(r) * np + q ) * R + s ] = m.c[q];
        }
      }
      F.ok = true;
    }

    // device copy
    struct PaceReadoutWork
    {
      EllBuffer<uint16_t> pair_f, leaf_f, high_f;
      EllBuffer<double> pair_c, leaf_c, high_c;
      EllBuffer<int> pair_row, high_rank;
      template<class T> static inline void copy( EllBuffer<T>& d, const std::vector<T>& h )
      {
        d.reserve( std::max( size_t(1) , h.size() ) , true );
        if( h.empty() ) return;
#       ifdef ONIKA_CUDA_VERSION
        ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( d.data() , h.data() , h.size() * sizeof(T) , 0 ) );
        ONIKA_CU_CHECK_ERRORS( ONIKA_CU_STREAM_SYNCHRONIZE( 0 ) );
#       else
        std::memcpy( d.data() , h.data() , h.size() * sizeof(T) );
#       endif
      }
      inline void upload( const PaceReadoutTables& F )
      {
        copy( pair_f , F.pair_f ); copy( leaf_f , F.leaf_f ); copy( high_f , F.high_f );
        copy( pair_c , F.pair_c ); copy( leaf_c , F.leaf_c ); copy( high_c , F.high_c );
        copy( pair_row , F.pair_row ); copy( high_rank , F.high_rank );
      }
    };

    struct PaceReadoutView
    {
      const uint16_t *pair_f = nullptr, *leaf_f = nullptr, *high_f = nullptr;
      const double *pair_c = nullptr, *leaf_c = nullptr, *high_c = nullptr;
      const int *pair_row = nullptr, *high_rank = nullptr;
      int npair_row = 0, nhigh_row = 0;
    };

    // factor from the shared sources; adjoint (gr, gi) of a factor, dE = Re( g dA ), added to the shared dE/d(re, im) of its source
    ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void pace_factor( const double* A, uint16_t f, double& re, double& im )
    {
      const int q = f & ( kPaceConj - 1 );
      const double v = A[2*q+1];
      re = A[2*q];
      im = ( f & kPaceConj ) ? -v : v;
    }
    ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void pace_adjoint( double* W, uint16_t f, double gr, double gi )
    {
      const int q = f & ( kPaceConj - 1 );
      const double v = ( f & kPaceConj ) ? gi : -gi;
      ONIKA_CU_ATOMIC_ADD( W[2*q] , gr );
      ONIKA_CU_ATOMIC_ADD( W[2*q+1] , v );
    }

    // product of the D factors of a rank-D monomial; with adjoints: theta times the products of the others
    template<int D>
    ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) double pace_high_value( const double* A, const uint16_t* f )
    {
      double pr, pi;
      pace_factor( A , f[0] , pr , pi );
#     pragma unroll
      for(int t=1;t<D;t++)
      {
        double r, i;
        pace_factor( A , f[t*kPaceRow] , r , i );
        const double a = pr * r - pi * i;
        pi = pr * i + pi * r; pr = a;
      }
      return pr;
    }
    template<int D>
    ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void pace_high_adjoint( const double* A, double* W, const uint16_t* f, double theta )
    {
      double r[D], i[D], pr[D], pi[D];      // factors, products of the factors before t times theta
      double cr = theta, ci = 0.0;
#     pragma unroll
      for(int t=0;t<D;t++)
      {
        pace_factor( A , f[t*kPaceRow] , r[t] , i[t] );
        pr[t] = cr; pi[t] = ci;
        const double a = cr * r[t] - ci * i[t];
        ci = cr * i[t] + ci * r[t]; cr = a;
      }
      double sr = 1.0, si = 0.0;            // product of the factors after t
#     pragma unroll
      for(int u=0;u<D;u++)
      {
        const int t = D - 1 - u;
        pace_adjoint( W , f[t*kPaceRow] , pr[t] * sr - pi[t] * si , pr[t] * si + pi[t] * sr );
        const double a = sr * r[t] - si * i[t];
        si = sr * i[t] + si * r[t]; sr = a;
      }
    }

    // f( integral_constant D ) for the rank D = d of a row, 4 <= d <= MR
    template<int D, int MR, class F>
    ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void pace_for_rank( int d, const F& f )
    {
      if constexpr ( D < MR ) { if( d == D ) f( std::integral_constant<int,D>{} ); else pace_for_rank<D+1,MR>( d , f ); }
      else f( std::integral_constant<int,MR>{} );
    }

    // MR: largest rank of the model (the registers of the largest compiled rank are paid by every model)
    template<int NS, int NP, int MR>
    struct PaceReadoutFunctor
    {
      mlip_ace::AceView t;
      mlip_utils::BondsView bv;
      mlip_ace::ace_onika::ChunkView ch;
      mlip_utils::OutputsView out;
      PaceReadoutView rv;
      int c0 = 0;

      ONIKA_HOST_DEVICE_FUNC inline __attribute__((always_inline)) void operator () ( size_t a ) const
      {
        static constexpr int R = kPaceRow, N2 = 2 * ( NS + 1 );
        static_assert( N2 >= NP * R );
        const int B = ONIKA_CU_BLOCK_SIZE, tid = ONIKA_CU_THREAD_IDX;
        const int i = ch.order[c0+a], mu = 0;
        const int ns = t.src0[1] - t.src0[0];
        ONIKA_CU_BLOCK_SHARED double shm[2*N2+NP];
        double* A = shm;                // sources (re, im), slot NS: 1
        double* W = shm + N2;           // dE/d(re, im); first the densities of each thread
        double* sw = shm + 2 * N2;      // dE/d(rho)
        for(int q=tid;q<=NS;q+=B)
        {
          const bool in = q < ns;
          A[2*q] = in ? ch.Are[ch.ia(q,a)] : ( q == NS ? 1.0 : 0.0 );
          A[2*q+1] = in ? ch.Aim[ch.ia(q,a)] : 0.0;
        }
        for(int p=tid;p<NP*R;p+=B) W[p] = 0.0;
        ONIKA_CU_BLOCK_SYNC();
        // densities
        double rho[NP];
        for(int p=0;p<NP;p++) rho[p] = 0.0;
        for(int s=tid;s<R;s+=B)
        {
          for(int r=0;r<rv.npair_row;r++)
          {
            double ar, ai, br, bi, sr[NP], si[NP];
            pace_factor( A , rv.pair_f[ size_t(r)*2*R + s ] , ar , ai );
            pace_factor( A , rv.pair_f[ size_t(r)*2*R + R + s ] , br , bi );
            const double pr = ar * br - ai * bi, pi = ar * bi + ai * br;
            for(int p=0;p<NP;p++) { sr[p] = rv.pair_c[ ( size_t(r)*NP + p ) * R + s ]; si[p] = 0.0; }
            const int l0 = rv.pair_row[2*r], l1 = l0 + rv.pair_row[2*r+1];
            for(int l=l0;l<l1;l++)
            {
              double cr, ci;
              pace_factor( A , rv.leaf_f[ size_t(l)*R + s ] , cr , ci );
              for(int p=0;p<NP;p++) { const double c = rv.leaf_c[ ( size_t(l)*NP + p ) * R + s ]; sr[p] += c * cr; si[p] += c * ci; }
            }
            for(int p=0;p<NP;p++) rho[p] += pr * sr[p] - pi * si[p];
          }
          for(int r=0;r<rv.nhigh_row;r++)
          {
            const uint16_t* f = rv.high_f + size_t(r)*kPaceMaxHigh*R + s;
            const int d = rv.high_rank[r];
            double v = 0.0;
            pace_for_rank<4,MR>( d , [&]( auto D ) __attribute__((always_inline)) { v = pace_high_value<decltype(D)::value>( A , f ); } );
            for(int p=0;p<NP;p++) rho[p] += rv.high_c[ ( size_t(r)*NP + p ) * R + s ] * v;
          }
        }
        for(int p=0;p<NP;p++) W[p*R+tid] = rho[p];
        ONIKA_CU_BLOCK_SYNC();
        if( tid == 0 )
        {
          double rs[mlip_ace::kAceMaxDens], w[mlip_ace::kAceMaxDens], dhc = 0.0;
          for(int p=0;p<NP;p++) { double v = 0.0; for(int x=0;x<B;x++) v += W[p*R+x]; rs[p] = v; }
          const double e = mlip_ace::ace_onika::ace_energy( t, mu, rs, t.has_core ? ch.Hc[a] : 0.0, w, dhc );
          if( t.has_core ) ch.Hd[a] = dhc;
          if( out.energy_atom != nullptr ) out.energy_atom[i] += t.e0[mu] + e;
          if( NP == 1 && rs[0] >= t.rho_lim[mu] ) ONIKA_CU_ATOMIC_ADD( ch.flags[0] , 1 );
          for(int p=0;p<NP;p++) sw[p] = w[p];
        }
        ONIKA_CU_BLOCK_SYNC();
        for(int q=tid;q<N2;q+=B) W[q] = 0.0;
        double w[NP];
        for(int p=0;p<NP;p++) w[p] = sw[p];
        ONIKA_CU_BLOCK_SYNC();
        // adjoints
        for(int s=tid;s<R;s+=B)
        {
          for(int r=0;r<rv.npair_row;r++)
          {
            const uint16_t fa = rv.pair_f[ size_t(r)*2*R + s ], fb = rv.pair_f[ size_t(r)*2*R + R + s ];
            double ar, ai, br, bi, tr = 0.0, ti = 0.0;
            pace_factor( A , fa , ar , ai );
            pace_factor( A , fb , br , bi );
            const double pr = ar * br - ai * bi, pi = ar * bi + ai * br;
            for(int p=0;p<NP;p++) tr += w[p] * rv.pair_c[ ( size_t(r)*NP + p ) * R + s ];
            const int l0 = rv.pair_row[2*r], l1 = l0 + rv.pair_row[2*r+1];
            for(int l=l0;l<l1;l++)
            {
              const uint16_t fc = rv.leaf_f[ size_t(l)*R + s ];
              double cr, ci, th = 0.0;
              pace_factor( A , fc , cr , ci );
              for(int p=0;p<NP;p++) th += w[p] * rv.leaf_c[ ( size_t(l)*NP + p ) * R + s ];
              tr += th * cr; ti += th * ci;
              pace_adjoint( W , fc , th * pr , th * pi );
            }
            pace_adjoint( W , fa , tr * br - ti * bi , tr * bi + ti * br );
            pace_adjoint( W , fb , tr * ar - ti * ai , tr * ai + ti * ar );
          }
          for(int r=0;r<rv.nhigh_row;r++)
          {
            const uint16_t* f = rv.high_f + size_t(r)*kPaceMaxHigh*R + s;
            const int d = rv.high_rank[r];
            double th = 0.0;
            for(int p=0;p<NP;p++) th += w[p] * rv.high_c[ ( size_t(r)*NP + p ) * R + s ];
            pace_for_rank<4,MR>( d , [&]( auto D ) __attribute__((always_inline)) { pace_high_adjoint<decltype(D)::value>( A , W , f , th ); } );
          }
        }
        ONIKA_CU_BLOCK_SYNC();
        for(int q=tid;q<ns;q+=B) { ch.Wre[ch.ia(q,a)] = W[2*q]; ch.Wim[ch.ia(q,a)] = W[2*q+1]; }
      }
    };
  }
}

namespace onika
{
  namespace parallel
  {
    template<int NS, int NP, int MR> struct BlockParallelForFunctorTraits< exaStamp::pace_gpu::PaceReadoutFunctor<NS,NP,MR> > { static inline constexpr bool CudaCompatible = true; };
  }
}

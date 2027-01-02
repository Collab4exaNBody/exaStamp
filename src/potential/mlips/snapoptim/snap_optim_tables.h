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

// Constant tables of the optimized SNAP force kernel (snap_force_optim), built once on the host from the
// SNAP configuration (exaNBody md/snap: Clebsch-Gordan coefficients, index blocks, per-species coefficients).
//
// Notations (2J = twojmax):
//  - level j in [0,2J] holds the (j+1)x(j+1) complex elements u_j(ma,mb), row-major (row mb, column ma),
//    starting at ulevel_offset(j) in the flat array of all levels (size ulevel_offset(2J+1));
//  - by symmetry u_j(j-ma,j-mb) = (-1)^(ma+mb) conj(u_j(ma,mb)), so only the "half" elements matter for the
//    forces: rows mb < j/2, plus, for even j, the first j/2+1 elements of the middle row mb = j/2. Within a
//    level they are the first half_count(j) row-major elements, at half_offset(j)+e in the half arrays;
//  - the adjoint Y (dE/dU) is stored on half elements only.
//
// The Y contraction is a sparse bilinear form of Utot: Y[h] = sum_t c_t * Utot[u1_t] * Utot[u2_t] (complex
// products, no conjugation). The bispectrum coefficients (beta), the Clebsch-Gordan products, the multiplicity
// factors and the normalisation are all folded into c_t at initialisation, per species. Terms are sorted by
// target h and split into chunks of YTermChunkSize terms (padded with zero terms), the unit of work of a GPU
// thread. Terms are stored slot-major (slot s of chunk c at s*n_ychunks+c), so that the threads of a warp,
// working on consecutive chunks, read consecutive addresses.
//
// Recursion recipe of the half elements: u_j(ma,mb) = conj(a) * A + conj(b) * B with A, B two elements of level
// j-1. These are read from the stored half elements of level j-1 (rows mb < (j-1)/2, and the first half of the
// middle row), the others being deduced by symmetry. Each source is described by its index in the stored half
// level and two real multipliers (real and imaginary part), which include sqrt(p/q), the sign of the b term and
// the conjugation / sign of the symmetry: A = ( ca_r * src_r , ca_i * src_i ). Absent sources have multipliers 0.

#include <onika/memory/allocator.h>
#include <onika/cuda/cuda.h>
#include <md/snap/sna.h>
#include <exaStamp/ell_neighbors.h>

#include <iterator>
#include <vector>
#include <map>
#include <tuple>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <cstring>
#include <cstdlib>
#include <iostream>
#include <type_traits>

namespace exaStamp
{
  namespace snap_optim
  {

    ONIKA_HOST_DEVICE_FUNC inline constexpr int ulevel_offset(int j) { return ( j * (j+1) * (2*j+1) ) / 6; } // sum_{k<j} (k+1)^2
    ONIKA_HOST_DEVICE_FUNC inline constexpr int half_count(int j) { return ( (j+1)/2 ) * (j+1) + ( (j%2==0) ? (j/2+1) : 0 ); }
    ONIKA_HOST_DEVICE_FUNC inline constexpr int direct_count(int j) { return ( j/2 + 1 ) * (j+1); } // rows mb <= j/2, computed by the recursion
    ONIKA_HOST_DEVICE_FUNC inline constexpr int half_offset(int j) { int s=0; for(int k=0;k<j;k++) s+=half_count(k); return s; }
    ONIKA_HOST_DEVICE_FUNC inline constexpr int utot_size(int twoj) { return ulevel_offset(twoj+1); }
    ONIKA_HOST_DEVICE_FUNC inline constexpr int half_size(int twoj) { return half_offset(twoj+1); }

    // host copies to and from an EllBuffer, in device memory or not. Blocking: no kernel may be using the buffer.
    // The synchronization is needed: a copy from pageable host memory may return before the end of its transfer to the
    // device, and the kernels run on other streams
    template<class T> inline void copy_to_buffer( EllBuffer<T> & dst , const T * src , size_t n )
    {
      if( n == 0 ) return;
#     ifdef ONIKA_CUDA_VERSION
      if( dst.m_device )
      {
        ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( dst.data() , src , n * sizeof(T) , 0 ) );
        ONIKA_CU_CHECK_ERRORS( ONIKA_CU_STREAM_SYNCHRONIZE( 0 ) );
        return;
      }
#     endif
      std::memcpy( dst.data() , src , n * sizeof(T) );
    }
    template<class T> inline void copy_from_buffer( T * dst , const EllBuffer<T> & src , size_t n )
    {
      if( n == 0 ) return;
#     ifdef ONIKA_CUDA_VERSION
      if( src.m_device )
      {
        ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( dst , src.data() , n * sizeof(T) , 0 ) );
        ONIKA_CU_CHECK_ERRORS( ONIKA_CU_STREAM_SYNCHRONIZE( 0 ) );
        return;
      }
#     endif
      std::memcpy( dst , src.data() , n * sizeof(T) );
    }

    static inline constexpr int YTermChunkSize = 32;
    static inline constexpr int YShareMaxTargets = 5;   // targets per chunk of the shared-product Y program
    static inline constexpr int YGroupTerms = 2048;   // atom-parallel Y: about this many terms per group of half elements

    // recursion recipe of one half element, packed for one vector load: multipliers of A and B
    template<class T> struct alignas(4*sizeof(T)) ElemCoef { T ca_r, ca_i, cb_r, cb_i; };

    // transposed recipe (adjoint force kernel): the elements of level j+1 that read half element s of level j, at
    // most 2 as their A source (slots 0, 1) and 2 as their B source (slots 2, 3), with their multipliers.
    // Unused slots point to element 0 with multipliers 0.
    static inline constexpr int AdjSlots = 4;
    template<class T> struct alignas(4*sizeof(T)) AdjCoef { T c_r[AdjSlots], c_i[AdjSlots]; };

    // read-only view passed to the kernels (plain pointers into the tables below)
    struct SnapOptimTablesView
    {
      const uint32_t * __restrict__ yterm_u = nullptr;    // u1 | (u2 << 16), indices in Utot
      const double * __restrict__ yterm_coef = nullptr;   // [species * n_ychunks*YTermChunkSize + slot*n_ychunks + chunk]
      const uint16_t * __restrict__ ychunk_half = nullptr;  // target half index of each chunk
      const double * __restrict__ half_weight = nullptr;  // 1, or 0.5 for the centre of the middle row of even levels
      const uint16_t * __restrict__ half_to_utot = nullptr; // Utot index of each half element
      const double * __restrict__ species_rad = nullptr;  // radelem
      const double * __restrict__ species_weight = nullptr; // wjelem
      const double * __restrict__ species_energy0 = nullptr; // constant term c0 minus the bzero shift, per species
      const int16_t * __restrict__ elem_src_a = nullptr;  // [h]: index of A in the stored half elements of level j-1
      const int16_t * __restrict__ elem_src_b = nullptr;
      const double * __restrict__ elem_ca_r = nullptr;    // [h]: multipliers of A and B
      const double * __restrict__ elem_ca_i = nullptr;
      const double * __restrict__ elem_cb_r = nullptr;
      const double * __restrict__ elem_cb_i = nullptr;
      const double * __restrict__ contr_w_r = nullptr;    // [h]: force contraction weights: 2, or 1 and -1 (centre: conjugated, half weight)
      const double * __restrict__ contr_w_i = nullptr;
      const uint32_t * __restrict__ elem_src = nullptr;   // [h]: elem_src_a | elem_src_b << 16
      const ElemCoef<double> * __restrict__ elem_coef = nullptr;  // [h]: elem_ca_r, elem_ca_i, elem_cb_r, elem_cb_i
      const ElemCoef<float> * __restrict__ elem_coef_f = nullptr;
      const uint64_t * __restrict__ adj_tgt = nullptr;    // [h]: 4 x 16 bits, element index in the half level above
      const AdjCoef<double> * __restrict__ adj_coef = nullptr;
      const AdjCoef<float> * __restrict__ adj_coef_f = nullptr;
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const AdjCoef<T> * adj_coef_as() const { if constexpr ( sizeof(T) == 4 ) return adj_coef_f; else return adj_coef; }
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const ElemCoef<T> * elem_coef_as() const { if constexpr ( sizeof(T) == 4 ) return elem_coef_f; else return elem_coef; }
      // single precision copies of the per-element and per-term coefficients (snap_force_optim_fp32)
      const float * __restrict__ yterm_coef_f = nullptr;
      // shared-product Y program: chunk c = ys_k[c] targets and ys_slots products Utot[u1]*Utot[u2], each
      // product computed once and added to every target of the chunk with its own coefficient
      const uint32_t * __restrict__ ys_u = nullptr;       // [slot*n_yschunks + chunk] u1 | (u2 << 16)
      const double * __restrict__ ys_coef = nullptr;      // [ ( (species*YShareMaxTargets + k) * ys_slots + slot ) * n_yschunks + chunk ]
      const float * __restrict__ ys_coef_f = nullptr;
      const uint16_t * __restrict__ ys_tgt = nullptr;     // [chunk*YShareMaxTargets + k] target half index
      const uint8_t * __restrict__ ys_k = nullptr;        // [chunk] number of targets (chunks sorted by decreasing count)
      int n_yschunks = 0;
      int ys_slots = 0;
      int n_yproducts = 0;
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const T * ys_coef_as() const { if constexpr ( sizeof(T) == 4 ) return ys_coef_f; else return ys_coef; }
      const float * __restrict__ elem_ca_r_f = nullptr;
      const float * __restrict__ elem_ca_i_f = nullptr;
      const float * __restrict__ elem_cb_r_f = nullptr;
      const float * __restrict__ elem_cb_i_f = nullptr;
      const float * __restrict__ contr_w_r_f = nullptr;
      const float * __restrict__ contr_w_i_f = nullptr;

      // coefficient arrays in the precision of the computation
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const T * yterm_coef_as() const { if constexpr ( sizeof(T) == 4 ) return yterm_coef_f; else return yterm_coef; }
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const T * elem_ca_r_as() const { if constexpr ( sizeof(T) == 4 ) return elem_ca_r_f; else return elem_ca_r; }
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const T * elem_ca_i_as() const { if constexpr ( sizeof(T) == 4 ) return elem_ca_i_f; else return elem_ca_i; }
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const T * elem_cb_r_as() const { if constexpr ( sizeof(T) == 4 ) return elem_cb_r_f; else return elem_cb_r; }
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const T * elem_cb_i_as() const { if constexpr ( sizeof(T) == 4 ) return elem_cb_i_f; else return elem_cb_i; }
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const T * contr_w_r_as() const { if constexpr ( sizeof(T) == 4 ) return contr_w_r_f; else return contr_w_r; }
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const T * contr_w_i_as() const { if constexpr ( sizeof(T) == 4 ) return contr_w_i_f; else return contr_w_i; }
      // atom-parallel Y program (lane = atom, all lanes on the same term): terms in (h,u1,u2) order
      // terms of a half element h grouped in rows of equal u1: Y_h = sum_rows Utot[u1] * sum_terms c Utot[u2]
      const uint16_t * __restrict__ ylin_u2 = nullptr;    // [t]
      const double * __restrict__ ylin_coef = nullptr;    // [species * n_yterms + t]
      const float * __restrict__ ylin_coef_f = nullptr;
      const uint16_t * __restrict__ yrow_u1 = nullptr;    // [r]
      const int * __restrict__ yrow_begin = nullptr;      // [r] first term of row r, [n_yrows] = n_yterms
      const int * __restrict__ yh_begin = nullptr;        // [h] first row of half element h, [NH] = n_yrows
      const int * __restrict__ ygroup_h = nullptr;        // [g] first half element of group g, [n_ygroups] = NH
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const T * ylin_coef_as() const { if constexpr ( sizeof(T) == 4 ) return ylin_coef_f; else return ylin_coef; }
      int n_ygroups = 0;
      int n_yrows = 0;
      int n_yterms = 0;
      int n_ychunks = 0;
      int n_species = 0;
      double rcutfac = 0.0;
      double rmin0 = 0.0;
      double rfac0 = 0.0;
      double wself = 0.0;
      bool switch_flag = false;
    };

    struct SnapOptimTables
    {
      int twoj = 0;
      onika::memory::CudaMMVector<uint32_t> yterm_u;
      onika::memory::CudaMMVector<double> yterm_coef;
      onika::memory::CudaMMVector<uint16_t> ychunk_half;
      onika::memory::CudaMMVector<uint32_t> ys_u;
      onika::memory::CudaMMVector<double> ys_coef;
      onika::memory::CudaMMVector<float> ys_coef_f;
      onika::memory::CudaMMVector<uint16_t> ys_tgt;
      onika::memory::CudaMMVector<uint8_t> ys_k;
      int ys_slots = 32;   // products per chunk of the shared-product program (set before build)
      bool ys_spread = true;   // order of its chunks, products and targets that lowers the conflicts in shared memory (set before build)
      onika::memory::CudaMMVector<double> half_weight;
      onika::memory::CudaMMVector<uint16_t> half_to_utot;
      onika::memory::CudaMMVector<double> species_rad;
      onika::memory::CudaMMVector<double> species_weight;
      onika::memory::CudaMMVector<double> species_energy0;
      onika::memory::CudaMMVector<int16_t> elem_src_a, elem_src_b;
      onika::memory::CudaMMVector<double> elem_ca_r, elem_ca_i, elem_cb_r, elem_cb_i, contr_w_r, contr_w_i;
      onika::memory::CudaMMVector<uint32_t> elem_src;
      onika::memory::CudaMMVector< ElemCoef<double> > elem_coef;
      onika::memory::CudaMMVector< ElemCoef<float> > elem_coef_f;
      onika::memory::CudaMMVector<uint64_t> adj_tgt;
      onika::memory::CudaMMVector< AdjCoef<double> > adj_coef;
      onika::memory::CudaMMVector< AdjCoef<float> > adj_coef_f;
      onika::memory::CudaMMVector<uint16_t> ylin_u2, yrow_u1;
      onika::memory::CudaMMVector<int> yrow_begin;
      onika::memory::CudaMMVector<double> ylin_coef;
      onika::memory::CudaMMVector<float> ylin_coef_f;
      onika::memory::CudaMMVector<int> yh_begin, ygroup_h;
      onika::memory::CudaMMVector<float> yterm_coef_f, elem_ca_r_f, elem_ca_i_f, elem_cb_r_f, elem_cb_i_f, contr_w_r_f, contr_w_i_f;
      SnapOptimTablesView view;          // on the host (or managed) tables above

      // one block of device memory with a copy of all the tables, made at the first call on the GPU (see EllBuffer)
      EllBuffer<uint8_t> device_block;
      SnapOptimTablesView device_view;

      template<class F> inline void for_each_table( SnapOptimTablesView & v , F && f )
      {
        f( v.yterm_u , yterm_u ); f( v.yterm_coef , yterm_coef ); f( v.ychunk_half , ychunk_half );
        f( v.half_weight , half_weight ); f( v.half_to_utot , half_to_utot ); f( v.species_rad , species_rad );
        f( v.species_weight , species_weight ); f( v.species_energy0 , species_energy0 );
        f( v.elem_src_a , elem_src_a ); f( v.elem_src_b , elem_src_b ); f( v.elem_ca_r , elem_ca_r );
        f( v.elem_ca_i , elem_ca_i ); f( v.elem_cb_r , elem_cb_r ); f( v.elem_cb_i , elem_cb_i );
        f( v.contr_w_r , contr_w_r ); f( v.contr_w_i , contr_w_i ); f( v.elem_src , elem_src );
        f( v.elem_coef , elem_coef ); f( v.elem_coef_f , elem_coef_f ); f( v.yterm_coef_f , yterm_coef_f );
        f( v.elem_ca_r_f , elem_ca_r_f ); f( v.elem_ca_i_f , elem_ca_i_f ); f( v.elem_cb_r_f , elem_cb_r_f );
        f( v.elem_cb_i_f , elem_cb_i_f ); f( v.contr_w_r_f , contr_w_r_f ); f( v.contr_w_i_f , contr_w_i_f );
        f( v.ylin_u2 , ylin_u2 ); f( v.ylin_coef , ylin_coef ); f( v.ylin_coef_f , ylin_coef_f );
        f( v.yrow_u1 , yrow_u1 ); f( v.yrow_begin , yrow_begin ); f( v.yh_begin , yh_begin );
        f( v.ygroup_h , ygroup_h );
        f( v.adj_tgt , adj_tgt ); f( v.adj_coef , adj_coef ); f( v.adj_coef_f , adj_coef_f );
        f( v.ys_u , ys_u ); f( v.ys_coef , ys_coef ); f( v.ys_coef_f , ys_coef_f ); f( v.ys_tgt , ys_tgt ); f( v.ys_k , ys_k );
      }

      // tables for the kernels: the device copy on GPUs, unless managed memory is asked for (EXASTAMP_ELL_MEMORY=managed)
      inline const SnapOptimTablesView & kernel_view( bool on_gpu )
      {
#       ifdef ONIKA_CUDA_VERSION
        if( on_gpu && ell_use_device_memory() )
        {
          if( device_block.data() == nullptr )
          {
            auto bytes = []( const auto & t ) { constexpr size_t AL = 256; return ( t.size() * sizeof(t[0]) + AL - 1 ) / AL * AL; };
            device_view = view;
            size_t total = 0;
            for_each_table( device_view , [&]( auto & , const auto & t ) { total += bytes(t); } );
            device_block.reserve( total , true );
            std::vector<uint8_t> tmp( total );
            size_t off = 0;
            for_each_table( device_view , [&]( auto & ptr , const auto & t )
            {
              std::memcpy( tmp.data() + off , t.data() , t.size() * sizeof(t[0]) );
              ptr = reinterpret_cast< decltype( t.data() ) >( device_block.data() + off );
              off += bytes(t);
            } );
            copy_to_buffer( device_block , tmp.data() , total );
          }
          return device_view;
        }
#       endif
        (void) on_gpu;
        return view;
      }

      // source of element (ma,mb) of level jp in its stored half elements, and the multipliers (real, imaginary)
      // giving its value: rows below the middle row are stored, the others follow from
      // u(jp-ma,jp-mb) = (-1)^(ma+mb) conj(u(ma,mb)); like the reference, which fills them in place row by row,
      // the upper half of the middle row of an even level mirrors its lower half and its centre is conjugated
      static inline constexpr void level_source( int jp, int ma, int mb, int & idx, double & m_r, double & m_i )
      {
        const int n = jp + 1;
        if( 2*mb > jp ) { const double sg = ( (ma+mb) & 1 ) ? -1.0 : 1.0; idx = (jp-mb)*n + (jp-ma); m_r = sg; m_i = -sg; return; }
        if( 2*mb == jp && ma == mb ) { idx = mb*n + ma; m_r = 1.0; m_i = -1.0; return; }
        if( 2*mb == jp && ma > mb ) { const int sma = jp - ma; const double sg = ( (sma+mb) & 1 ) ? -1.0 : 1.0; idx = mb*n + sma; m_r = sg; m_i = -sg; return; }
        idx = mb*n + ma; m_r = 1.0; m_i = 1.0;
      }

      // Order of the products in the chunks of the shared-product program. The threads of a warp read Utot[u1], then
      // Utot[u2], of slot sl of their chunks at the same time, in shared memory: a row of its 32 banks of 4 bytes holds
      // 8 complex numbers in fp64, and different elements with the same u % 8 are read one after the other. With the
      // products in increasing order, a read takes 5.7 cycles on average (count made on the table, 2J=8, 32 slots).
      // The products of a chunk are exchanged between its slots, and u1 with u2, as long as this lowers the number of
      // cycles: 2.9 on average, same count. The sums of a chunk are the same, in another order.
      static inline constexpr size_t YSWarpSize = 32;
      static inline constexpr int YSBankRow = 8;
      static inline constexpr std::pair<int,int> ys_no_product = { -1 , -1 };   // padding: reads element 0 with a zero coefficient
      inline void spread_shared_reads( const std::vector< std::vector< std::pair<int,int> > * > & group , int S ) const
      {
        const int nu = utot_size(twoj);
        std::vector<int> readers( size_t(S) * 2 * nu , 0 );          // threads that read element u, per slot, for u1 and u2
        std::vector<int> bank( size_t(S) * 2 * YSBankRow , 0 );      // different elements read in each bank
        auto move = [&]( int sl , const std::pair<int,int> & p , int d )
        {
          for(int q=0;q<2;q++)
          {
            const int u = std::max( ( q == 0 ) ? p.first : p.second , 0 );
            int & r = readers[ ( size_t(sl)*2 + q ) * nu + u ];
            int & b = bank[ ( size_t(sl)*2 + q ) * YSBankRow + u % YSBankRow ];
            if( d > 0 ) { if( r++ == 0 ) ++ b; }
            else        { if( --r == 0 ) -- b; }
          }
        };
        // the cycles are those of the most loaded bank; the small sum of squares guides the search on plateaus
        auto cost = [&]( int sl ) -> int
        {
          int t = 0;
          for(int q=0;q<2;q++)
          {
            int m = 0 , sq = 0;
            for(int r=0;r<YSBankRow;r++) { const int n = bank[ ( size_t(sl)*2 + q ) * YSBankRow + r ]; m = std::max( m , n ); sq += n * n; }
            t += 50 * m + sq;
          }
          return t;
        };
        for(const auto * c : group) for(int sl=0;sl<S;sl++) move( sl , (*c)[sl] , 1 );
        bool changed = true;
        for(int sweep=0; sweep<20 && changed; sweep++)
        {
          changed = false;
          for(auto * c : group) for(int s1=0;s1<S;s1++)
          {
            auto & p1 = (*c)[s1];
            if( p1 != ys_no_product )
            {
              const auto p = p1; const std::pair<int,int> r { p.second , p.first };
              const int before = cost(s1);
              move( s1 , p , -1 ); move( s1 , r , 1 );
              if( cost(s1) < before ) { p1 = r; changed = true; }
              else { move( s1 , r , -1 ); move( s1 , p , 1 ); }
            }
            for(int s2=s1+1;s2<S;s2++)
            {
              const auto a = p1 , b = (*c)[s2];
              const int before = cost(s1) + cost(s2);
              move( s1 , a , -1 ); move( s2 , b , -1 ); move( s1 , b , 1 ); move( s2 , a , 1 );
              if( cost(s1) + cost(s2) < before ) { std::swap( p1 , (*c)[s2] ); changed = true; }
              else { move( s1 , b , -1 ); move( s2 , a , -1 ); move( s1 , a , 1 ); move( s2 , b , 1 ); }
            }
          }
        }
      }

      // Order of the chunks, and of the targets in each chunk. The threads of a warp add the sums of their target k to Y at
      // the same time, with an atomic operation: those that have the same target wait for each other (2J=8, 32 slots: the
      // most shared target of an addition has 6.1 threads on average when chunks with equal target sets follow each other).
      // Among the chunks with the same number of targets, each warp takes those whose targets it has the least; then
      // the targets of a chunk are put in the order that meets the fewest equal targets of the warp (1.4 threads).
      template<class ChunkT>
      inline void spread_shared_adds( std::vector<ChunkT> & chk ) const
      {
        static constexpr int DoublesPerBankRow = 16;
        const int nh = half_size(twoj);
        std::vector<ChunkT> rest , out;
        rest.swap( chk );
        while( ! rest.empty() )
        {
          const size_t first = out.size();
          std::vector<int> count( nh , 0 );
          while( out.size() < first + YSWarpSize && ! rest.empty() )
          {
            const size_t K = rest.front().tgt.size();
            size_t best = 0; long best_cost = -1;
            for(size_t j=0; j<rest.size() && rest[j].tgt.size()==K; j++)
            {
              long c = 0;
              for(int h : rest[j].tgt) c += 2 * count[h] + 1;
              if( best_cost < 0 || c < best_cost ) { best_cost = c; best = j; }
            }
            for(int h : rest[best].tgt) ++ count[h];
            out.push_back( std::move( rest[best] ) );
            rest.erase( rest.begin() + best );
          }
          // threads per (position, target), and per (position, memory bank)
          std::vector<int> same( YShareMaxTargets * nh , 0 ) , bank( YShareMaxTargets * DoublesPerBankRow , 0 );
          for(size_t i=first;i<out.size();i++)
          {
            auto & tgt = out[i].tgt;
            auto t = tgt;
            std::sort( t.begin() , t.end() );
            long best_cost = -1;
            do
            {
              long c = 0;
              for(size_t k=0;k<t.size();k++) { const long n = same[ k*nh + t[k] ]; c += 20 * n * ( n + 1 ) + bank[ k*DoublesPerBankRow + t[k] % DoublesPerBankRow ]; }
              if( best_cost < 0 || c < best_cost ) { best_cost = c; tgt = t; }
            }
            while( std::next_permutation( t.begin() , t.end() ) );
            for(size_t k=0;k<tgt.size();k++) { ++ same[ k*nh + tgt[k] ]; ++ bank[ k*DoublesPerBankRow + tgt[k] % DoublesPerBankRow ]; }
          }
        }
        chk.swap( out );
      }

      // sna: initialized SNA tables (cglist, idxz, idxcg_block, idxb_block, idxb, bzero)
      // coefs: per species, ncoeff+1 values (constant term, then beta)
      inline void build( const SnapInternal::SNARealT<double> & sna
                       , const std::vector< std::vector<double> > & coefs
                       , const std::vector<double> & rad, const std::vector<double> & weight
                       , double rcutfac )
      {
        twoj = sna.twojmax;
        const int nspecies = coefs.size();
        const int nlev = twoj + 1;


        // half elements: weights and Utot indices
        const int nhalf = half_size(twoj);
        half_weight.assign( nhalf , 1.0 );
        half_to_utot.assign( nhalf , 0 );
        elem_src_a.assign( nhalf , 0 ); elem_src_b.assign( nhalf , 0 );
        elem_ca_r.assign( nhalf , 0.0 ); elem_ca_i.assign( nhalf , 0.0 ); elem_cb_r.assign( nhalf , 0.0 ); elem_cb_i.assign( nhalf , 0.0 );
        contr_w_r.assign( nhalf , 2.0 ); contr_w_i.assign( nhalf , 2.0 );
        for(int j=0;j<=twoj;j++)
        {
          for(int e=0;e<half_count(j);e++)
          {
            const int h = half_offset(j) + e;
            const int mb = e / (j+1) , ma = e % (j+1);
            half_to_utot[h] = ulevel_offset(j) + e;
            if( 2*mb == j && ma == mb ) { half_weight[h] = 0.5; contr_w_r[h] = 1.0; contr_w_i[h] = -1.0; }
            if( j == 0 ) continue;
            int idx; double m_r, m_i;
            if( ma < j )
            {
              const double rp = std::sqrt( double(j-ma) / double(j-mb) );
              level_source( j-1, ma, mb, idx, m_r, m_i );
              elem_src_a[h] = idx; elem_ca_r[h] = rp * m_r; elem_ca_i[h] = rp * m_i;
            }
            if( ma > 0 )
            {
              const double rp = std::sqrt( double(ma) / double(j-mb) );
              level_source( j-1, ma-1, mb, idx, m_r, m_i );
              elem_src_b[h] = idx; elem_cb_r[h] = - rp * m_r; elem_cb_i[h] = - rp * m_i;
            }
          }
        }

        // Y program: fold beta * multiplicity * normalisation * cg(b) * cg(a) per (h, u1, u2), per species
        auto cg_block = [&](int j1,int j2,int j) { return sna.idxcg_block[ ( j1 * nlev + j2 ) * nlev + j ]; };
        auto b_block  = [&](int j1,int j2,int j) { return sna.idxb_block [ ( j1 * nlev + j2 ) * nlev + j ]; };
        std::map< std::tuple<int,int,int> , std::vector<double> > terms; // (h,u1,u2) -> coefficient per species
        for(int jjz=0;jjz<sna.idxz_max;jjz++)
        {
          const auto & z = sna.idxz[jjz];
          const int j1 = z.j1, j2 = z.j2, j = z.j;
          const int local = z.jju - ulevel_offset(j);
          const int mb = local / (j+1) , ma = local % (j+1);
          if( ! ( 2*mb < j || ma <= mb ) ) continue;                 // not a half element: Y not needed there
          const int h = half_offset(j) + local;

          // multiplicity of the (j1,j2,j) triple in the bispectrum sum, and its bispectrum index
          int jjb = -1; double mult = 1.0;
          if( j >= j1 ) { jjb = b_block(j1,j2,j); mult = ( j1 == j ) ? ( ( j2 == j ) ? 3.0 : 2.0 ) : 1.0; }
          else if( j >= j2 ) { jjb = b_block(j,j2,j1); mult = ( j2 == j ) ? 2.0 : 1.0; }
          else { jjb = b_block(j2,j,j1); mult = 1.0; }
          if( ! sna.bnorm_flag && j1 > j ) mult *= double(j1+1) / double(j+1);
          const double zscale = sna.bnorm_flag ? 1.0 / double(j+1) : 1.0;

          const double * cgb = sna.cglist + cg_block(j1,j2,j);
          int u1row = ulevel_offset(j1) + (j1+1) * z.mb1min;
          int u2row = ulevel_offset(j2) + (j2+1) * z.mb2max;
          int icgb = z.mb1min * (j2+1) + z.mb2max;
          for(int ib=0; ib<z.nb; ib++)
          {
            int ma1 = z.ma1min, ma2 = z.ma2max;
            int icga = z.ma1min * (j2+1) + z.ma2max;
            for(int ia=0; ia<z.na; ia++)
            {
              int u1 = u1row + ma1 , u2 = u2row + ma2;
              if( u1 > u2 ) std::swap(u1,u2);                         // the product is commutative
              const double g = cgb[icgb] * cgb[icga] * zscale * mult;
              auto & c = terms[ std::make_tuple(h,u1,u2) ];
              if( c.empty() ) c.assign( nspecies , 0.0 );
              for(int s=0;s<nspecies;s++) c[s] += g * coefs[s][1+jjb];
              ma1++; ma2--; icga += j2;
            }
            u1row += j1+1; u2row -= j2+1; icgb += j2;
          }
        }

        // chunks of YTermChunkSize terms with the same target (std::map iterates in (h,u1,u2) order), then
        // slot-major storage padded with zero terms
        std::vector< std::vector< std::pair<uint32_t, const std::vector<double>*> > > chunks;
        ychunk_half.clear();
        int cur_h = -1;
        for(const auto & [key,c] : terms)
        {
          const auto [h,u1,u2] = key;
          if( h != cur_h || int(chunks.back().size()) == YTermChunkSize ) { chunks.emplace_back(); ychunk_half.push_back( h ); cur_h = h; }
          chunks.back().emplace_back( uint32_t(u1) | ( uint32_t(u2) << 16 ) , &c );
        }
        const int nchunks = chunks.size();
        const int nterms = terms.size();
        const size_t nslots = size_t(nchunks) * YTermChunkSize;
        yterm_u.assign( nslots , 0 );
        yterm_coef.assign( size_t(nspecies) * nslots , 0.0 );
        for(int c=0;c<nchunks;c++)
          for(size_t sl=0; sl<chunks[c].size(); sl++)
          {
            const size_t t = sl * nchunks + c;
            yterm_u[t] = chunks[c][sl].first;
            for(int s=0;s<nspecies;s++) yterm_coef[ s * nslots + t ] = (*chunks[c][sl].second)[s];
          }

        // shared-product program. Many terms share their product Utot[u1]*Utot[u2] (2J=8: 31902 terms, 14637
        // distinct products, up to 5 targets each): a chunk holds ys_slots products and the union of their
        // targets (at most YShareMaxTargets), with one coefficient per (product, target), zero where the product
        // does not contribute. Products with the same target set fill whole chunks; the remainders are packed
        // together when the union of their target sets stays small.
        {
          const int S = ys_slots , KMAX = YShareMaxTargets;
          if( S < 1 || S > 255 ) { std::cerr << "snap_force_optim: internal error, bad ys_slots " << S << std::endl; std::abort(); }
          std::map< std::pair<int,int> , std::vector<int> > prod;          // (u1,u2) -> targets, increasing
          for(const auto & [key,c] : terms) { const auto [h,u1,u2] = key; prod[ std::make_pair(u1,u2) ].push_back( h ); }
          std::map< std::vector<int> , std::vector< std::pair<int,int> > > pat;   // target set -> products
          for(const auto & [p,hs] : prod) pat[hs].push_back( p );
          struct YSChunk { std::vector<int> tgt; std::vector< std::pair<int,int> > prods; };
          std::vector<YSChunk> chk , left , bins;
          std::vector< const std::vector<int> * > order;
          for(const auto & [hs,pl] : pat)
          {
            if( int(hs.size()) > KMAX ) { std::cerr << "snap_force_optim: internal error, a Y product has "<<hs.size()<<" targets" << std::endl; std::abort(); }
            order.push_back( & hs );
          }
          std::stable_sort( order.begin(), order.end(), []( const auto * a , const auto * b ) { return a->size() > b->size(); } );
          for(const auto * hs : order)
          {
            const auto & pl = pat[*hs];
            const size_t n = pl.size() , nfull = n - n % S;
            for(size_t i=0;i<nfull;i+=S) chk.push_back( YSChunk{ *hs , { pl.begin()+i , pl.begin()+i+S } } );
            if( nfull < n ) left.push_back( YSChunk{ *hs , { pl.begin()+nfull , pl.end() } } );
          }
          std::stable_sort( left.begin(), left.end(), []( const YSChunk & a , const YSChunk & b )
            { return a.tgt.size() != b.tgt.size() ? a.tgt.size() > b.tgt.size() : a.prods.size() > b.prods.size(); } );
          auto set_union = []( const std::vector<int> & a , const std::vector<int> & b )
            { std::vector<int> u; std::set_union( a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(u) ); return u; };
          for(const auto & l : left)
          {
            long best_grow = -1; size_t best = 0;
            for(size_t b=0;b<bins.size();b++)
            {
              if( int( bins[b].prods.size() + l.prods.size() ) > S ) continue;
              const auto u = set_union( bins[b].tgt , l.tgt );
              if( int(u.size()) > KMAX ) continue;
              const long grow = long( u.size() - bins[b].tgt.size() ) * long( bins[b].prods.size() ) + long( u.size() - l.tgt.size() ) * long( l.prods.size() );
              if( best_grow < 0 || grow < best_grow ) { best_grow = grow; best = b; }
            }
            if( best_grow >= 0 && best_grow <= long( S - l.prods.size() ) * long( 3 + l.tgt.size() ) / 2 )
            {
              bins[best].tgt = set_union( bins[best].tgt , l.tgt );
              bins[best].prods.insert( bins[best].prods.end() , l.prods.begin() , l.prods.end() );
            }
            else bins.push_back( l );
          }
          chk.insert( chk.end() , bins.begin() , bins.end() );
          // decreasing number of targets: the threads of a warp work on chunks with the same number of targets
          std::stable_sort( chk.begin(), chk.end(), []( const YSChunk & a , const YSChunk & b ) { return a.tgt.size() > b.tgt.size(); } );
          const size_t nch = chk.size() , cs = size_t(S) * nch;
          if( ys_spread )
          {
            spread_shared_adds( chk );
            for(auto & c : chk) c.prods.resize( S , ys_no_product );
            for(size_t c=0;c<nch;c+=YSWarpSize)
            {
              std::vector< std::vector< std::pair<int,int> > * > group;
              for(size_t i=c;i<std::min(nch,c+YSWarpSize);i++) group.push_back( & chk[i].prods );
              spread_shared_reads( group , S );
            }
          }
          ys_u.assign( cs , 0 );
          ys_coef.assign( size_t(nspecies) * KMAX * cs , 0.0 );
          ys_tgt.assign( nch * KMAX , 0 );
          ys_k.assign( nch , 0 );
          size_t nplaced = 0;
          for(size_t c=0;c<nch;c++)
          {
            ys_k[c] = uint8_t( chk[c].tgt.size() );
            for(size_t k=0;k<chk[c].tgt.size();k++) ys_tgt[ c*KMAX + k ] = uint16_t( chk[c].tgt[k] );
            for(size_t sl=0;sl<chk[c].prods.size();sl++)
            {
              if( chk[c].prods[sl] == ys_no_product ) continue;
              const auto [u1,u2] = chk[c].prods[sl];
              ys_u[ sl*nch + c ] = uint32_t(u1) | ( uint32_t(u2) << 16 );
              for(size_t k=0;k<chk[c].tgt.size();k++)
              {
                const auto it = terms.find( std::make_tuple( chk[c].tgt[k] , std::min(u1,u2) , std::max(u1,u2) ) );
                if( it == terms.end() ) continue;
                ++ nplaced;
                for(int s=0;s<nspecies;s++) ys_coef[ ( ( size_t(s)*KMAX + k ) * S + sl ) * nch + c ] = it->second[s];
              }
            }
          }
          if( nplaced != terms.size() ) { std::cerr << "snap_force_optim: internal error, shared-product Y program holds "<<nplaced<<" of "<<terms.size()<<" terms" << std::endl; std::abort(); }
          ys_coef_f.assign( ys_coef.begin() , ys_coef.end() );
          view.ys_u = ys_u.data(); view.ys_coef = ys_coef.data(); view.ys_coef_f = ys_coef_f.data();
          view.ys_tgt = ys_tgt.data(); view.ys_k = ys_k.data();
          view.n_yschunks = int(nch); view.ys_slots = S; view.n_yproducts = int( prod.size() );
        }

        // atom-parallel program: the same terms in (h,u1,u2) order, term range of each half element, groups of
        // consecutive half elements of about YGroupTerms terms (one block per group of 64 atoms x group)
        {
          const int nh = nhalf;
          ylin_u2.assign( nterms , 0 );
          ylin_coef.assign( size_t(nspecies) * nterms , 0.0 );
          yrow_u1.clear(); yrow_begin.clear();
          std::vector<int> hrow( nh + 1 , 0 );
          int t = 0, cur_h = -1, cur_u1 = -1;
          for(const auto & [key,c] : terms)
          {
            const auto [h,u1,u2] = key;
            if( h != cur_h || u1 != cur_u1 ) { yrow_u1.push_back( u1 ); yrow_begin.push_back( t ); cur_h = h; cur_u1 = u1; }
            ylin_u2[t] = u2;
            for(int s=0;s<nspecies;s++) ylin_coef[ size_t(s) * nterms + t ] = c[s];
            hrow[h+1] = yrow_u1.size();
            t++;
          }
          yrow_begin.push_back( t );
          for(int h=1;h<=nh;h++) if( hrow[h] < hrow[h-1] ) hrow[h] = hrow[h-1];   // half elements without terms
          yh_begin.assign( hrow.begin() , hrow.end() );
          ygroup_h.clear(); ygroup_h.push_back( 0 );
          for(int h=0;h<nh;h++)
            if( yrow_begin[ hrow[h+1] ] - yrow_begin[ hrow[ ygroup_h.back() ] ] >= YGroupTerms && h+1 < nh ) ygroup_h.push_back( h+1 );
          ygroup_h.push_back( nh );
        }

        // per-species constants: radius, weight, constant energy minus the bzero shift
        species_rad.assign( rad.begin(), rad.end() );
        species_weight.assign( weight.begin(), weight.end() );
        species_energy0.assign( nspecies , 0.0 );
        for(int s=0;s<nspecies;s++)
        {
          double e0 = coefs[s][0];
          if( sna.bzero_flag ) for(int jjb=0;jjb<sna.idxb_max;jjb++) e0 -= coefs[s][1+jjb] * sna.bzero[ sna.idxb[jjb].j ];
          species_energy0[s] = e0;
        }

        view.yterm_u = yterm_u.data();
        view.yterm_coef = yterm_coef.data();
        view.ychunk_half = ychunk_half.data();
        view.half_weight = half_weight.data();
        view.half_to_utot = half_to_utot.data();
        view.species_rad = species_rad.data();
        view.species_weight = species_weight.data();
        view.species_energy0 = species_energy0.data();
        view.elem_src_a = elem_src_a.data(); view.elem_src_b = elem_src_b.data();
        view.elem_ca_r = elem_ca_r.data(); view.elem_ca_i = elem_ca_i.data();
        view.elem_cb_r = elem_cb_r.data(); view.elem_cb_i = elem_cb_i.data();
        view.contr_w_r = contr_w_r.data(); view.contr_w_i = contr_w_i.data();
        elem_src.assign( nhalf , 0 ); elem_coef.assign( nhalf , ElemCoef<double>{} ); elem_coef_f.assign( nhalf , ElemCoef<float>{} );
        for(int h=0;h<nhalf;h++)
        {
          elem_src[h] = uint32_t( uint16_t(elem_src_a[h]) ) | ( uint32_t( uint16_t(elem_src_b[h]) ) << 16 );
          elem_coef[h] = ElemCoef<double>{ elem_ca_r[h], elem_ca_i[h], elem_cb_r[h], elem_cb_i[h] };
          elem_coef_f[h] = ElemCoef<float>{ float(elem_ca_r[h]), float(elem_ca_i[h]), float(elem_cb_r[h]), float(elem_cb_i[h]) };
        }
        view.elem_src = elem_src.data(); view.elem_coef = elem_coef.data(); view.elem_coef_f = elem_coef_f.data();

        // transposed recipe: for each half element of level j-1, the elements of level j using it as A or B
        adj_tgt.assign( nhalf , 0 ); adj_coef.assign( nhalf , AdjCoef<double>{} ); adj_coef_f.assign( nhalf , AdjCoef<float>{} );
        {
          std::vector<int> used( size_t(nhalf) * 2 , 0 );
          auto add_target = [&]( int hs , int ab , int e , double c_r , double c_i )
          {
            if( c_r == 0.0 && c_i == 0.0 ) return;   // absent source
            const int n = used[ 2*hs + ab ]++;
            if( n >= AdjSlots/2 ) { std::cerr << "snap_force_optim: internal error, half element "<<hs<<" has more than "<<AdjSlots/2<<" targets" << std::endl; std::abort(); }
            const int slot = ab * (AdjSlots/2) + n;
            adj_tgt[hs] |= uint64_t( uint16_t(e) ) << ( 16 * slot );
            adj_coef[hs].c_r[slot] = c_r; adj_coef[hs].c_i[slot] = c_i;
          };
          for(int j=1;j<=twoj;j++)
            for(int e=0;e<half_count(j);e++)
            {
              const int h = half_offset(j) + e;
              add_target( half_offset(j-1) + elem_src_a[h] , 0 , e , elem_ca_r[h] , elem_ca_i[h] );
              add_target( half_offset(j-1) + elem_src_b[h] , 1 , e , elem_cb_r[h] , elem_cb_i[h] );
            }
          for(int h=0;h<nhalf;h++) for(int s=0;s<AdjSlots;s++) { adj_coef_f[h].c_r[s] = float( adj_coef[h].c_r[s] ); adj_coef_f[h].c_i[s] = float( adj_coef[h].c_i[s] ); }
        }
        view.adj_tgt = adj_tgt.data(); view.adj_coef = adj_coef.data(); view.adj_coef_f = adj_coef_f.data();
        auto to_float = []( const auto & src , auto & dst ) { dst.assign( src.begin() , src.end() ); };
        to_float( yterm_coef , yterm_coef_f );
        to_float( elem_ca_r , elem_ca_r_f ); to_float( elem_ca_i , elem_ca_i_f );
        to_float( elem_cb_r , elem_cb_r_f ); to_float( elem_cb_i , elem_cb_i_f );
        to_float( contr_w_r , contr_w_r_f ); to_float( contr_w_i , contr_w_i_f );
        view.yterm_coef_f = yterm_coef_f.data();
        view.elem_ca_r_f = elem_ca_r_f.data(); view.elem_ca_i_f = elem_ca_i_f.data();
        view.elem_cb_r_f = elem_cb_r_f.data(); view.elem_cb_i_f = elem_cb_i_f.data();
        view.contr_w_r_f = contr_w_r_f.data(); view.contr_w_i_f = contr_w_i_f.data();
        ylin_coef_f.assign( ylin_coef.begin() , ylin_coef.end() );
        view.ylin_u2 = ylin_u2.data(); view.yrow_u1 = yrow_u1.data(); view.yrow_begin = yrow_begin.data(); view.n_yrows = int( yrow_u1.size() );
        view.ylin_coef = ylin_coef.data(); view.ylin_coef_f = ylin_coef_f.data();
        view.yh_begin = yh_begin.data(); view.ygroup_h = ygroup_h.data();
        view.n_ygroups = int( ygroup_h.size() ) - 1;
        view.n_yterms = nterms;            // non-zero terms (information)
        view.n_ychunks = nchunks;
        view.n_species = nspecies;
        view.rcutfac = rcutfac;
        view.rmin0 = sna.rmin0;
        view.rfac0 = sna.rfac0;
        view.wself = sna.wself;
        view.switch_flag = sna.switch_flag;
      }
    };

  }
}

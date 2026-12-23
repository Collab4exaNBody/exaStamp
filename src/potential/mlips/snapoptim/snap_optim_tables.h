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

#include <vector>
#include <map>
#include <tuple>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <algorithm>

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

    // host copies to and from an EllBuffer, in device memory or not. Blocking: no kernel may be using the buffer
    template<class T> inline void copy_to_buffer( EllBuffer<T> & dst , const T * src , size_t n )
    {
      if( n == 0 ) return;
#     ifdef ONIKA_HIP_VERSION
      if( dst.m_device ) { ONIKA_CU_CHECK_ERRORS( hipMemcpy( dst.data() , src , n * sizeof(T) , hipMemcpyHostToDevice ) ); return; }
#     endif
      std::memcpy( dst.data() , src , n * sizeof(T) );
    }
    template<class T> inline void copy_from_buffer( T * dst , const EllBuffer<T> & src , size_t n )
    {
      if( n == 0 ) return;
#     ifdef ONIKA_HIP_VERSION
      if( src.m_device ) { ONIKA_CU_CHECK_ERRORS( hipMemcpy( dst , src.data() , n * sizeof(T) , hipMemcpyDeviceToHost ) ); return; }
#     endif
      std::memcpy( dst , src.data() , n * sizeof(T) );
    }

    static inline constexpr int YTermChunkSize = 32;
    static inline constexpr int YGroupTerms = 2048;   // atom-parallel Y: about this many terms per group of half elements

    // recursion recipe of one half element, packed for one vector load: multipliers of A and B
    template<class T> struct alignas(4*sizeof(T)) ElemCoef { T ca_r, ca_i, cb_r, cb_i; };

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
      template<class T> ONIKA_HOST_DEVICE_FUNC inline const ElemCoef<T> * elem_coef_as() const { if constexpr ( sizeof(T) == 4 ) return elem_coef_f; else return elem_coef; }
      // single precision copies of the per-element and per-term coefficients (snap_force_optim_fp32)
      const float * __restrict__ yterm_coef_f = nullptr;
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
      }

      // tables for the kernels: the device copy on AMD GPUs, unless managed memory is asked for (EXASTAMP_ELL_MEMORY=managed)
      inline const SnapOptimTablesView & kernel_view( bool on_gpu )
      {
#       ifdef ONIKA_HIP_VERSION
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
      static inline void level_source( int jp, int ma, int mb, int & idx, double & m_r, double & m_i )
      {
        const int n = jp + 1;
        if( 2*mb > jp ) { const double sg = ( (ma+mb) & 1 ) ? -1.0 : 1.0; idx = (jp-mb)*n + (jp-ma); m_r = sg; m_i = -sg; return; }
        if( 2*mb == jp && ma == mb ) { idx = mb*n + ma; m_r = 1.0; m_i = -1.0; return; }
        if( 2*mb == jp && ma > mb ) { const int sma = jp - ma; const double sg = ( (sma+mb) & 1 ) ? -1.0 : 1.0; idx = mb*n + sma; m_r = sg; m_i = -sg; return; }
        idx = mb*n + ma; m_r = 1.0; m_i = 1.0;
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

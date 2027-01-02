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

#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/oarray.h>

#include <algorithm>
#include <cstdint>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>
#include <omp.h>

namespace exaStamp
{
  using ChemicalPairKey = onika::oarray_t<uint64_t,2>;  // atom ids, smallest first

  // Read only view of a ChemicalPairTable, for host and device
  struct ChemicalPairTableView
  {
    const ChemicalPairKey * m_keys = nullptr;
    const int8_t * m_links = nullptr;
    const uint64_t * m_bucket_start = nullptr;  // m_n_buckets + 1 values
    uint64_t m_id_min = 0;
    uint64_t m_n_buckets = 0;
    unsigned int m_shift = 0;

    // shortest path between the two atoms : 0 bond, 1 bend, 2 torsion, -1 if this is not an intramolecular pair
    ONIKA_HOST_DEVICE_FUNC inline int link( uint64_t id_a , uint64_t id_b ) const
    {
      const uint64_t k0 = ( id_a < id_b ) ? id_a : id_b;
      const uint64_t k1 = ( id_a < id_b ) ? id_b : id_a;
      if( k0 < m_id_min ) return -1;
      const uint64_t b = ( k0 - m_id_min ) >> m_shift;
      if( b >= m_n_buckets ) return -1;
      uint64_t lo = m_bucket_start[b];
      const uint64_t last = m_bucket_start[b+1];
      uint64_t hi = last;
      while( lo < hi )
      {
        const uint64_t mid = ( lo + hi ) / 2;
        if( m_keys[mid][0] < k0 || ( m_keys[mid][0] == k0 && m_keys[mid][1] < k1 ) ) lo = mid + 1; else hi = mid;
      }
      return ( lo < last && m_keys[lo][0] == k0 && m_keys[lo][1] == k1 ) ? m_links[lo] : -1;
    }
  };

  // Intramolecular pairs sorted by atom ids, each with its shortest path. An index over the smallest id of the pairs
  // limits the searches to a few pairs.
  class ChemicalPairTable
  {
  public:
    inline size_t size() const { return m_keys.size(); }
    inline const ChemicalPairKey& key( size_t i ) const { return m_keys[i]; }
    inline int link_type( size_t i ) const { return m_links[i]; }
    inline ChemicalPairTableView view() const { return { m_keys.data() , m_links.data() , m_bucket_start.data() , m_id_min , m_n_buckets , m_shift }; }

    // builds the table from n candidates : candidate(i) returns { id a, id b, link }. Duplicates keep the lowest link.
    template<class CandidateFuncT>
    inline void build( size_t n , CandidateFuncT candidate )
    {
      uint64_t id_min = std::numeric_limits<uint64_t>::max() , id_max = 0;
#     pragma omp parallel for schedule(static) reduction(min:id_min) reduction(max:id_max)
      for(size_t i=0;i<n;i++)
      {
        const Candidate c = ordered( candidate(i) );
        id_min = std::min( id_min , c.a );
        id_max = std::max( id_max , c.a );
      }
      if( n == 0 ) { id_min = 0; id_max = 0; }
      m_id_min = id_min;
      const uint64_t range = id_max - id_min;

      // parts : id ranges sorted independently
      const size_t max_parts = std::max( size_t(1) , std::min( size_t(32) * omp_get_max_threads() , n/64 ) );
      unsigned int part_shift = 0;
      while( ( range >> part_shift ) >= max_parts ) ++ part_shift;
      const size_t n_parts = ( range >> part_shift ) + 1;

      m_candidates.resize( n );
      m_part_start.assign( n_parts + 1 , 0 );
      m_part_size.assign( n_parts , 0 );
      std::vector<size_t> offsets;
#     pragma omp parallel
      {
        const size_t nt = omp_get_num_threads() , tid = omp_get_thread_num();
#       pragma omp single
        offsets.assign( nt * n_parts , 0 );
        // same iterations for a thread in both loops : contiguous blocks
        const size_t first = n * tid / nt , last = n * (tid+1) / nt;
        std::vector<size_t> pos( n_parts , 0 );
        for(size_t i=first;i<last;i++) ++ pos[ ( ordered( candidate(i) ).a - id_min ) >> part_shift ];
        std::copy( pos.begin() , pos.end() , offsets.begin() + tid * n_parts );
#       pragma omp barrier
#       pragma omp single
        {
          size_t sum = 0;
          for(size_t p=0;p<n_parts;p++)
          {
            m_part_start[p] = sum;
            for(size_t t=0;t<nt;t++) { const size_t c = offsets[t*n_parts+p]; offsets[t*n_parts+p] = sum; sum += c; }
          }
          m_part_start[n_parts] = sum;
        }
        std::copy_n( offsets.begin() + tid * n_parts , n_parts , pos.begin() );
        for(size_t i=first;i<last;i++)
        {
          const Candidate c = ordered( candidate(i) );
          m_candidates[ pos[ ( c.a - id_min ) >> part_shift ] ++ ] = c;
        }
#       pragma omp barrier

#       pragma omp for schedule(dynamic)
        for(size_t p=0;p<n_parts;p++)
        {
          const auto b = m_candidates.begin() + m_part_start[p] , e = m_candidates.begin() + m_part_start[p+1];
          std::sort( b , e );
          m_part_size[p] = std::unique( b , e , [](const Candidate& x, const Candidate& y) { return x.a==y.a && x.b==y.b; } ) - b;
        }
      }

      std::vector<size_t> out( n_parts + 1 , 0 );
      for(size_t p=0;p<n_parts;p++) out[p+1] = out[p] + m_part_size[p];
      const size_t n_pairs = out[n_parts];
      m_keys.resize( n_pairs );
      m_links.resize( n_pairs );

      // index : at most about one bucket for 4 pairs, each bucket is inside one part
      m_shift = part_shift;
      while( m_shift > 0 && ( range >> (m_shift-1) ) < std::max( n_pairs/4 , size_t(1024) ) ) -- m_shift;
      m_n_buckets = ( range >> m_shift ) + 1;
      m_bucket_start.resize( m_n_buckets + 1 );
      const size_t buckets_per_part = size_t(1) << ( part_shift - m_shift );
#     pragma omp parallel for schedule(dynamic)
      for(size_t p=0;p<n_parts;p++)
      {
        size_t b = p * buckets_per_part;
        const size_t b_end = std::min( b + buckets_per_part , size_t(m_n_buckets) );
        for(size_t i=0;i<m_part_size[p];i++)
        {
          const Candidate & c = m_candidates[ m_part_start[p] + i ];
          const size_t cb = ( c.a - id_min ) >> m_shift;
          while( b <= cb ) m_bucket_start[ b++ ] = out[p] + i;
          m_keys[ out[p] + i ] = { c.a , c.b };
          m_links[ out[p] + i ] = c.link;
        }
        while( b < b_end ) m_bucket_start[ b++ ] = out[p+1];
      }
      m_bucket_start[ m_n_buckets ] = n_pairs;
    }

    struct Candidate
    {
      uint64_t a , b;
      int link;
      inline bool operator < ( const Candidate& c ) const
      {
        return a < c.a || ( a == c.a && ( b < c.b || ( b == c.b && link < c.link ) ) );
      }
    };

  private:
    static inline Candidate ordered( Candidate c ) { if( c.a > c.b ) std::swap( c.a , c.b ); return c; }

    onika::memory::CudaMMVector<ChemicalPairKey> m_keys;
    onika::memory::CudaMMVector<int8_t> m_links;
    onika::memory::CudaMMVector<uint64_t> m_bucket_start;
    uint64_t m_id_min = 0;
    uint64_t m_n_buckets = 0;
    unsigned int m_shift = 0;

    // host work arrays, kept between builds
    std::vector<Candidate> m_candidates;
    std::vector<size_t> m_part_start;
    std::vector<size_t> m_part_size;
  };

}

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

// Shortest-path rings through one atom of a bond graph (Franzblau, Phys. Rev. B 44, 4925 (1991)): closed paths with no
// shortcut between two of their atoms. Such a ring goes up the distances to the atom, then down; it is enough to check
// the distances of opposite atoms. Only the atoms within max_ring/2 bonds are visited.

#include <exaStamp/reactive/reactive_bond_list.h>
#include <onika/cuda/cuda.h>
#include <cstdint>

namespace exaStamp
{
  namespace rings
  {
    static constexpr int kMaxRingSize = 16;
    static constexpr int kMaxNodes = 512;        // atoms within kMaxRingSize/2 bonds
    static constexpr uint32_t kHashSize = 1024;  // power of 2, > kMaxNodes

    // distance to the center atom of the atoms around it (open addressing hash table)
    struct DistanceMap
    {
      int key[kHashSize];
      uint8_t dist[kHashSize];

      ONIKA_HOST_DEVICE_FUNC inline void clear() { for(uint32_t s=0;s<kHashSize;s++) key[s] = -1; }
      ONIKA_HOST_DEVICE_FUNC static inline uint32_t slot(int k) { return ( ( uint32_t(k) * 2654435761u ) >> 16 ) & ( kHashSize - 1 ); }
      ONIKA_HOST_DEVICE_FUNC inline int get(int k) const // -1 if absent
      {
        uint32_t s = slot( k );
        while( key[s] != -1 ) { if( key[s] == k ) return dist[s]; s = ( s + 1 ) & ( kHashSize - 1 ); }
        return -1;
      }
      ONIKA_HOST_DEVICE_FUNC inline bool insert(int k, int d) // false if already there
      {
        uint32_t s = slot( k );
        while( key[s] != -1 ) { if( key[s] == k ) return false; s = ( s + 1 ) & ( kHashSize - 1 ); }
        key[s] = k; dist[s] = uint8_t( d );
        return true;
      }
    };

    // is there a path of at most maxlen bonds from u to v ?
    ONIKA_HOST_DEVICE_FUNC inline bool connected_within( const reactive::BondListView& g, int u, int v, int maxlen )
    {
      if( maxlen < 1 ) return false;
      int node[kMaxRingSize/2+1];
      int64_t it[kMaxRingSize/2+1];
      int d = 0;
      node[0] = u; it[0] = g.offset[u];
      for(int64_t q=g.offset[u];q<g.offset[u+1];q++) if( g.j[q] == v ) return true;
      while( d >= 0 )
      {
        if( d + 1 >= maxlen || it[d] >= g.offset[node[d]+1] ) { --d; continue; }
        const int w = g.j[ it[d]++ ];
        if( d > 0 && w == node[d-1] ) continue;
        for(int64_t q=g.offset[w];q<g.offset[w+1];q++) if( g.j[q] == v ) return true;
        ++ d; node[d] = w; it[d] = g.offset[w];
      }
      return false;
    }

    ONIKA_HOST_DEVICE_FUNC inline bool is_shortest_path_ring( const reactive::BondListView& g, const int* ring, int L )
    {
      const int h = L / 2;
      const int npairs = ( L % 2 == 0 ) ? h : L;
      for(int a=1;a<npairs;a++) // ring[0] is the center: its distances are already known
      {
        const int b = ( a + h ) % L;
        if( b != 0 && connected_within( g, ring[a], ring[b], h-1 ) ) return false;
      }
      return true;
    }

    // count[L] = number of shortest-path rings of size L (3 .. max_ring) through atom i.
    // threefold_only: only the rings made of atoms with 3 bonds. Returns false if more than kMaxNodes atoms are visited.
    ONIKA_HOST_DEVICE_FUNC inline bool count_rings( const reactive::BondListView& g, int i, int max_ring, bool threefold_only, int* count )
    {
      for(int L=0;L<=max_ring;L++) count[L] = 0;
      if( threefold_only && g.offset[i+1] - g.offset[i] != 3 ) return true;
      const int depth = max_ring / 2;

      DistanceMap dm;
      dm.clear();
      {
        int queue[kMaxNodes];
        int n = 1, first = 0;
        queue[0] = i; dm.insert( i , 0 );
        for(int d=1;d<=depth;d++)
        {
          const int last = n;
          for(int s=first;s<last;s++)
          {
            for(int64_t q=g.offset[queue[s]];q<g.offset[queue[s]+1];q++)
            {
              if( ! dm.insert( g.j[q] , d ) ) continue;
              if( n == kMaxNodes ) return false;
              queue[n++] = g.j[q];
            }
          }
          first = last;
        }
      }

      int path[kMaxRingSize];
      int8_t level[kMaxRingSize];
      bool down[kMaxRingSize];      // the path has turned back towards i
      int64_t it[kMaxRingSize];
      int k = 0;
      path[0] = i; level[0] = 0; down[0] = false; it[0] = g.offset[i];
      while( k >= 0 )
      {
        if( it[k] >= g.offset[path[k]+1] ) { --k; continue; }
        const int w = g.j[ it[k]++ ];
        if( k > 0 && w == path[k-1] ) continue;
        const int lw = dm.get( w );
        const int lk = level[k];
        if( lw < 0 ) continue;
        if( threefold_only && g.offset[w+1] - g.offset[w] != 3 ) continue;

        if( lw == 0 ) // closed: every ring is found in both directions, keep one
        {
          const int L = k + 1;
          if( L >= 3 && path[1] < path[k] && is_shortest_path_ring( g, path, L ) ) ++ count[L];
          continue;
        }

        bool w_down = true;
        if( lw == lk + 1 ) { if( down[k] || 2*lw > max_ring ) continue; w_down = false; }
        else if( lw == lk ) { if( down[k] || 2*lk+1 > max_ring ) continue; }

        bool visited = false;
        for(int s=1;s<k;s++) if( path[s] == w ) visited = true;
        if( visited ) continue;
        ++ k;
        path[k] = w; level[k] = int8_t( lw ); down[k] = w_down; it[k] = g.offset[w];
      }
      return true;
    }
  }
}

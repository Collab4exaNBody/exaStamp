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

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/particle_id_codec.h>
#include <onika/math/basic_types_operators.h>
#include <exaStamp/molecule/id_map.h>
#include <exaStamp/molecule/polymer_state.h>

#include <unordered_map>
#include <vector>
#include <limits>

namespace exaStamp
{
  using namespace exanb;

  static constexpr uint64_t POLY_NO_BOND = std::numeric_limits<uint64_t>::max();

  // physical position of a particle
  template<class CellsT>
  inline Vec3d polymer_position( CellsT cells, size_t c, size_t p, const Mat3d& xform, bool identity )
  {
    const Vec3d r = { cells[c][field::rx][p] , cells[c][field::ry][p] , cells[c][field::rz][p] };
    return identity ? r : xform * r;
  }

  // local copy (owned or ghost image) of atom id closest to the physical position 'near'. Returns false if absent.
  template<class CellsT>
  inline bool polymer_closest_image( uint64_t id, const Vec3d& near, const IdMap& id_map, const IdMapGhosts& id_map_ghosts,
                                     CellsT cells, const Mat3d& xform, bool identity, size_t& c_out, size_t& p_out, Vec3d& r_out )
  {
    double best = std::numeric_limits<double>::max();
    bool found = false;
    auto consider = [&]( uint64_t loc )
    {
      size_t c=0, p=0; decode_cell_particle( loc, c, p );
      const Vec3d r = polymer_position( cells, c, p, xform, identity );
      const Vec3d d = r - near;
      const double d2 = dot(d,d);
      if( d2 < best ) { best = d2; c_out = c; p_out = p; r_out = r; found = true; }
    };
    auto it = id_map.find( id );
    if( it != id_map.end() ) consider( it->second );
    const auto& gmap = id_map_ghosts.meta_bucket_map( id );
    auto range = gmap.equal_range( id );
    for(auto g = range.first; g != range.second; ++g) consider( g->second );
    return found;
  }

  // Positions of owned atoms relative to the atom of lowest id of their monomer (physical space), the same physical
  // point on all MPI processes. The monomer is walked through its bonds among local atoms (owned and ghosts), taking at
  // each step the image closest to the previous atom : monomers must be smaller than the ghost layer.
  template<class GridT>
  inline void polymer_monomer_frames( GridT& grid, const IdMap& id_map, const IdMapGhosts& id_map_ghosts, const Domain& domain,
                                      std::unordered_map<uint64_t,Vec3d>& rel, std::unordered_map<uint64_t,uint64_t>& atom_monomer )
  {
    rel.clear(); atom_monomer.clear();
    auto cells = grid.cells();
    const size_t n_cells = grid.number_of_cells();
    const Mat3d xform = domain.xform();
    const bool identity = domain.xform_is_identity();
    std::unordered_map<uint64_t,bool> done; // monomers already walked
    std::vector< std::pair<uint64_t,Vec3d> > found;
    std::vector< std::pair<uint64_t,Vec3d> > stack;
    std::unordered_map<uint64_t,Vec3d> image;
    for(size_t c=0;c<n_cells;c++)
    {
      if( grid.is_ghost_cell(c) ) continue;
      const size_t n = cells[c].size();
      for(size_t p=0;p<n;p++)
      {
        const uint64_t mono = polymer_monomer( cells[c][field::polystate][p] );
        if( mono == POLY_NO_MONOMER || done.count(mono) ) continue;
        done[mono] = true;
        image.clear(); stack.clear();
        const uint64_t id0 = cells[c][field::id][p];
        image[id0] = polymer_position( cells, c, p, xform, identity );
        stack.push_back( { id0 , image[id0] } );
        while( ! stack.empty() )
        {
          const auto [id, r] = stack.back(); stack.pop_back();
          size_t ci=0, pi=0; Vec3d ri;
          if( ! polymer_closest_image( id, r, id_map, id_map_ghosts, cells, xform, identity, ci, pi, ri ) ) continue;
          const AtomBondConnectivity cm = cells[ci][field::cmol][pi];
          for(const auto k : cm)
          {
            if( k == POLY_NO_BOND || image.count(k) ) continue;
            size_t ck=0, pk=0; Vec3d rk;
            if( ! polymer_closest_image( k, r, id_map, id_map_ghosts, cells, xform, identity, ck, pk, rk ) )
            {
              fatal_error() << "polymerisation : atom "<<k<<" of monomer "<<mono<<" is not present on this process" << std::endl;
            }
            if( polymer_monomer( cells[ck][field::polystate][pk] ) != mono ) continue;
            image[k] = rk;
            stack.push_back( { k , rk } );
          }
        }
        uint64_t ref_id = std::numeric_limits<uint64_t>::max();
        for(const auto& im : image) ref_id = std::min( ref_id , im.first );
        const Vec3d ref = image[ref_id];
        for(const auto& im : image)
        {
          if( id_map.find( im.first ) != id_map.end() ) { rel[ im.first ] = im.second - ref; atom_monomer[ im.first ] = mono; }
        }
      }
    }
  }

}

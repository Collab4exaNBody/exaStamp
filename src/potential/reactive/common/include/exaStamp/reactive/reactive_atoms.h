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

// Flat atom arrays shared by the bond-order potentials (ReaxFF, REBO): the atoms of the grid (owned + ghosts) in the
// order of grid.cell_particle_offset_data(), with real-frame positions, ids and an owned flag. Potentials compute
// forces and per-atom energies on these arrays (ghosts included) and add them to the grid fields with
// ScatterAtomsFunctor; the ghost contributions are then sent to their owners by update_force_energy_from_ghost
// (update_virial_force_energy_from_ghost with a virial field).

#include <exanb/core/grid_fields.h>
#include <exanb/core/grid_algorithm.h>
#include <onika/cuda/cuda.h>
#include <onika/math/basic_types_operators.h>

#include <cstdint>

namespace exaStamp
{
  namespace reactive
  {
    // tag parity rule: true when the pair (i,j) is skipped from i's side, so that a pair seen from both rows
    // (owned-owned, or owned-ghost on two ranks) is processed exactly once.
    ONIKA_HOST_DEVICE_FUNC inline bool pair_skip( const int64_t* tag, const double* x, int i, int j )
    {
      const int64_t itag = tag[i], jtag = tag[j];
      if( itag > jtag ) { if( (itag+jtag) % 2 == 0 ) return true; }
      else if( itag < jtag ) { if( (itag+jtag) % 2 == 1 ) return true; }
      else
      {
        if( x[3*j+2] < x[3*i+2] ) return true;
        if( x[3*j+2] == x[3*i+2] && x[3*j+1] < x[3*i+1] ) return true;
        if( x[3*j+2] == x[3*i+2] && x[3*j+1] == x[3*i+1] && x[3*j] < x[3*i] ) return true;
      }
      return false;
    }

    // one thread per cell: flat positions (real frame), ids, owned flag; forces and energies zeroed
    template<class CellsT>
    struct GatherAtomsFunctor
    {
      CellsT* cells = nullptr;
      const size_t* poff = nullptr;
      exanb::IJK dims;
      ssize_t gl = 0;
      exanb::Mat3d xform;
      bool identity = true;
      double* x = nullptr;
      int64_t* tag = nullptr;
      char* local = nullptr;
      double* f = nullptr;
      double* eatom = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline char owned( size_t c ) const
      {
        const exanb::IJK loc = exanb::grid_index_to_ijk( dims, c );
        return ( loc.i >= gl && loc.j >= gl && loc.k >= gl && loc.i < dims.i - gl && loc.j < dims.j - gl && loc.k < dims.k - gl ) ? 1 : 0;
      }
      ONIKA_HOST_DEVICE_FUNC inline void atom( size_t c, char own, unsigned int p ) const
      {
        using namespace exanb;
        const size_t i = poff[c] + p;
        Vec3d r = { cells[c][field::rx][p], cells[c][field::ry][p], cells[c][field::rz][p] };
        if( !identity ) r = xform * r;
        x[3*i] = r.x; x[3*i+1] = r.y; x[3*i+2] = r.z;
        tag[i] = cells[c][field::id][p];
        local[i] = own;
        f[3*i] = f[3*i+1] = f[3*i+2] = 0.0;
        eatom[i] = 0.0;
      }
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t c ) const
      {
        const unsigned int np = cells[c].size();
        const char own = owned( c );
        for(unsigned int p=0;p<np;p++) atom( c, own, p );
      }
    };

    // one thread per cell: forces and energies (potential units, times conv) into the grid fields, ghosts included.
    // Virial (HasVirial): f (x) x per atom, owned and ghost images (update_virial_force_energy_from_ghost afterwards):
    // its sum is the virial of the system; per-atom values depend on the origin.
    template<class CellsT, bool HasVirial = false>
    struct ScatterAtomsFunctor
    {
      CellsT* cells = nullptr;
      const size_t* poff = nullptr;
      const double* f = nullptr;
      const double* eatom = nullptr;
      const double* x = nullptr;
      double conv = 1.0;
      ONIKA_HOST_DEVICE_FUNC inline void atom( size_t c, unsigned int p ) const
      {
        using namespace exanb;
        const size_t i = poff[c] + p;
        cells[c][field::fx][p] += f[3*i] * conv;
        cells[c][field::fy][p] += f[3*i+1] * conv;
        cells[c][field::fz][p] += f[3*i+2] * conv;
        if( eatom != nullptr ) cells[c][field::ep][p] += eatom[i] * conv;
        if constexpr ( HasVirial )
        {
          const onika::math::Vec3d fi = { f[3*i] * conv, f[3*i+1] * conv, f[3*i+2] * conv };
          const onika::math::Vec3d xi = { x[3*i], x[3*i+1], x[3*i+2] };
          cells[c][field::virial][p] += onika::math::tensor( fi, xi );
        }
      }
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t c ) const
      {
        const unsigned int np = cells[c].size();
        for(unsigned int p=0;p<np;p++) atom( c, p );
      }
    };

    // GatherAtomsFunctor and ScatterAtomsFunctor with one thread per flat atom (cell_of: cell of each flat atom, BondList::cell_of
    // after a build): even load on a GPU, where a thread per cell leaves most of the device idle
    template<class CellsT>
    struct GatherAtomFunctor
    {
      GatherAtomsFunctor<CellsT> g;
      const uint32_t* cell_of = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        const size_t c = cell_of[i];
        g.atom( c, g.owned( c ), static_cast<unsigned int>( i - g.poff[c] ) );
      }
    };

    template<class CellsT, bool HasVirial = false>
    struct ScatterAtomFunctor
    {
      ScatterAtomsFunctor<CellsT,HasVirial> s;
      const uint32_t* cell_of = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        const size_t c = cell_of[i];
        s.atom( c, static_cast<unsigned int>( i - s.poff[c] ) );
      }
    };
  }
}

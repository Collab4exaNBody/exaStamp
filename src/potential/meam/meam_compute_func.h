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

/// @file 
/// @brief Definition of MEAM  potential
/// @author Raphael Pratt (c) CEA 2016

#pragma once

#include "meam_parameters.h"
#include "meam.h"
#include "meam_neighbors.h"

#include <exanb/core/grid_algorithm.h>
#include <exanb/core/grid_fields.h>
#include <onika/math/basic_types_operators.h>
#include <onika/memory/allocator.h>

// Kernels of meam_force and meam_lj_force, one thread per atom, the same on CPU and GPU. Flat atom index = cell particle offset +
// index in cell. Each atom computes its own energy and adds the full gradient of this energy to itself, its neighbors j and the
// atoms k that screen them.

namespace exaStamp
{
  // flat arrays, kept from step to step, shared by the instances of the operators in the graph
  struct MeamWork
  {
    MeamNeighbors neighbors;
    onika::memory::CudaMMVector<uint32_t> cell_of;
    onika::memory::CudaMMVector<double> x;              // [4] position, type
    onika::memory::CudaMMVector<double> f, ep, virial;  // [3], [1], [9]
  };

  struct MeamOwnedCells
  {
    exanb::IJK dims = {0,0,0};
    ssize_t gl = 0;
    ONIKA_HOST_DEVICE_FUNC inline bool operator () ( size_t c ) const
    {
      const exanb::IJK l = exanb::grid_index_to_ijk( dims, c );
      return l.i >= gl && l.j >= gl && l.k >= gl && l.i < dims.i - gl && l.j < dims.j - gl && l.k < dims.k - gl;
    }
  };

  // grid -> flat arrays; forces and energies set to 0
  template<class CellsT>
  struct MeamGatherFunctor
  {
    CellsT* cells = nullptr;
    const size_t* poff = nullptr;
    const uint32_t* cell_of = nullptr;
    exanb::Mat3d xform;
    bool identity = true;
    double* __restrict__ x = nullptr;
    double* __restrict__ f = nullptr;
    double* __restrict__ ep = nullptr;
    double* __restrict__ virial = nullptr;              // null: not computed
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      using namespace exanb;
      const size_t c = cell_of[i];
      const size_t p = i - poff[c];
      Vec3d r = { cells[c][field::rx][p], cells[c][field::ry][p], cells[c][field::rz][p] };
      if( !identity ) r = xform * r;
      x[4*i] = r.x; x[4*i+1] = r.y; x[4*i+2] = r.z; x[4*i+3] = double( cells[c][field::type][p] );
      f[3*i] = f[3*i+1] = f[3*i+2] = 0.0;
      ep[i] = 0.0;
      if( virial != nullptr ) for(int k=0;k<9;k++) virial[9*i+k] = 0.0;
    }
  };

  // flat arrays -> grid
  template<class CellsT, bool HasVirial>
  struct MeamScatterFunctor
  {
    CellsT* cells = nullptr;
    const size_t* poff = nullptr;
    const uint32_t* cell_of = nullptr;
    MeamOwnedCells owned;
    bool ghost_forces = false;                          // forces of the ghost atoms too: they are sent to their owners afterwards
    const double* __restrict__ f = nullptr;
    const double* __restrict__ ep = nullptr;
    const double* __restrict__ virial = nullptr;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      using namespace exanb;
      const size_t c = cell_of[i];
      const size_t p = i - poff[c];
      const bool own = owned( c );
      if( ! own && ! ghost_forces ) return;
      cells[c][field::fx][p] += f[3*i];
      cells[c][field::fy][p] += f[3*i+1];
      cells[c][field::fz][p] += f[3*i+2];
      if( ! own ) return;
      cells[c][field::ep][p] += ep[i];
      if constexpr ( HasVirial )
      {
        const double* v = virial + 9*i;
        cells[c][field::virial][p] += Mat3d{ v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8] };
      }
    }
  };

  // neighbors within the MEAM cutoff
  struct MeamNeighborsFunctor
  {
    MeamCandidates candidates;
    MeamOwnedCells owned;
    bool ghost = false;                                 // rows of the ghost atoms too
    const double* __restrict__ x = nullptr;
    double rcut2 = 0.0;
    int meam_type = -1;                                 // -1: all the atoms
    MeamNeighborsEmit emit;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      int64_t n = 0;
      const double* a = x + 4*i;
      if( ( meam_type < 0 || int(a[3]) == meam_type ) && ( ghost || owned( candidates.cell_of[i] ) ) )
      {
        candidates.for_each( i , [&]( size_t j )
        {
          const double* b = x + 4*j;
          const exanb::Vec3d d = { b[0]-a[0], b[1]-a[1], b[2]-a[2] };
          const double d2 = d.x*d.x + d.y*d.y + d.z*d.z;
          if( d2 >= rcut2 || ( meam_type >= 0 && int(b[3]) != meam_type ) ) return;
          emit.col( i, n, uint32_t(j), 0, 0, d, d2 );
          ++ n;
        } );
      }
      emit.end_row( i, n );
    }
  };

  // Energy of one atom and its gradient: screening, densities, embedding, forces.
  // HasVirial: the forces on the neighbors are first summed in the row of the atom (nbh.F), for its virial, sum over the neighbors of
  // the force on j times r_ij. Without virial they are added directly to the neighbors (12 to 20% faster on GPU, same speed on CPU).
  template<bool HasVirial>
  struct MeamForceComputeFunctor
  {
    MeamPotential m_pot;
    MeamNeighborsView nbh;
    double* __restrict__ f = nullptr;
    double* __restrict__ ep = nullptr;
    double* __restrict__ virial = nullptr;

    ONIKA_HOST_DEVICE_FUNC inline void add_force( size_t i, double x, double y, double z ) const
    {
      ONIKA_CU_ATOMIC_ADD( f[3*i] , x );
      ONIKA_CU_ATOMIC_ADD( f[3*i+1] , y );
      ONIKA_CU_ATOMIC_ADD( f[3*i+2] , z );
    }
    ONIKA_HOST_DEVICE_FUNC inline void add_force( const MeamNeighborRow& row, int k, double x, double y, double z ) const
    {
      if constexpr ( HasVirial )
      {
        double* __restrict__ q = nbh.F + row.at3( k );
        q[0] += x; q[row.stride] += y; q[2*row.stride] += z;
      }
      else add_force( row.index( k ), x, y, z );
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      const int n = int( nbh.count[i] );
      if( n == 0 ) return;
      const MeamNeighborRow row{ nbh.j, nbh.d, nbh.slice, nbh.row( i ) };
      double* __restrict__ S_ = nbh.S;

      // ---- screening and densities ----
      MeamDensity D;
      for(int j=0;j<n;j++)
      {
        double x, y, z;
        row.get( j, x, y, z );
        const double r2 = x*x + y*y + z*z;
        const double S = m_pot.screeningFunction( row, n, j, x, y, z, r2 );
        if( S > 0.0 )
        {
          const double r = sqrt( r2 ), inv_r = 1.0 / r;
          double rho[4];
          m_pot.rhoi( r, rho );
          for(int l=0;l<4;l++) rho[l] *= S;
          D.add( x * inv_r, y * inv_r, z * inv_r, rho );
        }
        S_[ row.at( j ) ] = S;
        if constexpr ( HasVirial )
        {
          double* __restrict__ q = nbh.F + row.at3( j );
          q[0] = q[row.stride] = q[2*row.stride] = 0.0;
        }
      }
      if( ! ( D.rho0 > 0.0 ) ) return;

      // ---- embedding ----
      MeamEmbedding M;
      double Ei = m_pot.rho( D, M );

      // ---- forces ----
      double fx = 0.0, fy = 0.0, fz = 0.0;
      for(int j=0;j<n;j++)
      {
        const double S = S_[ row.at( j ) ];
        if( S == 0.0 ) continue;
        double x, y, z;
        row.get( j, x, y, z );
        const double r2 = x*x + y*y + z*z;
        const double r = sqrt( r2 ), inv_r = 1.0 / r;
        double rho[4], drho[4], dphi, gx, gy, gz;
        m_pot.rhoi( r, rho );
        m_pot.Drhoi( r, rho, drho );
        const double half_phi = 0.5 * m_pot.phi( r, rho, drho, dphi );
        const double dE = S * ( half_phi + m_pot.derivedRhoS( M, rho, drho, x*inv_r, y*inv_r, z*inv_r, inv_r, gx, gy, gz ) );   // dE_i / dln(S_ij)
        Ei += S * half_phi;

        // at constant S
        const double c = 0.5 * S * dphi * inv_r;
        double fjx = S * gx + c * x, fjy = S * gy + c * y, fjz = S * gz + c * z;     // minus the force on j
        fx += fjx; fy += fjy; fz += fjz;

        // through S
        if( S < 1.0 )
        {
          for(int k=0;k<n;k++)
          {
            if( k == j ) continue;
            double xk, yk, zk;
            row.get( k, xk, yk, zk );
            const double xjk = xk - x, yjk = yk - y, zjk = zk - z;
            double Sij, Sik, Sjk;
            if( ! m_pot.screeningDerived( r2, xk*xk + yk*yk + zk*zk, xjk*xjk + yjk*yjk + zjk*zjk, Sij, Sik, Sjk ) ) continue;
            Sij *= 2.0 * dE; Sik *= 2.0 * dE; Sjk *= 2.0 * dE;
            fjx += Sij * x - Sjk * xjk; fjy += Sij * y - Sjk * yjk; fjz += Sij * z - Sjk * zjk;
            fx += Sij * x + Sik * xk; fy += Sij * y + Sik * yk; fz += Sij * z + Sik * zk;
            add_force( row, k, - Sik * xk - Sjk * xjk, - Sik * yk - Sjk * yjk, - Sik * zk - Sjk * zjk );
          }
        }
        add_force( row, j, -fjx, -fjy, -fjz );
      }

      if constexpr ( HasVirial )
      {
        double v[9] = { 0.,0.,0., 0.,0.,0., 0.,0.,0. };
        for(int j=0;j<n;j++)
        {
          const double* __restrict__ q = nbh.F + row.at3( j );
          const double gx = q[0], gy = q[row.stride], gz = q[2*row.stride];
          if( gx == 0.0 && gy == 0.0 && gz == 0.0 ) continue;
          add_force( row.index( j ), gx, gy, gz );
          double x, y, z;
          row.get( j, x, y, z );
          v[0] += gx*x; v[1] += gx*y; v[2] += gx*z; v[3] += gy*x; v[4] += gy*y; v[5] += gy*z; v[6] += gz*x; v[7] += gz*y; v[8] += gz*z;
        }
        for(int k=0;k<9;k++) virial[9*i+k] += v[k];
      }
      add_force( i, fx, fy, fz );
      ep[i] += Ei;
    }
  };
}

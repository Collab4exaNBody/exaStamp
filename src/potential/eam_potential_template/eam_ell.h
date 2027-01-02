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

// ELL kernels of the multi-material EAM template (slot use_ell): the two pair passes (rho, then force) read the
// shared ELL neighbor list (include/exaStamp/ell_neighbors.h, decoded once per list rebuild) and positions + type
// packed in one 32-byte record, instead of decoding the chunk neighbor stream twice per step.
// Block = cell, one thread per particle, same neighbors in the same order, same cutoff test (0 < d2 <= rcut^2) and
// same accumulation as compute_cell_particle_pairs with the RhoOp / ForceOp of eam_force_op_multimat.h
// (per-particle sum from 0, then added to the field), so results are the same. Full lists only (no symmetry).

#pragma once

#include <exaStamp/ell_neighbors.h>
#include <onika/parallel/block_parallel_for.h>

namespace exaStamp
{
  namespace PRIV_NAMESPACE_NAME
  {
    // parameters given to the kernels. A potential with tables defines USTAMP_POTENTIAL_EAM_KERNEL_TABLES, a type with the
    // same kernel_parameters method that copies them to device memory.
    struct EamKernelParameters
    {
      template<class ParmsT, class MakePecT>
      inline onika::cuda::ro_shallow_copy_t<ParmsT> kernel_parameters( const ParmsT& p , bool , MakePecT && ) { return p; }
    };
#   ifndef USTAMP_POTENTIAL_EAM_KERNEL_TABLES
#   define USTAMP_POTENTIAL_EAM_KERNEL_TABLES EamKernelParameters
#   endif
    using KernelTables = USTAMP_POTENTIAL_EAM_KERNEL_TABLES;

    struct alignas(32) EamEllPos { double x, y, z; int type; int pad; };

    template<class CellsT>
    struct EamEllPackFunctor
    {
      CellsT m_cells;
      const size_t * m_offset = nullptr;
      EamEllPos * m_pos = nullptr;
      IJK m_dims = {0,0,0};
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
      {
        const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
        const unsigned int n = m_cells[cell].size();
        const double * __restrict__ rx = m_cells[cell][field::rx];
        const double * __restrict__ ry = m_cells[cell][field::ry];
        const double * __restrict__ rz = m_cells[cell][field::rz];
        const auto * __restrict__ ty = m_cells[cell][field::type];
        const size_t base = m_offset[cell];
        for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE) m_pos[base+p] = EamEllPos{ rx[p], ry[p], rz[p], int(ty[p]), 0 };
      }
    };

    template<class CellsT, class XFormT>
    struct EamEllRhoFunctor
    {
      const onika::cuda::ro_shallow_copy_t<USTAMP_POTENTIAL_PARMS> p = {};
      const uint8_t * __restrict__ m_pair_enabled = nullptr;
      CellsT m_cells;
      const size_t * __restrict__ m_offset = nullptr;
      const EamEllPos * __restrict__ m_pos = nullptr;
      const uint32_t * __restrict__ m_nbh = nullptr;
      const uint32_t * __restrict__ m_count = nullptr;
      size_t m_stride = 0;
      IJK m_dims = {0,0,0};
      double m_rcut2 = 0.0;
      XFormT m_xform = {};
      double * __restrict__ m_rho = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
      {
        const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
        const unsigned int n = m_cells[cell].size();
        const size_t base = m_offset[cell];
        for(unsigned int pa=ONIKA_CU_THREAD_IDX; pa<n; pa+=ONIKA_CU_BLOCK_SIZE)
        {
          const size_t i = base + pa;
          const EamEllPos a = m_pos[i];
          const int type_a = a.type;
          double rho = 0.0;
          if( m_pair_enabled==nullptr || m_pair_enabled[unique_pair_id(type_a,type_a)] )
          {
            const unsigned int nn = m_count[i];
            for(unsigned int j=0;j<nn;j++)
            {
              const EamEllPos b = m_pos[ m_nbh[ size_t(j) * m_stride + i ] ];
              const Vec3d dr = m_xform.transformCoord( Vec3d{ b.x - a.x , b.y - a.y , b.z - a.z } );
              const double d2 = norm2(dr);
              if( d2 > 0.0 && d2 <= m_rcut2 )
              {
                const int type_b = b.type;
                if( m_pair_enabled==nullptr || m_pair_enabled[unique_pair_id(type_a,type_b)] )
                {
                  const double r = sqrt( d2 );
                  rho += USTAMP_POTENTIAL_EAM_RHO_NODERIV( p, r, type_b, type_a );
                }
              }
            }
          }
          m_rho[i] += rho;
        }
      }
    };

    template<class CellsT, class XFormT, class AccT, class VirFieldT, bool EFlag, bool HasVirial>
    struct EamEllForceFunctor
    {
      const onika::cuda::ro_shallow_copy_t<USTAMP_POTENTIAL_PARMS> p = {};
      const uint8_t * __restrict__ m_pair_enabled = nullptr;
      CellsT m_cells;
      const size_t * __restrict__ m_offset = nullptr;
      const EamEllPos * __restrict__ m_pos = nullptr;
      const uint32_t * __restrict__ m_nbh = nullptr;
      const uint32_t * __restrict__ m_count = nullptr;
      size_t m_stride = 0;
      IJK m_dims = {0,0,0};
      double m_rcut2 = 0.0;
      XFormT m_xform = {};
      const double * __restrict__ m_dEmb = nullptr;
      AccT m_acc = {};
      VirFieldT m_vir_field = {};   // used only if the grid has a virial field (HasVirial)

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
      {
        const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
        const unsigned int n = m_cells[cell].size();
        double * __restrict__ fx = m_cells[cell][field::fx];
        double * __restrict__ fy = m_cells[cell][field::fy];
        double * __restrict__ fz = m_cells[cell][field::fz];
        double * __restrict__ ep = nullptr;
        if constexpr ( EFlag ) { ep = m_cells[cell][field::ep]; }
        const size_t base = m_offset[cell];
        for(unsigned int pa=ONIKA_CU_THREAD_IDX; pa<n; pa+=ONIKA_CU_BLOCK_SIZE)
        {
          const size_t i = base + pa;
          const EamEllPos a = m_pos[i];
          const int type_a = a.type;
          const double fpi = m_dEmb[i];
          Vec3d f = { 0. , 0. , 0. };
          double e = 0.0;
          [[maybe_unused]] Mat3d v = Mat3d{ 0. , 0. , 0. , 0. , 0. , 0. , 0. , 0. , 0. };
          if( m_pair_enabled==nullptr || m_pair_enabled[unique_pair_id(type_a,type_a)] )
          {
            const unsigned int nn = m_count[i];
            for(unsigned int j=0;j<nn;j++)
            {
              const uint32_t jb = m_nbh[ size_t(j) * m_stride + i ];
              const EamEllPos b = m_pos[ jb ];
              const Vec3d dr = m_xform.transformCoord( Vec3d{ b.x - a.x , b.y - a.y , b.z - a.z } );
              const double d2 = norm2(dr);
              if( d2 > 0.0 && d2 <= m_rcut2 )
              {
                const int type_b = b.type;
                if( m_pair_enabled==nullptr || m_pair_enabled[unique_pair_id(type_a,type_b)] )
                {
                  const double r = sqrt( d2 );
                  double phi = 0.;
                  Vec3d dr_fe = dr;
                  USTAMP_POTENTIAL_EAM_MM_FORCE(p,dr_fe,phi,r,fpi,m_dEmb[jb],type_a,type_b);
                  f += dr_fe;
                  if constexpr ( EFlag )
                  {
                    e += .5 * phi;
                    if constexpr ( HasVirial ) { v += tensor( dr_fe, dr ) * -0.5; }
                  }
                }
              }
            }
          }
          fx[pa] += f.x; fy[pa] += f.y; fz[pa] += f.z;
          if constexpr ( EFlag ) { ep[pa] += e; }
          if constexpr ( EFlag && HasVirial ) { m_acc[cell][m_vir_field][pa] += v; }
        }
      }
    };
  }
}

namespace onika
{
  namespace parallel
  {
#   ifdef USTAMP_POTENTIAL_ENABLE_CUDA
    static inline constexpr bool USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_eam_ell_cuda) = true;
#   else
    static inline constexpr bool USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_eam_ell_cuda) = false;
#   endif
    template<class CellsT> struct BlockParallelForFunctorTraits< exaStamp::PRIV_NAMESPACE_NAME::EamEllPackFunctor<CellsT> >
    { static inline constexpr bool CudaCompatible = true; };
    template<class CellsT, class XFormT> struct BlockParallelForFunctorTraits< exaStamp::PRIV_NAMESPACE_NAME::EamEllRhoFunctor<CellsT,XFormT> >
    { static inline constexpr bool CudaCompatible = USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_eam_ell_cuda); };
    template<class CellsT, class XFormT, class A, class V, bool E, bool H> struct BlockParallelForFunctorTraits< exaStamp::PRIV_NAMESPACE_NAME::EamEllForceFunctor<CellsT,XFormT,A,V,E,H> >
    { static inline constexpr bool CudaCompatible = USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_eam_ell_cuda); };
  }
}

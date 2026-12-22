// ELL path of sw_force (slot use_ell): one thread per central atom over the flat particle index (no idle lanes for
// small cells), neighbors from the shared ELL list (include/exaStamp/ell_neighbors.h, decoded once per list rebuild),
// positions + type + cell packed in one 32-byte record. The per-step short list (pairs inside their SW cutoff) is
// written to a global ELL-shaped array instead of a per-thread compute buffer (no scratch memory), as the LAMMPS
// KOKKOS d_neighbors_short. All the arithmetic is done on the short list: in the loop over the ELL list (~28 neighbors, 4
// inside the cutoff for Si) some thread of the wave would need it at nearly every iteration.
//   one species (moments = true): the triplet sum of atom i is rewritten with moments, O(n) instead of O(n^2):
//     sum_{j<k} le g_j g_k (u_j.u_k - c0)^2 = le/2 [ M:M - 2 c0 V.V + c0^2 S^2 - (1-c0)^2 sum_j g_j^2 ],
//     g = exp(sigma gamma / (r - a)), S = sum g, V = sum g u, M = sum g u u; one atomic update per neighbor.
//   several species: j<k loop as SWForceOp (sw_force_op.h), the factors of the i-j leg computed once.
// Results equal to SWForceOp to round-off (other summation order).

#pragma once

#include <exaStamp/ell_neighbors.h>
#include <onika/parallel/block_parallel_for.h>
#include <onika/parallel/parallel_for.h>
#include "sw_force_op.h"

namespace exaStamp
{
  struct alignas(32) SWEllPos { double x, y, z; int type; unsigned int cell; };

  template<class CellsT>
  struct SWEllPackFunctor
  {
    CellsT m_cells;
    const size_t * m_offset = nullptr;
    SWEllPos * m_pos = nullptr;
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
      for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE) m_pos[base+p] = SWEllPos{ rx[p], ry[p], rz[p], int(ty[p]), static_cast<unsigned int>(cell) };
    }
  };

  // radial factors of one leg of a triplet
  struct SWLeg
  {
    double r, rinvsq, gsrainvsq, expgsrainv;
    ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE SWLeg( const SWTriplet & p, double rsq )
    {
      r = std::sqrt( rsq );
      rinvsq = 1.0 / rsq;
      const double rainv = 1.0 / ( r - p.cut );
      const double gsrainv = p.sigma_gamma * rainv;
      gsrainvsq = gsrainv * rainv / r;
      expgsrainv = std::exp( gsrainv );
    }
  };

  // WantEV false: forces only (steps without thermo output). Moments: all triplets have the parameters of triplet 0
  template<class CellsT, class AccT, class VirFieldT, bool HasVirial, bool WantEV, bool Moments>
  struct SWEllForceFunctor
  {
    SWForceOp m_op;
    CellsT m_cells;
    AccT m_acc = {};
    VirFieldT m_vir_field = {};
    const size_t * __restrict__ m_offset = nullptr;
    const SWEllPos * __restrict__ m_pos = nullptr;
    const uint32_t * __restrict__ m_nbh = nullptr;
    const uint32_t * __restrict__ m_count = nullptr;
    size_t m_stride = 0;
    uint32_t * __restrict__ m_short = nullptr;   // short list, [slot * m_stride + i]
    unsigned int m_max_short = 0;
    IJK m_dims = {0,0,0};
    ssize_t m_gl = 0;                            // central atoms: cells at least gl away from the grid border
    double m_rcut2 = 0.0;
    LinearXForm m_xform = {};
    size_t m_nall = 0;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
    {
      if( i >= m_nall ) return;
      const SWEllPos a = m_pos[i];
      const IJK loc = grid_index_to_ijk( m_dims , a.cell );
      if( loc.i < m_gl || loc.j < m_gl || loc.k < m_gl || loc.i >= m_dims.i - m_gl || loc.j >= m_dims.j - m_gl || loc.k >= m_dims.k - m_gl ) return;
      const size_t p_a = i - m_offset[a.cell];
      const int itype = a.type;

      // short list, in ELL (= neighbor stream) order
      unsigned int ns = 0;
      double _en = 0.0;
      Vec3d fi = { 0.0, 0.0, 0.0 };
      Mat3d vir = { 0.,0.,0., 0.,0.,0., 0.,0.,0. };
      const unsigned int nn = m_count[i];
      for(unsigned int jj=0;jj<nn;jj++)
      {
        const uint32_t jb = m_nbh[ size_t(jj) * m_stride + i ];
        const SWEllPos b = m_pos[jb];
        const Vec3d dr = m_xform.transformCoord( Vec3d{ b.x - a.x , b.y - a.y , b.z - a.z } );
        const double d2 = norm2(dr);
        if( d2 > 0.0 && d2 <= m_rcut2 )
        {
          const SWTriplet & pij = m_op.param( itype, b.type, b.type );
          if( d2 < pij.cutsq )
          {
            if( ns < m_max_short ) m_short[ size_t(ns) * m_stride + i ] = jb;
            ++ ns;
          }
        }
      }
      if( ns > m_max_short )
      {
        printf("sw_force (ELL): %u neighbors inside the SW cutoff exceed the short list capacity (%u), raise slot ell_max_short\n", ns, m_max_short);
        ONIKA_CU_ABORT();
      }

      // two-body term, moments of the triplet term
      double S = 0.0, Q = 0.0, vx = 0.0, vy = 0.0, vz = 0.0;
      double mxx = 0.0, myy = 0.0, mzz = 0.0, mxy = 0.0, mxz = 0.0, myz = 0.0;
      for(unsigned int jj=0;jj<ns;jj++)
      {
        const SWEllPos b = m_pos[ m_short[ size_t(jj) * m_stride + i ] ];
        const SWTriplet & p = Moments ? m_op.m_triplets[0] : m_op.param( itype, b.type, b.type );
        const Vec3d dr = m_xform.transformCoord( Vec3d{ b.x - a.x , b.y - a.y , b.z - a.z } );
        const double d2 = norm2(dr);
        double fpair = 0.0, eng = 0.0;
        SWForceOp::twobody( p, d2, fpair, eng );
        fi = fi - dr * fpair;
        if constexpr ( WantEV ) { _en += 0.5 * eng; }
        if constexpr ( HasVirial && WantEV ) { vir = vir + tensor(dr, dr) * ( 0.5 * fpair ); }
        if constexpr ( Moments )
        {
          const double r = std::sqrt( d2 ), rinv = 1.0 / r;
          const double g = std::exp( p.sigma_gamma * ( 1.0 / ( r - p.cut ) ) );
          const double ux = dr.x * rinv, uy = dr.y * rinv, uz = dr.z * rinv;
          const double gx = g * ux, gy = g * uy, gz = g * uz;
          S += g; Q += g * g;
          vx += gx; vy += gy; vz += gz;
          mxx += gx * ux; myy += gy * uy; mzz += gz * uz;
          mxy += gx * uy; mxz += gx * uz; myz += gy * uz;
        }
      }

      if constexpr ( Moments )
      {
        if( m_op.m_threebody && ns > 1 )
        {
          const SWTriplet & p = m_op.m_triplets[0];
          const double le = p.lambda_epsilon, le2 = p.lambda_epsilon2, c0 = p.costheta;
          const double self = ( 1.0 - c0 ) * ( 1.0 - c0 );
          if constexpr ( WantEV )
          {
            _en += 0.5 * le * ( mxx*mxx + myy*myy + mzz*mzz + 2.0 * ( mxy*mxy + mxz*mxz + myz*myz )
                              - 2.0 * c0 * ( vx*vx + vy*vy + vz*vz ) + c0 * c0 * S * S - self * Q );
          }
          for(unsigned int jj=0;jj<ns;jj++)
          {
            const uint32_t jb = m_short[ size_t(jj) * m_stride + i ];
            const SWEllPos b = m_pos[jb];
            const Vec3d dr = m_xform.transformCoord( Vec3d{ b.x - a.x , b.y - a.y , b.z - a.z } );
            const double r = std::sqrt( norm2(dr) ), rinv = 1.0 / r, rainv = 1.0 / ( r - p.cut );
            const double gsrainv = p.sigma_gamma * rainv, g = std::exp( gsrainv );
            const double ux = dr.x * rinv, uy = dr.y * rinv, uz = dr.z * rinv;
            // t = M u - c0 V: dE/du = le2 g t (its part along u cancels in the projection)
            const double tx = mxx*ux + mxy*uy + mxz*uz - c0 * vx;
            const double ty = mxy*ux + myy*uy + myz*uz - c0 * vy;
            const double tz = mxz*ux + myz*uy + mzz*uz - c0 * vz;
            const double tu = tx*ux + ty*uy + tz*uz;
            const double eg = le * ( tu - c0 * ( vx*ux + vy*uy + vz*uz ) + c0 * c0 * S - self * g );   // dE/dg
            const double et = le2 * g * rinv;
            const double al = eg * g * gsrainv * rainv + et * tu;      // - ( dE/dr - et tu )
            const Vec3d fj = { al * ux - et * tx , al * uy - et * ty , al * uz - et * tz };
            fi = fi - fj;
            if constexpr ( HasVirial && WantEV ) { vir = vir + tensor(fj, dr); }
            const size_t p_j = jb - m_offset[b.cell];
            atomic_add_contribution( m_cells[b.cell][field::fx][p_j], fj.x );
            atomic_add_contribution( m_cells[b.cell][field::fy][p_j], fj.y );
            atomic_add_contribution( m_cells[b.cell][field::fz][p_j], fj.z );
          }
        }
      }
      else if( m_op.m_threebody )
      {
        for(unsigned int jj=0; jj+1<ns; jj++)
        {
          const uint32_t jb = m_short[ size_t(jj) * m_stride + i ];
          const SWEllPos bj = m_pos[jb];
          const int jtype = bj.type;
          const Vec3d delr1 = m_xform.transformCoord( Vec3d{ bj.x - a.x , bj.y - a.y , bj.z - a.z } );
          const SWLeg l1( m_op.param(itype,jtype,jtype) , norm2(delr1) );
          Vec3d fjsum = { 0.0, 0.0, 0.0 };
          for(unsigned int kk=jj+1; kk<ns; kk++)
          {
            const uint32_t kb = m_short[ size_t(kk) * m_stride + i ];
            const SWEllPos bk = m_pos[kb];
            const int ktype = bk.type;
            const Vec3d delr2 = m_xform.transformCoord( Vec3d{ bk.x - a.x , bk.y - a.y , bk.z - a.z } );
            const SWLeg l2( m_op.param(itype,ktype,ktype) , norm2(delr2) );
            const SWTriplet & pijk = m_op.param(itype,jtype,ktype);
            const double rinv12 = 1.0 / ( l1.r * l2.r );
            const double cs = dot(delr1,delr2) * rinv12, delcs = cs - pijk.costheta;
            const double facexp = l1.expgsrainv * l2.expgsrainv;
            const double facrad = pijk.lambda_epsilon * facexp * delcs * delcs;
            const double facang = pijk.lambda_epsilon2 * facexp * delcs;
            const double facang12 = rinv12 * facang, csfacang = cs * facang;
            const Vec3d fj = delr1 * ( facrad * l1.gsrainvsq + l1.rinvsq * csfacang ) - delr2 * facang12;
            const Vec3d fk = delr2 * ( facrad * l2.gsrainvsq + l2.rinvsq * csfacang ) - delr1 * facang12;
            fi = fi - fj - fk;
            fjsum = fjsum + fj;
            if constexpr ( WantEV ) { _en += facrad; }
            if constexpr ( HasVirial && WantEV ) { vir = vir + tensor(fj, delr1) + tensor(fk, delr2); }
            const size_t p_k = kb - m_offset[bk.cell];
            atomic_add_contribution( m_cells[bk.cell][field::fx][p_k], fk.x );
            atomic_add_contribution( m_cells[bk.cell][field::fy][p_k], fk.y );
            atomic_add_contribution( m_cells[bk.cell][field::fz][p_k], fk.z );
          }
          const size_t p_j = jb - m_offset[bj.cell];
          atomic_add_contribution( m_cells[bj.cell][field::fx][p_j], fjsum.x );
          atomic_add_contribution( m_cells[bj.cell][field::fy][p_j], fjsum.y );
          atomic_add_contribution( m_cells[bj.cell][field::fz][p_j], fjsum.z );
        }
      }

      atomic_add_contribution( m_cells[a.cell][field::fx][p_a], fi.x );
      atomic_add_contribution( m_cells[a.cell][field::fy][p_a], fi.y );
      atomic_add_contribution( m_cells[a.cell][field::fz][p_a], fi.z );
      if constexpr ( WantEV ) { m_cells[a.cell][field::ep][p_a] += _en; }
      if constexpr ( HasVirial && WantEV ) { m_acc[a.cell][m_vir_field][p_a] += vir; }
    }
  };
}

namespace onika
{
  namespace parallel
  {
    template<class CellsT> struct BlockParallelForFunctorTraits< exaStamp::SWEllPackFunctor<CellsT> >
    { static inline constexpr bool CudaCompatible = true; };
    template<class CellsT, class AccT, class V, bool HV, bool EV, bool MO> struct ParallelForFunctorTraits< exaStamp::SWEllForceFunctor<CellsT,AccT,V,HV,EV,MO> >
    { static inline constexpr bool CudaCompatible = true; };
  }
}

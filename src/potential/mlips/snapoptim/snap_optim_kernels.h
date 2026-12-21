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

// Kernels of the optimized SNAP force operator (snap_force_optim). See snap_force_optim.cu for the overall
// scheme and README.md for the design choices.
//
// GPU mapping: the per-atom kernels (SnapOptimUiYiFunctor, SnapOptimForceFunctor) run one block per atom (one
// wavefront: block size capped to 64 by the operator). The threads of the block cooperate on the elements of
// one level u_j of the hyperspherical harmonics recursion, kept in block shared memory, so that no thread holds
// a full U array (the source of register spills of the per-thread formulations). On the CPU the same code runs
// with a block of 1 thread (shared arrays become locals).

#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_math.h>
#include <onika/math/basic_types.h>
#include <exanb/core/grid_algorithm.h>
#include <exanb/core/xform.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>

#include "snap_optim_tables.h"

namespace exaStamp
{
  namespace snap_optim
  {
    using namespace exanb;

    struct alignas(32) PackedPosition { double x, y, z, type; };

    // ---------------------------------------------------------------------------------------------------------
    // per step: positions (and species) of all particles, ghosts included, into one array indexed by the
    // grid's particle offsets; zero the force / energy / virial accumulation buffers
    template<class CellsT, class VirialT>
    struct SnapOptimPackFunctor
    {
      CellsT m_cells;
      const size_t * m_offset = nullptr;
      IJK m_dims = {0,0,0};
      PackedPosition * m_pos = nullptr;
      Vec3d * m_force = nullptr;
      double * m_energy = nullptr;   // may be null
      VirialT * m_virial = nullptr;  // may be null
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
      {
        const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
        const unsigned int n = m_cells[cell].size();
        const double * __restrict__ rx = m_cells[cell].field_pointer_or_null(field::rx);
        const double * __restrict__ ry = m_cells[cell].field_pointer_or_null(field::ry);
        const double * __restrict__ rz = m_cells[cell].field_pointer_or_null(field::rz);
        const auto * __restrict__ type = m_cells[cell].field_pointer_or_null(field::type);
        const size_t base = m_offset[cell];
        for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE)
        {
          m_pos[base+p] = PackedPosition{ rx[p], ry[p], rz[p], double(type[p]) };
          m_force[base+p] = Vec3d{0.,0.,0.};
          if( m_energy != nullptr ) m_energy[base+p] = 0.;
          if( m_virial != nullptr ) m_virial[base+p] = VirialT{};
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // per neighbor list rebuild: decode the chunk neighbor stream into a transposed fixed-width list,
    // neighbor k of particle i at nbh[k*stride+i] (consecutive particles read consecutive addresses).
    // Block = cell, one thread per particle, using the stream's per-particle offset table when it exists.
    template<class CellsT>
    struct SnapOptimEllBuildFunctor
    {
      CellsT m_cells;
      const size_t * m_offset = nullptr;
      const uint16_t * const * m_streams = nullptr;
      IJK m_dims = {0,0,0};
      uint32_t * m_nbh = nullptr;
      uint32_t * m_count = nullptr;
      size_t m_stride = 0;
      unsigned int m_width = 0;
      unsigned int * m_overflow = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline const uint16_t * decode_particle( size_t cell_a, size_t i, const uint16_t * __restrict__ stream ) const
      {
        unsigned int n = 0;
        unsigned int cell_groups = *(stream++);
        for(; cell_groups>0 ; --cell_groups)
        {
          const uint16_t cell_b_enc = *(stream++);
          const unsigned int nchunks = *(stream++);
          const int rel_i = int( cell_b_enc & 31 ) - 16;
          const int rel_j = int( (cell_b_enc>>5) & 31 ) - 16;
          const int rel_k = int( (cell_b_enc>>10) & 31 ) - 16;
          const size_t cell_b = cell_a + ( ( ( rel_k * int(m_dims.j) ) + rel_j ) * int(m_dims.i) + rel_i );
          const size_t base_b = m_offset[cell_b];
          for(unsigned int c=0;c<nchunks;c++)
          {
            const unsigned int p_b = *(stream++);   // chunk size is always 1
            if( n < m_width ) m_nbh[ size_t(n) * m_stride + i ] = static_cast<uint32_t>( base_b + p_b );
            ++ n;
          }
        }
        if( n > m_width ) { ONIKA_CU_ATOMIC_ADD( *m_overflow , 1u ); n = m_width; }
        m_count[i] = n;
        return stream;
      }

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
      {
        const size_t cell_a = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
        const unsigned int np = m_cells[cell_a].size();
        if( np == 0 ) return;
        const auto sinfo = chunknbh_stream_info( m_streams[cell_a] , np );
        const size_t base_a = m_offset[cell_a];
        if( sinfo.stream == nullptr )
        {
          for(unsigned int p=ONIKA_CU_THREAD_IDX; p<np; p+=ONIKA_CU_BLOCK_SIZE) m_count[base_a+p] = 0;
        }
        else if( sinfo.offset != nullptr )
        {
          for(unsigned int p=ONIKA_CU_THREAD_IDX; p<np; p+=ONIKA_CU_BLOCK_SIZE)
          {
            decode_particle( cell_a , base_a + p , ( p == 0 ) ? sinfo.stream : ( sinfo.stream + sinfo.offset[p] + sinfo.shift ) );
          }
        }
        else if( ONIKA_CU_THREAD_IDX == 0 )
        {
          const uint16_t * stream = sinfo.stream;
          for(unsigned int p=0; p<np; p++) stream = decode_particle( cell_a , base_a + p , stream );
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // geometry of one (atom, neighbor) pair: Cayley-Klein parameters a, b of the rotation mapping the neighbor
    // onto the 3-sphere, their derivatives, and the switching function
    struct PairGeometry
    {
      double dx, dy, dz, r;
      double a_r, a_i, b_r, b_i;
      double sfac_w;  // switching function x neighbor weight
    };

    ONIKA_HOST_DEVICE_FUNC inline double switching( double r, double rcut, double rmin0, bool switch_flag )
    {
      if( ! switch_flag || r <= rmin0 ) return 1.0;
      if( r > rcut ) return 0.0;
      return 0.5 * ( cos( ( r - rmin0 ) * M_PI / ( rcut - rmin0 ) ) + 1.0 );
    }

    ONIKA_HOST_DEVICE_FUNC inline double switching_derivative( double r, double rcut, double rmin0, bool switch_flag )
    {
      if( ! switch_flag || r <= rmin0 || r > rcut ) return 0.0;
      const double k = M_PI / ( rcut - rmin0 );
      return -0.5 * sin( ( r - rmin0 ) * k ) * k;
    }

    // neighbor nb of particle i, if inside the pair cutoff: fills g, returns true
    template<bool HasXForm>
    ONIKA_HOST_DEVICE_FUNC inline bool pair_geometry( const SnapOptimTablesView& t, const PackedPosition& pi, int itype
                                                    , const PackedPosition& pj, const LinearXForm& xform
                                                    , PairGeometry& g, double& rcut )
    {
      Vec3d dr = { pj.x - pi.x , pj.y - pi.y , pj.z - pi.z };
      if constexpr ( HasXForm ) dr = xform.transformCoord( dr );
      const double rsq = dr.x*dr.x + dr.y*dr.y + dr.z*dr.z;
      const int jtype = int( pj.type );
      rcut = ( t.species_rad[itype] + t.species_rad[jtype] ) * t.rcutfac;
      if( ! ( rsq < rcut*rcut && rsq > 1.e-20 ) ) return false;
      const double r = sqrt( rsq );
      const double theta0 = ( r - t.rmin0 ) * t.rfac0 * M_PI / ( rcut - t.rmin0 );
      const double z0 = r / tan( theta0 );
      const double r0inv = 1.0 / sqrt( r*r + z0*z0 );
      g.dx = dr.x; g.dy = dr.y; g.dz = dr.z; g.r = r;
      g.a_r = r0inv * z0;  g.a_i = -r0inv * dr.z;
      g.b_r = r0inv * dr.y; g.b_i = -r0inv * dr.x;
      g.sfac_w = t.species_weight[jtype] * switching( r, rcut, t.rmin0, t.switch_flag );
      return true;
    }

    // complex helpers: conj(x) * y
    template<class T> ONIKA_HOST_DEVICE_FUNC inline T cj_mul_r( T xr, T xi, T yr, T yi ) { return xr*yr + xi*yi; }
    template<class T> ONIKA_HOST_DEVICE_FUNC inline T cj_mul_i( T xr, T xi, T yr, T yi ) { return xr*yi - xi*yr; }

    // ---------------------------------------------------------------------------------------------------------
    // one step of the recursion for half element h of level j: u_j[h] = conj(a) A + conj(b) B (see the tables)
    // complex value stored as one (real, imaginary) pair: one vector access in shared memory
    template<class T> struct alignas(2*sizeof(T)) Cplx { T r, i; };

    template<class RealT>
    struct ElementRecipe
    {
      int sa, sb;
      RealT ca_r, ca_i, cb_r, cb_i;
      ONIKA_HOST_DEVICE_FUNC inline ElementRecipe( const SnapOptimTablesView& t, int h )
      {
        const uint32_t src = t.elem_src[h];
        const ElemCoef<RealT> c = t.elem_coef_as<RealT>()[h];
        sa = int( src & 0xFFFF ); sb = int( src >> 16 );
        ca_r = c.ca_r; ca_i = c.ca_i; cb_r = c.cb_r; cb_i = c.cb_i;
      }
      ONIKA_HOST_DEVICE_FUNC inline void sources( const RealT * __restrict__ pr, const RealT * __restrict__ pim
                                                , RealT& Ar, RealT& Ai, RealT& Br, RealT& Bi ) const
      {
        Ar = ca_r * pr[sa]; Ai = ca_i * pim[sa];
        Br = cb_r * pr[sb]; Bi = cb_i * pim[sb];
      }
      ONIKA_HOST_DEVICE_FUNC inline void sources( const Cplx<RealT> * __restrict__ p, RealT& Ar, RealT& Ai, RealT& Br, RealT& Bi ) const
      {
        const Cplx<RealT> a = p[sa] , b = p[sb];
        Ar = ca_r * a.r; Ai = ca_i * a.i;
        Br = cb_r * b.r; Bi = cb_i * b.i;
      }
    };

    // accumulation into block shared memory: atomic on the GPU (threads of a block), plain on the CPU (a block is
    // one thread there)
    template<class T>
    ONIKA_HOST_DEVICE_FUNC inline void shared_add( T& x , T v )
    {
      if constexpr ( gpu_device_execution() ) { ONIKA_CU_ATOMIC_ADD( x , v ); }
      else { x += v; }
    }

    // pairs handled together by one block of the per-atom kernels (threads over pairs x elements)
    // default number of neighbors per block (option pairs_per_block: 2, 4 or 8 for 2J = 8)
    template<class RealT> struct PairsPerBlock { static inline constexpr int value = ( sizeof(RealT) == 4 ) ? 8 : 2; };

    // mapping of the threads of a block onto G pairs: thread tid works on pair q0 + k*qstep, elements lane + l*lanes
    struct PairThreadMap
    {
      int q0, qstep, lane, lanes;
      ONIKA_HOST_DEVICE_FUNC inline PairThreadMap( int tid, int bs, int G )
      {
        if( bs >= G ) { q0 = tid % G; qstep = G; lane = tid / G; lanes = bs / G; }
        else { q0 = 0; qstep = 1; lane = 0; lanes = 1; }   // CPU: one thread does everything
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // per step, per owned atom (block): neighbors inside the cutoff (also written for the force kernel), Utot =
    // wself (diagonal) + sum over neighbors of sfac*w*u(r_ij), G neighbors at a time, then the adjoint
    // Y = dE/dUtot on half elements (bilinear program of the tables), then optionally the atom energy.
    template<class RealT, int TwoJ, bool HasXForm, int GP = PairsPerBlock<RealT>::value>
    struct SnapOptimUiYiFunctor
    {
      static inline constexpr int NLev = TwoJ + 1;
      static inline constexpr int NU = utot_size(TwoJ);
      static inline constexpr int NH = half_size(TwoJ);
      static inline constexpr int NLevHalf = half_count(TwoJ);
      static inline constexpr int G = GP;
      static inline constexpr int BlockMax = 64;
      static inline constexpr int MaxNeighbors = 256;

      SnapOptimTablesView m_t;
      const uint32_t * m_owned = nullptr;
      const PackedPosition * m_pos = nullptr;
      const uint32_t * m_nbh = nullptr;
      const uint32_t * m_count = nullptr;
      size_t m_stride = 0;
      LinearXForm m_xform = {};
      RealT * m_y_r = nullptr;       // [k*NH+h], times contr_w (force kernel input)
      RealT * m_y_i = nullptr;
      double * m_energy = nullptr;   // [global particle index], null if no energy requested
      double m_energy_scale = 1.0;
      uint32_t * m_pair_j = nullptr; // [k*m_pair_width+n]: neighbors inside the cutoff, for the force kernel
      uint32_t * m_npair = nullptr;  // [k]
      unsigned int m_pair_width = 0;
      RealT * m_ut_r = nullptr;      // if not null: Utot written to [u*m_ut_stride+k], Y and energy left to SnapOptimYAtomFunctor
      RealT * m_ut_i = nullptr;
      size_t m_ut_stride = 0;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t k ) const
      {
        const int tid = ONIKA_CU_THREAD_IDX;
        const int bs = ONIKA_CU_BLOCK_SIZE;

        ONIKA_CU_BLOCK_SHARED RealT s_ut_r[NU];
        ONIKA_CU_BLOCK_SHARED RealT s_ut_i[NU];
        ONIKA_CU_BLOCK_SHARED RealT s_lev_r[G][2][NLevHalf];
        ONIKA_CU_BLOCK_SHARED RealT s_lev_i[G][2][NLevHalf];
        ONIKA_CU_BLOCK_SHARED RealT s_pair_ab[G][5];        // a_r, a_i, b_r, b_i, sfac*w
        ONIKA_CU_BLOCK_SHARED RealT s_y_r[NH];
        ONIKA_CU_BLOCK_SHARED RealT s_y_i[NH];
        ONIKA_CU_BLOCK_SHARED double s_red[BlockMax];
        ONIKA_CU_BLOCK_SHARED uint8_t s_inside[MaxNeighbors];
        ONIKA_CU_BLOCK_SHARED uint32_t s_nbh[MaxNeighbors];   // neighbor list of the atom (read once from global)
        ONIKA_CU_BLOCK_SHARED uint32_t s_pairs[MaxNeighbors];
        ONIKA_CU_BLOCK_SHARED int s_npair;

        const size_t i = m_owned[k];
        const PackedPosition pi = m_pos[i];
        const int itype = int( pi.type );
        const PairThreadMap map( tid, bs, G );

        // neighbors inside the cutoff, in neighbor list order
        const unsigned int nn = m_count[i];
        for(unsigned int nb=tid; nb<nn; nb+=bs)
        {
          PairGeometry g; double rcut;
          const uint32_t jg = m_nbh[ size_t(nb) * m_stride + i ];
          s_nbh[nb] = jg;
          s_inside[nb] = pair_geometry<HasXForm>( m_t, pi, itype, m_pos[ jg ], m_xform, g, rcut );
        }
        // Utot: self contribution on the diagonal of each level
        for(int j=0;j<NLev;j++)
          for(int e=tid; e<(j+1)*(j+1); e+=bs)
          {
            s_ut_r[ulevel_offset(j)+e] = ( e/(j+1) == e%(j+1) ) ? RealT(m_t.wself) : RealT(0);
            s_ut_i[ulevel_offset(j)+e] = RealT(0);
          }
        ONIKA_CU_BLOCK_SYNC();
        if( tid == 0 )
        {
          int np = 0;
          for(unsigned int nb=0; nb<nn; nb++) if( s_inside[nb] ) s_pairs[np++] = s_nbh[nb];
          s_npair = np;
          m_npair[k] = np;
        }
        ONIKA_CU_BLOCK_SYNC();
        const int npair = s_npair;
        for(int n=tid; n<npair; n+=bs) m_pair_j[ size_t(k) * m_pair_width + n ] = s_pairs[n];

        // sum over neighbors of sfac*w*u_j on half elements, G neighbors at a time
        for(int first=0; first<npair; first+=G)
        {
          const int nq = ( npair - first < G ) ? ( npair - first ) : G;
          for(int q=tid; q<nq; q+=bs)
          {
            PairGeometry g; double rcut;
            pair_geometry<HasXForm>( m_t, pi, itype, m_pos[ s_pairs[first+q] ], m_xform, g, rcut );
            s_pair_ab[q][0] = g.a_r; s_pair_ab[q][1] = g.a_i; s_pair_ab[q][2] = g.b_r; s_pair_ab[q][3] = g.b_i; s_pair_ab[q][4] = g.sfac_w;
            s_lev_r[q][0][0] = RealT(1); s_lev_i[q][0][0] = RealT(0);
          }
          ONIKA_CU_BLOCK_SYNC();
          if( tid == 0 ) { RealT s0 = RealT(0); for(int q=0;q<nq;q++) s0 += s_pair_ab[q][4]; s_ut_r[0] += s0; }
          for(int j=1;j<=NLev;j++)
          {
            // add level j-1 of the G pairs into Utot, one thread per element, while level j is being computed
            if( j > 1 )
            {
              const int jp = j-1 , uoffp = ulevel_offset(jp);
              for(int e=tid; e<half_count(jp); e+=bs)
              {
                RealT sr = RealT(0) , si = RealT(0);
                for(int q=0;q<nq;q++) { sr += s_pair_ab[q][4] * s_lev_r[q][jp&1][e]; si += s_pair_ab[q][4] * s_lev_i[q][jp&1][e]; }
                s_ut_r[uoffp+e] += sr; s_ut_i[uoffp+e] += si;
              }
            }
            if( j == NLev ) { ONIKA_CU_BLOCK_SYNC(); break; }
            const int hoff = half_offset(j) , nhalf = half_count(j);
            for(int q=map.q0; q<nq; q+=map.qstep)
            {
              const RealT a_r = s_pair_ab[q][0] , a_i = s_pair_ab[q][1] , b_r = s_pair_ab[q][2] , b_i = s_pair_ab[q][3];
              const RealT * __restrict__ pr = s_lev_r[q][(j-1)&1];
              const RealT * __restrict__ pim = s_lev_i[q][(j-1)&1];
              RealT * __restrict__ cr = s_lev_r[q][j&1];
              RealT * __restrict__ cim = s_lev_i[q][j&1];
              for(int e=map.lane; e<nhalf; e+=map.lanes)
              {
                RealT Ar, Ai, Br, Bi;
                ElementRecipe<RealT>( m_t, hoff+e ).sources( pr, pim, Ar, Ai, Br, Bi );
                const RealT vr = cj_mul_r( a_r, a_i, Ar, Ai ) + cj_mul_r( b_r, b_i, Br, Bi );
                const RealT vi = cj_mul_i( a_r, a_i, Ar, Ai ) + cj_mul_i( b_r, b_i, Br, Bi );
                cr[e] = vr; cim[e] = vi;
              }
            }
            ONIKA_CU_BLOCK_SYNC();
          }
        }

        // Utot rows mb > j/2 (and the upper half of the middle row) by symmetry, conjugated centre (the
        // reference conjugates the centre of each neighbor's u_j, which sums to the conjugate of the centre)
        for(int j=0;j<NLev;j++)
        {
          const int uoff = ulevel_offset(j);
          for(int e=tid; e<half_count(j); e+=bs)
          {
            const int mb = e / (j+1) , ma = e % (j+1);
            if( 2*mb == j && ma == mb ) s_ut_i[uoff+e] = - s_ut_i[uoff+e];
            else
            {
              const int d = uoff + (j-mb)*(j+1) + (j-ma);
              const RealT sg = ( (ma+mb) & 1 ) ? RealT(-1) : RealT(1);
              s_ut_r[d] = sg * s_ut_r[uoff+e]; s_ut_i[d] = - sg * s_ut_i[uoff+e];
            }
          }
        }
        if( m_ut_r != nullptr )
        {
          ONIKA_CU_BLOCK_SYNC();
          for(int u=tid; u<NU; u+=bs) { m_ut_r[ size_t(u) * m_ut_stride + k ] = s_ut_r[u]; m_ut_i[ size_t(u) * m_ut_stride + k ] = s_ut_i[u]; }
          return;
        }
        for(int h=tid; h<NH; h+=bs) { s_y_r[h] = RealT(0); s_y_i[h] = RealT(0); }
        ONIKA_CU_BLOCK_SYNC();

        // Y[h] = sum_t c_t Utot[u1_t] Utot[u2_t]: one chunk of YTermChunkSize terms per thread iteration, slot-major
        const int nchunks = m_t.n_ychunks;
        const size_t nslots = size_t(nchunks) * YTermChunkSize;
        const RealT * __restrict__ coef = m_t.yterm_coef_as<RealT>() + size_t(itype) * nslots;
        for(int c=tid; c<nchunks; c+=bs)
        {
          RealT zr = RealT(0) , zi = RealT(0);
          for(int sl=0; sl<YTermChunkSize; sl++)
          {
            const size_t t = size_t(sl) * nchunks + c;
            const uint32_t u = m_t.yterm_u[t];
            const int u1 = u & 0xFFFF , u2 = u >> 16;
            const RealT a_r = s_ut_r[u1] , a_i = s_ut_i[u1] , b_r = s_ut_r[u2] , b_i = s_ut_i[u2];
            const RealT cf = coef[t];
            zr += cf * ( a_r*b_r - a_i*b_i );
            zi += cf * ( a_r*b_i + a_i*b_r );
          }
          const int h = m_t.ychunk_half[c];
          shared_add( s_y_r[h] , zr );
          shared_add( s_y_i[h] , zi );
        }
        ONIKA_CU_BLOCK_SYNC();
        // stored for the force kernel premultiplied by the contraction weights
        for(int h=tid; h<NH; h+=bs)
        {
          m_y_r[ size_t(k)*NH + h ] = m_t.contr_w_r_as<RealT>()[h] * s_y_r[h];
          m_y_i[ size_t(k)*NH + h ] = m_t.contr_w_i_as<RealT>()[h] * s_y_i[h];
        }

        // energy: the bispectrum part is a homogeneous cubic polynomial of Utot, and dE/dUtot (half elements,
        // real and imaginary parts) = 2 w_h Y_h, so by Euler's identity E = E0 + (2/3) sum_h w_h Re(Y_h conj(U_h))
        if( m_energy != nullptr )
        {
          double sum = 0.0;
          for(int h=tid; h<NH; h+=bs)
          {
            const int u = m_t.half_to_utot[h];
            sum += m_t.half_weight[h] * ( double(s_y_r[h]) * double(s_ut_r[u]) + double(s_y_i[h]) * double(s_ut_i[u]) );
          }
          s_red[tid] = sum;
          ONIKA_CU_BLOCK_SYNC();
          if( tid == 0 )
          {
            double e = 0.0;
            for(int l=0;l<bs;l++) e += s_red[l];
            m_energy[i] = m_energy_scale * ( m_t.species_energy0[itype] + ( 2.0 / 3.0 ) * e );
          }
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // per step, per (group of YAtomLanes owned atoms, group of half elements) (block), one atom per thread:
    //   Y[h] = sum_t c_t Utot[u1_t] Utot[u2_t] over the terms of h, atom energy from Euler's identity.
    // All threads run the same term at the same time: the term's indices and coefficient are one load for the
    // whole wavefront, and Utot, stored atom-fastest ([u][atom]), is read coalesced. Y and the energy are
    // accumulated in registers (no shared memory).
    static inline constexpr int YAtomLanes = 64;
    template<class RealT, int TwoJ>
    struct SnapOptimYAtomFunctor
    {
      static inline constexpr int NH = half_size(TwoJ);

      SnapOptimTablesView m_t;
      const uint32_t * m_owned = nullptr;
      const PackedPosition * m_pos = nullptr;
      const RealT * m_ut_r = nullptr;   // [u*m_ut_stride+k]
      const RealT * m_ut_i = nullptr;
      size_t m_ut_stride = 0;
      size_t m_nowned = 0;
      RealT * m_y_r = nullptr;          // [k*NH+h]
      RealT * m_y_i = nullptr;
      double * m_energy = nullptr;      // [global particle index], zeroed beforehand; null if no energy requested
      double m_energy_scale = 1.0;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t b ) const
      {
        const int ngroups = m_t.n_ygroups;
        const size_t kblock = size_t(b) / ngroups;
        const int grp = int( size_t(b) % ngroups );
        const int hbeg = m_t.ygroup_h[grp] , hend = m_t.ygroup_h[grp+1];
        const int nterms = m_t.n_yterms;
        const uint16_t * __restrict__ tu2 = m_t.ylin_u2;
        const uint16_t * __restrict__ ru1 = m_t.yrow_u1;
        const int * __restrict__ rb = m_t.yrow_begin;
        const int * __restrict__ hb = m_t.yh_begin;
        for(int a=ONIKA_CU_THREAD_IDX; a<YAtomLanes; a+=ONIKA_CU_BLOCK_SIZE)
        {
          const size_t k = kblock * YAtomLanes + a;
          if( k >= m_nowned ) continue;
          const size_t i = m_owned[k];
          const int itype = int( m_pos[i].type );
          const RealT * __restrict__ coef = m_t.ylin_coef_as<RealT>() + size_t(itype) * nterms;
          const RealT * __restrict__ ur = m_ut_r + k;
          const RealT * __restrict__ ui = m_ut_i + k;
          const size_t us = m_ut_stride;
          double esum = 0.0;
          for(int h=hbeg; h<hend; h++)
          {
            RealT zr = RealT(0) , zi = RealT(0);
            const int rend = hb[h+1];
            for(int r=hb[h]; r<rend; r++)
            {
              RealT sr = RealT(0) , si = RealT(0);
              const int tend = rb[r+1];
              for(int t=rb[r]; t<tend; t++)
              {
                const size_t u2 = tu2[t];
                const RealT cf = coef[t];
                sr += cf * ur[u2*us];
                si += cf * ui[u2*us];
              }
              const size_t u1 = ru1[r];
              const RealT a_r = ur[u1*us] , a_i = ui[u1*us];
              zr += a_r*sr - a_i*si;
              zi += a_r*si + a_i*sr;
            }
            m_y_r[ k*NH + h ] = m_t.contr_w_r_as<RealT>()[h] * zr;   // premultiplied by the force contraction weights
            m_y_i[ k*NH + h ] = m_t.contr_w_i_as<RealT>()[h] * zi;
            if( m_energy != nullptr )
            {
              const size_t uh = m_t.half_to_utot[h];
              esum += m_t.half_weight[h] * ( double(zr) * double(ur[uh*us]) + double(zi) * double(ui[uh*us]) );
            }
          }
          if( m_energy != nullptr )
          {
            const double e = m_energy_scale * ( ( grp == 0 ? m_t.species_energy0[itype] : 0.0 ) + ( 2.0 / 3.0 ) * esum );
            ONIKA_CU_ATOMIC_ADD( m_energy[i] , e );
          }
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // per step, per owned atom (block): neighbors inside the cutoff (in neighbor list order) into the pair list
    // of the U and force kernels, and zeroed U accumulator of the atom (half elements, see SnapOptimUGroupFunctor)
    template<class RealT, int TwoJ, bool HasXForm>
    struct SnapOptimPairListFunctor
    {
      static inline constexpr int NH = half_size(TwoJ);
      static inline constexpr int MaxNeighbors = 256;

      SnapOptimTablesView m_t;
      const uint32_t * m_owned = nullptr;
      const PackedPosition * m_pos = nullptr;
      const uint32_t * m_nbh = nullptr;
      const uint32_t * m_count = nullptr;
      size_t m_stride = 0;
      LinearXForm m_xform = {};
      uint32_t * m_pair_j = nullptr; // [k*m_pair_width+n]
      uint32_t * m_npair = nullptr;  // [k]
      unsigned int m_pair_width = 0;
      Cplx<RealT> * m_uh = nullptr;  // [k*NH+h], zeroed here

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t k ) const
      {
        const int tid = ONIKA_CU_THREAD_IDX;
        const int bs = ONIKA_CU_BLOCK_SIZE;
        ONIKA_CU_BLOCK_SHARED uint8_t s_inside[MaxNeighbors];
        ONIKA_CU_BLOCK_SHARED uint32_t s_nbh[MaxNeighbors];
        const size_t i = m_owned[k];
        const PackedPosition pi = m_pos[i];
        const int itype = int( pi.type );
        const unsigned int nn = m_count[i];
        for(unsigned int nb=tid; nb<nn; nb+=bs)
        {
          PairGeometry g; double rcut;
          const uint32_t jg = m_nbh[ size_t(nb) * m_stride + i ];
          s_nbh[nb] = jg;
          s_inside[nb] = pair_geometry<HasXForm>( m_t, pi, itype, m_pos[ jg ], m_xform, g, rcut );
        }
        for(int h=tid; h<NH; h+=bs) m_uh[ size_t(k) * NH + h ] = Cplx<RealT>{ RealT(0) , RealT(0) };
        ONIKA_CU_BLOCK_SYNC();
        if( tid == 0 )
        {
          unsigned int np = 0;
          for(unsigned int nb=0; nb<nn; nb++) if( s_inside[nb] ) m_pair_j[ size_t(k) * m_pair_width + (np++) ] = s_nbh[nb];
          m_npair[k] = np;
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // per step, per (owned atom, group of G neighbors inside the cutoff) (block): sum over the G neighbors of
    // sfac*w*u_j on half elements, added atomically to the atom's accumulator m_uh (the self term and the other
    // half of Utot are completed by SnapOptimYMultiFunctor). GPU: level j computed into registers, then stored
    // into one shared level buffer after a barrier; CPU (one thread per block): same code, one element at a time.
    template<class RealT, int TwoJ, bool HasXForm, int GP>
    struct SnapOptimUGroupFunctor
    {
      static inline constexpr int NLev = TwoJ + 1;
      static inline constexpr int NH = half_size(TwoJ);
      static inline constexpr int NLevHalf = half_count(TwoJ);
      static inline constexpr int G = GP;

      SnapOptimTablesView m_t;
      const uint32_t * m_owned = nullptr;
      const PackedPosition * m_pos = nullptr;
      const uint32_t * m_pair_j = nullptr;
      const uint32_t * m_npair = nullptr;
      unsigned int m_pair_width = 0;
      LinearXForm m_xform = {};
      Cplx<RealT> * m_uh = nullptr;   // [k*NH+h]

      ONIKA_HOST_DEVICE_FUNC static inline constexpr unsigned int groups( unsigned int width ) { return ( width + G - 1 ) / G; }

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t b ) const
      {
        const unsigned int ngroups = groups( m_pair_width );
        const size_t k = size_t(b) / ngroups;
        const int first = int( size_t(b) % ngroups ) * G;
        const int npair = m_npair[k];
        if( first >= npair ) return; // uniform in the block
        const int nq = ( npair - first < G ) ? ( npair - first ) : G;
        const int tid = ONIKA_CU_THREAD_IDX;
        const int bs = ONIKA_CU_BLOCK_SIZE;
        const PairThreadMap map( tid, bs, G );

        static constexpr bool Staged = gpu_device_execution();
        static constexpr int NBuf = Staged ? 1 : 2;
        ONIKA_CU_BLOCK_SHARED Cplx<RealT> s_lev[G][NBuf][NLevHalf];
        ONIKA_CU_BLOCK_SHARED RealT s_ab[G][5];   // a_r, a_i, b_r, b_i, sfac*w

        const size_t i = m_owned[k];
        Cplx<RealT> * __restrict__ uh = m_uh + k * NH;
        for(int q=tid; q<nq; q+=bs)
        {
          const PackedPosition pi = m_pos[i];
          PairGeometry g; double rcut;
          pair_geometry<HasXForm>( m_t, pi, int( pi.type ), m_pos[ m_pair_j[ k * m_pair_width + first + q ] ], m_xform, g, rcut );
          s_ab[q][0] = g.a_r; s_ab[q][1] = g.a_i; s_ab[q][2] = g.b_r; s_ab[q][3] = g.b_i; s_ab[q][4] = g.sfac_w;
          for(int bf=0;bf<NBuf;bf++) s_lev[q][bf][0] = Cplx<RealT>{ RealT(1) , RealT(0) };
        }
        ONIKA_CU_BLOCK_SYNC();
        if( tid == 0 ) { RealT s0 = RealT(0); for(int q=0;q<nq;q++) s0 += s_ab[q][4]; ONIKA_CU_ATOMIC_ADD( uh[0].r , s0 ); }

        auto element = [&]( int q, int pv, int h ) -> Cplx<RealT>
        {
          RealT Ar, Ai, Br, Bi;
          ElementRecipe<RealT>( m_t, h ).sources( s_lev[q][pv], Ar, Ai, Br, Bi );
          const RealT a_r = s_ab[q][0] , a_i = s_ab[q][1] , b_r = s_ab[q][2] , b_i = s_ab[q][3];
          return Cplx<RealT>{ cj_mul_r( a_r, a_i, Ar, Ai ) + cj_mul_r( b_r, b_i, Br, Bi ) , cj_mul_i( a_r, a_i, Ar, Ai ) + cj_mul_i( b_r, b_i, Br, Bi ) };
        };
        // level j (in buffer cu) summed over the pairs with their weights, added to the accumulator
        auto accumulate = [&]( int j, int cu )
        {
          const int hoff = half_offset(j);
          for(int e=tid; e<half_count(j); e+=bs)
          {
            RealT sr = RealT(0) , si = RealT(0);
            for(int q=0;q<nq;q++) { sr += s_ab[q][4] * s_lev[q][cu][e].r; si += s_ab[q][4] * s_lev[q][cu][e].i; }
            ONIKA_CU_ATOMIC_ADD( uh[hoff+e].r , sr );
            ONIKA_CU_ATOMIC_ADD( uh[hoff+e].i , si );
          }
        };

        if constexpr ( Staged )
        {
          static constexpr int EMax = ( NLevHalf + (64/G) - 1 ) / (64/G);   // block size >= 64
          const int q = map.q0;
          for(int j=1;j<NLev;j++)
          {
            const int hoff = half_offset(j) , nhalf = half_count(j);
            Cplx<RealT> v[EMax];
            if( q < nq )
            {
#             pragma unroll
              for(int n=0;n<EMax;n++) { const int e = map.lane + n * map.lanes; if( e < nhalf ) v[n] = element( q, 0, hoff+e ); }
            }
            ONIKA_CU_BLOCK_SYNC();
            if( q < nq )
            {
#             pragma unroll
              for(int n=0;n<EMax;n++) { const int e = map.lane + n * map.lanes; if( e < nhalf ) s_lev[q][0][e] = v[n]; }
            }
            ONIKA_CU_BLOCK_SYNC();
            accumulate( j, 0 );   // reads the buffer, as the next level does: no barrier in between
          }
        }
        else
        {
          for(int j=1;j<NLev;j++)
          {
            const int pv = (j-1)&1 , cu = j&1;
            const int hoff = half_offset(j) , nhalf = half_count(j);
            for(int q=map.q0; q<nq; q+=map.qstep)
              for(int e=map.lane; e<nhalf; e+=map.lanes) s_lev[q][cu][e] = element( q, pv, hoff+e );
            ONIKA_CU_BLOCK_SYNC();
            accumulate( j, cu );
          }
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // per step, per group of A owned atoms (block): Y[h] = sum_t c_t Utot[u1_t] Utot[u2_t] for the A atoms
    // together, Utot of the A atoms in shared memory (completed here from the half sums of SnapOptimUGroupFunctor).
    // Each term of the chunked program is read once per block and applied to the A atoms: the term table traffic
    // is divided by A with respect to one atom per block. Atom energy from Euler's identity.
    template<class RealT, int TwoJ, int A>
    struct SnapOptimYMultiFunctor
    {
      static inline constexpr int NU = utot_size(TwoJ);
      static inline constexpr int NH = half_size(TwoJ);

      SnapOptimTablesView m_t;
      const uint32_t * m_owned = nullptr;
      const PackedPosition * m_pos = nullptr;
      const Cplx<RealT> * m_uh = nullptr;  // [k*NH+h]: sum over neighbors of sfac*w*u on half elements
      size_t m_nowned = 0;
      RealT * m_y_r = nullptr;          // [k*NH+h], times contr_w (force kernel input)
      RealT * m_y_i = nullptr;
      double * m_energy = nullptr;      // [global particle index], null if no energy requested
      double m_energy_scale = 1.0;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t b ) const
      {
        const int tid = ONIKA_CU_THREAD_IDX;
        const int bs = ONIKA_CU_BLOCK_SIZE;
        const size_t k0 = size_t(b) * A;
        const int na = ( m_nowned - k0 < size_t(A) ) ? int( m_nowned - k0 ) : A;

        ONIKA_CU_BLOCK_SHARED Cplx<RealT> s_ut[A][NU];
        ONIKA_CU_BLOCK_SHARED RealT s_y_r[A][NH];
        ONIKA_CU_BLOCK_SHARED RealT s_y_i[A][NH];
        ONIKA_CU_BLOCK_SHARED double s_e[A];
        ONIKA_CU_BLOCK_SHARED int s_type[A];

        // Utot half elements: self contribution on the diagonal + sum over neighbors (contiguous: the A atoms are
        // consecutive in m_uh); the half elements of level j are its first half_count(j) row-major elements
        for(int x=tid; x<A*NH; x+=bs)
        {
          const int a = x / NH , h = x % NH;
          const int u = m_t.half_to_utot[h];
          int j = 0; while( ulevel_offset(j+1) <= u ) ++j;
          const int e = u - ulevel_offset(j);
          const RealT self = ( e/(j+1) == e%(j+1) ) ? RealT(m_t.wself) : RealT(0);
          const Cplx<RealT> v = ( a < na ) ? m_uh[ ( k0 + a ) * NH + h ] : Cplx<RealT>{ RealT(0) , RealT(0) };
          s_ut[a][u] = Cplx<RealT>{ self + v.r , v.i };
        }
        ONIKA_CU_BLOCK_SYNC();
        // other half by symmetry, conjugated centre (as in SnapOptimUiYiFunctor)
        for(int x=tid; x<A*NH; x+=bs)
        {
          const int a = x / NH , h = x % NH;
          const int u = m_t.half_to_utot[h];
          int j = 0; while( ulevel_offset(j+1) <= u ) ++j;
          const int uoff = ulevel_offset(j) , e = u - uoff;
          const int mb = e / (j+1) , ma = e % (j+1);
          if( 2*mb == j && ma == mb ) s_ut[a][u].i = - s_ut[a][u].i;
          else
          {
            const RealT sg = ( (ma+mb) & 1 ) ? RealT(-1) : RealT(1);
            s_ut[a][ uoff + (j-mb)*(j+1) + (j-ma) ] = Cplx<RealT>{ sg * s_ut[a][u].r , - sg * s_ut[a][u].i };
          }
        }
        for(int x=tid; x<A*NH; x+=bs) { s_y_r[x/NH][x%NH] = RealT(0); s_y_i[x/NH][x%NH] = RealT(0); }
        for(int a=tid; a<A; a+=bs) { s_type[a] = ( a < na ) ? int( m_pos[ m_owned[k0+a] ].type ) : -1; s_e[a] = 0.0; }
        ONIKA_CU_BLOCK_SYNC();

        bool same_type = true;
        for(int a=1;a<na;a++) same_type = same_type && ( s_type[a] == s_type[0] );
        const int nchunks = m_t.n_ychunks;
        const size_t nslots = size_t(nchunks) * YTermChunkSize;
        const RealT * __restrict__ coef0 = m_t.yterm_coef_as<RealT>() + size_t(s_type[0]) * nslots;
        for(int c=tid; c<nchunks; c+=bs)
        {
          RealT zr[A], zi[A];
          for(int a=0;a<A;a++) { zr[a] = RealT(0); zi[a] = RealT(0); }
          for(int sl=0; sl<YTermChunkSize; sl++)
          {
            const size_t t = size_t(sl) * nchunks + c;
            const uint32_t u = m_t.yterm_u[t];
            const int u1 = u & 0xFFFF , u2 = u >> 16;
            if( same_type )
            {
              const RealT cf = coef0[t];
#             pragma unroll
              for(int a=0;a<A;a++)
              {
                const Cplx<RealT> p = s_ut[a][u1] , q = s_ut[a][u2];
                zr[a] += cf * ( p.r*q.r - p.i*q.i );
                zi[a] += cf * ( p.r*q.i + p.i*q.r );
              }
            }
            else
            {
              for(int a=0;a<na;a++)
              {
                const RealT cf = m_t.yterm_coef_as<RealT>()[ size_t(s_type[a]) * nslots + t ];
                const Cplx<RealT> p = s_ut[a][u1] , q = s_ut[a][u2];
                zr[a] += cf * ( p.r*q.r - p.i*q.i );
                zi[a] += cf * ( p.r*q.i + p.i*q.r );
              }
            }
          }
          const int h = m_t.ychunk_half[c];
          for(int a=0;a<na;a++) { shared_add( s_y_r[a][h] , zr[a] ); shared_add( s_y_i[a][h] , zi[a] ); }
        }
        ONIKA_CU_BLOCK_SYNC();

        // stored for the force kernel premultiplied by the contraction weights
        for(int x=tid; x<na*NH; x+=bs)
        {
          const int a = x / NH , h = x % NH;
          m_y_r[ (k0+a)*NH + h ] = m_t.contr_w_r_as<RealT>()[h] * s_y_r[a][h];
          m_y_i[ (k0+a)*NH + h ] = m_t.contr_w_i_as<RealT>()[h] * s_y_i[a][h];
          if( m_energy != nullptr )
          {
            const Cplx<RealT> ut = s_ut[a][ m_t.half_to_utot[h] ];
            shared_add( s_e[a] , m_t.half_weight[h] * ( double(s_y_r[a][h]) * double(ut.r) + double(s_y_i[a][h]) * double(ut.i) ) );
          }
        }
        if( m_energy != nullptr )
        {
          ONIKA_CU_BLOCK_SYNC();
          for(int a=tid; a<na; a+=bs)
          {
            m_energy[ m_owned[k0+a] ] = m_energy_scale * ( m_t.species_energy0[ s_type[a] ] + ( 2.0 / 3.0 ) * s_e[a] );
          }
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // per step, per (owned atom i, group of G neighbors j inside the cutoff, direction d) (block):
    //   (dE_i/dr_j)_d = 2 sum_h w_h Re( dU_h,d(r_ij) conj(Y_h) ),  dU_d = d(sfac*w*u)/dr_d,
    // u and its derivative along d computed level by level on half elements in shared memory (threads over
    // pairs x elements), contracted with Y as soon as computed, then reduced per pair. One direction per block
    // (u is recomputed for each): a third of the shared memory of the 3 derivatives together, hence a higher
    // occupancy, and 3 times as many blocks.
    // f_i,d += fij_d, f_j,d -= fij_d (atomic, j may be a ghost: its force is sent back by the ghost update),
    // virial_i row d -= fij_d r_ij.
    template<class RealT, int TwoJ, bool HasXForm, bool HasVirial, int GP = PairsPerBlock<RealT>::value>
    struct SnapOptimForceFunctor
    {
      static inline constexpr int NLev = TwoJ + 1;
      static inline constexpr int NH = half_size(TwoJ);
      static inline constexpr int NLevHalf = half_count(TwoJ);
      static inline constexpr int G = GP;
      static inline constexpr int BlockMax = ONIKA_CU_MAX_THREADS_PER_BLOCK;   // option force_block_size

      SnapOptimTablesView m_t;
      const uint32_t * m_owned = nullptr;
      const PackedPosition * m_pos = nullptr;
      const uint32_t * m_pair_j = nullptr;
      const uint32_t * m_npair = nullptr;
      unsigned int m_pair_width = 0;
      LinearXForm m_xform = {};
      const RealT * m_y_r = nullptr;
      const RealT * m_y_i = nullptr;
      Vec3d * m_force = nullptr;     // [global particle index]
      Mat3d * m_virial = nullptr;    // [global particle index], null without virial field
      double m_force_scale = 1.0;

      // number of blocks per owned atom: groups of G neighbors x 3 directions
      ONIKA_HOST_DEVICE_FUNC static inline constexpr unsigned int groups( unsigned int width ) { return ( width + G - 1 ) / G; }
      ONIKA_HOST_DEVICE_FUNC static inline constexpr unsigned int blocks_per_atom( unsigned int width ) { return 3 * groups( width ); }

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t b ) const
      {
        const int dir = int( size_t(b) % 3 );
        const size_t bq = size_t(b) / 3;
        const unsigned int ngroups = groups( m_pair_width );
        const size_t k = bq / ngroups;
        const int first = int( bq % ngroups ) * G;
        const int npair = m_npair[k];
        if( first >= npair ) return; // uniform in the block
        const int nq = ( npair - first < G ) ? ( npair - first ) : G;

        const int tid = ONIKA_CU_THREAD_IDX;
        const int bs = ONIKA_CU_BLOCK_SIZE;
        const PairThreadMap map( tid, bs, G );

        ONIKA_CU_BLOCK_SHARED Cplx<RealT> s_u[G][2][NLevHalf];
        ONIKA_CU_BLOCK_SHARED Cplx<RealT> s_du[G][2][NLevHalf];
        ONIKA_CU_BLOCK_SHARED RealT s_pd[G][11];   // a_r a_i b_r b_i da_r da_i db_r db_i ux sfac*w dsfac*w (direction dir)
        ONIKA_CU_BLOCK_SHARED double s_dr[G][3];
        ONIKA_CU_BLOCK_SHARED uint32_t s_j[G];
        ONIKA_CU_BLOCK_SHARED RealT s_f[G][(BlockMax+G-1)/G];   // per pair, per lane

        const size_t i = m_owned[k];
        const RealT * __restrict__ y_r = m_y_r + k * NH;
        const RealT * __restrict__ y_i = m_y_i + k * NH;

        // pair geometry and derivatives of a, b along dir (double), level 0
        for(int q=tid; q<nq; q+=bs)
        {
          const PackedPosition pi = m_pos[i];
          const int itype = int( pi.type );
          const uint32_t jg = m_pair_j[ k * m_pair_width + first + q ];
          const PackedPosition pj = m_pos[jg];
          PairGeometry g; double rcut;
          pair_geometry<HasXForm>( m_t, pi, itype, pj, m_xform, g, rcut );
          const double r = g.r , rsq = r*r;
          const double rscale0 = m_t.rfac0 * M_PI / ( rcut - m_t.rmin0 );
          const double theta0 = ( r - m_t.rmin0 ) * rscale0;
          const double z0 = r * cos(theta0) / sin(theta0);
          const double dz0dr = z0 / r - ( r * rscale0 ) * ( rsq + z0*z0 ) / rsq;
          const double r0inv = 1.0 / sqrt( r*r + z0*z0 );
          const double dr0invdr = - r0inv * r0inv * r0inv * ( r + z0 * dz0dr );
          const double c[3] = { g.dx , g.dy , g.dz };
          const double ux = c[dir] / r;
          const double dr0inv = dr0invdr * ux;
          double da_r = dz0dr * ux * r0inv + z0 * dr0inv;
          double da_i = - g.dz * dr0inv;
          double db_r = g.dy * dr0inv;
          double db_i = - g.dx * dr0inv;
          if( dir == 2 ) da_i += - r0inv;
          if( dir == 0 ) db_i += - r0inv;
          if( dir == 1 ) db_r += r0inv;
          s_pd[q][0] = g.a_r; s_pd[q][1] = g.a_i; s_pd[q][2] = g.b_r; s_pd[q][3] = g.b_i;
          s_pd[q][4] = da_r; s_pd[q][5] = da_i; s_pd[q][6] = db_r; s_pd[q][7] = db_i; s_pd[q][8] = ux;
          s_pd[q][9] = g.sfac_w;
          s_pd[q][10] = m_t.species_weight[ int(pj.type) ] * switching_derivative( r, rcut, m_t.rmin0, m_t.switch_flag );
          s_dr[q][0] = g.dx; s_dr[q][1] = g.dy; s_dr[q][2] = g.dz;
          s_j[q] = jg;
          s_u[q][0][0] = Cplx<RealT>{ RealT(1) , RealT(0) };
          s_du[q][0][0] = Cplx<RealT>{ RealT(0) , RealT(0) };
        }
        for(int q=map.q0; q<nq; q+=map.qstep) s_f[q][map.lane] = RealT(0);
        ONIKA_CU_BLOCK_SYNC();

        // level 0: half element (0,0), u = 1, du = 0 (centre: weight 1, real part only)
        if( map.lane == 0 ) for(int q=map.q0; q<nq; q+=map.qstep) s_f[q][0] += s_pd[q][10] * s_pd[q][8] * y_r[0];

        for(int j=1;j<NLev;j++)
        {
          const int pv = (j-1)&1 , cu = j&1;
          const int hoff = half_offset(j) , nhalf = half_count(j);
          for(int q=map.q0; q<nq; q+=map.qstep)
          {
            const RealT a_r = s_pd[q][0] , a_i = s_pd[q][1] , b_r = s_pd[q][2] , b_i = s_pd[q][3];
            const RealT da_r = s_pd[q][4] , da_i = s_pd[q][5] , db_r = s_pd[q][6] , db_i = s_pd[q][7] , ux = s_pd[q][8];
            const RealT sfac_w = s_pd[q][9] , dsfac_w = s_pd[q][10];
            RealT fq = RealT(0);
            for(int e=map.lane; e<nhalf; e+=map.lanes)
            {
              const int h = hoff + e;
              const ElementRecipe<RealT> rcp( m_t, h );
              RealT Ar, Ai, Br, Bi, dAr, dAi, dBr, dBi;
              rcp.sources( s_u[q][pv], Ar, Ai, Br, Bi );
              rcp.sources( s_du[q][pv], dAr, dAi, dBr, dBi );
              const RealT vr = cj_mul_r( a_r, a_i, Ar, Ai ) + cj_mul_r( b_r, b_i, Br, Bi );
              const RealT vi = cj_mul_i( a_r, a_i, Ar, Ai ) + cj_mul_i( b_r, b_i, Br, Bi );
              const RealT dvr = cj_mul_r( da_r, da_i, Ar, Ai ) + cj_mul_r( a_r, a_i, dAr, dAi ) + cj_mul_r( db_r, db_i, Br, Bi ) + cj_mul_r( b_r, b_i, dBr, dBi );
              const RealT dvi = cj_mul_i( da_r, da_i, Ar, Ai ) + cj_mul_i( a_r, a_i, dAr, dAi ) + cj_mul_i( db_r, db_i, Br, Bi ) + cj_mul_i( b_r, b_i, dBr, dBi );
              s_u[q][cu][e] = Cplx<RealT>{ vr , vi };
              s_du[q][cu][e] = Cplx<RealT>{ dvr , dvi };
              fq += ( dsfac_w * vr * ux + sfac_w * dvr ) * y_r[h] + ( dsfac_w * vi * ux + sfac_w * dvi ) * y_i[h];
            }
            s_f[q][map.lane] += fq;
          }
          ONIKA_CU_BLOCK_SYNC();
        }

        // per pair: reduce over the lanes, scatter the component dir
        for(int q=tid; q<nq; q+=bs)
        {
          double fij = 0.0;
          const int lanes = ( bs >= G ) ? bs / G : 1;
          for(int l=0;l<lanes;l++) fij += double( s_f[q][l] );
          fij *= m_force_scale;
          const uint32_t jg = s_j[q];
          ONIKA_CU_ATOMIC_ADD( ( & m_force[i].x )[dir] , fij );
          ONIKA_CU_ATOMIC_ADD( ( & m_force[jg].x )[dir] , -fij );
          if constexpr ( HasVirial )
          {
            if( m_virial != nullptr )
            {
              double * vrow = ( & m_virial[i].m11 ) + 3 * dir;   // Mat3d: m11 m12 m13 m21 ... row-major
              for(int c=0;c<3;c++) ONIKA_CU_ATOMIC_ADD( vrow[c] , -fij * s_dr[q][c] );
            }
          }
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // Same as SnapOptimForceFunctor, the 3 directions together in one block: u computed once, 3 times the shared
    // memory for the derivatives. Faster where occupancy is not limited by shared memory (CPU, NVIDIA GPUs).
    template<class RealT, int TwoJ, bool HasXForm, bool HasVirial, int GP = PairsPerBlock<RealT>::value>
    struct SnapOptimForceFusedFunctor
    {
      static inline constexpr int NLev = TwoJ + 1;
      static inline constexpr int NH = half_size(TwoJ);
      static inline constexpr int NLevHalf = half_count(TwoJ);
      static inline constexpr int G = GP;
      static inline constexpr int BlockMax = ONIKA_CU_MAX_THREADS_PER_BLOCK;   // option force_block_size

      SnapOptimTablesView m_t;
      const uint32_t * m_owned = nullptr;
      const PackedPosition * m_pos = nullptr;
      const uint32_t * m_pair_j = nullptr;
      const uint32_t * m_npair = nullptr;
      unsigned int m_pair_width = 0;
      LinearXForm m_xform = {};
      const RealT * m_y_r = nullptr;
      const RealT * m_y_i = nullptr;
      Vec3d * m_force = nullptr;
      Mat3d * m_virial = nullptr;
      double m_force_scale = 1.0;

      ONIKA_HOST_DEVICE_FUNC static inline constexpr unsigned int groups( unsigned int width ) { return ( width + G - 1 ) / G; }
      ONIKA_HOST_DEVICE_FUNC static inline constexpr unsigned int blocks_per_atom( unsigned int width ) { return groups( width ); }

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t b ) const
      {
        const unsigned int ngroups = groups( m_pair_width );
        const size_t k = size_t(b) / ngroups;
        const int first = int( size_t(b) % ngroups ) * G;
        const int npair = m_npair[k];
        if( first >= npair ) return; // uniform in the block
        const int nq = ( npair - first < G ) ? ( npair - first ) : G;

        const int tid = ONIKA_CU_THREAD_IDX;
        const int bs = ONIKA_CU_BLOCK_SIZE;
        const PairThreadMap map( tid, bs, G );

        // GPU: one level buffer, level j computed into registers then stored after a barrier (half the shared
        // memory of a double buffer, hence twice the resident blocks); CPU (one thread per block): double buffer
        static constexpr bool Staged = gpu_device_execution();
        static constexpr int NBuf = Staged ? 1 : 2;
        ONIKA_CU_BLOCK_SHARED Cplx<RealT> s_u[G][NBuf][NLevHalf];
        ONIKA_CU_BLOCK_SHARED Cplx<RealT> s_du[G][NBuf][3][NLevHalf];
        ONIKA_CU_BLOCK_SHARED RealT s_pd[G][21];   // a(2) b(2) da_r(3) da_i(3) db_r(3) db_i(3) ux(3) sfac*w dsfac*w
        ONIKA_CU_BLOCK_SHARED double s_dr[G][3];
        ONIKA_CU_BLOCK_SHARED uint32_t s_j[G];
        // per pair, direction and lane force sums: only needed after the last level, so on the GPU they reuse the
        // memory of the du buffer when it is large enough (shared memory per block limits occupancy on MI250X)
        static constexpr int LMax = ( BlockMax + G - 1 ) / G;
        static constexpr bool FAlias = Staged && ( 2 * NLevHalf >= LMax );
        ONIKA_CU_BLOCK_SHARED RealT s_fbuf[ FAlias ? 1 : G * 3 * LMax ];
        RealT (* const s_f)[3][LMax] = reinterpret_cast<RealT(*)[3][LMax]>( FAlias ? reinterpret_cast<RealT*>( &s_du[0][0][0][0] ) : s_fbuf );

        const size_t i = m_owned[k];
        const RealT * __restrict__ y_r = m_y_r + k * NH;
        const RealT * __restrict__ y_i = m_y_i + k * NH;

        for(int q=tid; q<nq; q+=bs)
        {
          const PackedPosition pi = m_pos[i];
          const int itype = int( pi.type );
          const uint32_t jg = m_pair_j[ k * m_pair_width + first + q ];
          const PackedPosition pj = m_pos[jg];
          PairGeometry g; double rcut;
          pair_geometry<HasXForm>( m_t, pi, itype, pj, m_xform, g, rcut );
          const double r = g.r , rsq = r*r;
          const double rscale0 = m_t.rfac0 * M_PI / ( rcut - m_t.rmin0 );
          const double theta0 = ( r - m_t.rmin0 ) * rscale0;
          const double z0 = r * cos(theta0) / sin(theta0);
          const double dz0dr = z0 / r - ( r * rscale0 ) * ( rsq + z0*z0 ) / rsq;
          const double r0inv = 1.0 / sqrt( r*r + z0*z0 );
          const double dr0invdr = - r0inv * r0inv * r0inv * ( r + z0 * dz0dr );
          const double ux[3] = { g.dx / r , g.dy / r , g.dz / r };
          double da_r[3], da_i[3], db_r[3], db_i[3];
          for(int d=0;d<3;d++)
          {
            const double dr0inv = dr0invdr * ux[d];
            da_r[d] = dz0dr * ux[d] * r0inv + z0 * dr0inv;
            da_i[d] = - g.dz * dr0inv;
            db_r[d] = g.dy * dr0inv;
            db_i[d] = - g.dx * dr0inv;
          }
          da_i[2] += - r0inv;
          db_i[0] += - r0inv;
          db_r[1] += r0inv;
          s_pd[q][0] = g.a_r; s_pd[q][1] = g.a_i; s_pd[q][2] = g.b_r; s_pd[q][3] = g.b_i;
          for(int d=0;d<3;d++) { s_pd[q][4+d] = da_r[d]; s_pd[q][7+d] = da_i[d]; s_pd[q][10+d] = db_r[d]; s_pd[q][13+d] = db_i[d]; s_pd[q][16+d] = ux[d]; }
          s_pd[q][19] = g.sfac_w;
          s_pd[q][20] = m_t.species_weight[ int(pj.type) ] * switching_derivative( r, rcut, m_t.rmin0, m_t.switch_flag );
          s_dr[q][0] = g.dx; s_dr[q][1] = g.dy; s_dr[q][2] = g.dz;
          s_j[q] = jg;
          s_u[q][0][0] = Cplx<RealT>{ RealT(1) , RealT(0) };
          for(int d=0;d<3;d++) s_du[q][0][d][0] = Cplx<RealT>{ RealT(0) , RealT(0) };
        }
        if constexpr ( ! Staged ) { for(int q=map.q0; q<nq; q+=map.qstep) for(int d=0;d<3;d++) s_f[q][d][map.lane] = RealT(0); }
        ONIKA_CU_BLOCK_SYNC();

        if constexpr ( ! Staged ) { if( map.lane == 0 ) for(int q=map.q0; q<nq; q+=map.qstep) for(int d=0;d<3;d++) s_f[q][d][0] += s_pd[q][20] * s_pd[q][16+d] * y_r[0]; }

        // one element of level j for pair q: u, du along the 3 directions, and the contribution to the 3 forces
        auto element = [&]( int q, int pv, int h, RealT a_r, RealT a_i, RealT b_r, RealT b_i, RealT sfac_w, RealT dsfac_w
                          , const RealT* da_r, const RealT* da_i, const RealT* db_r, const RealT* db_i, const RealT* ux
                          , Cplx<RealT>& v, Cplx<RealT>* dv, RealT* fq )
        {
          const ElementRecipe<RealT> rcp( m_t, h );
          RealT Ar, Ai, Br, Bi;
          rcp.sources( s_u[q][pv], Ar, Ai, Br, Bi );
          const RealT vr = cj_mul_r( a_r, a_i, Ar, Ai ) + cj_mul_r( b_r, b_i, Br, Bi );
          const RealT vi = cj_mul_i( a_r, a_i, Ar, Ai ) + cj_mul_i( b_r, b_i, Br, Bi );
          v = Cplx<RealT>{ vr , vi };
          const RealT yr = y_r[h] , yi = y_i[h];   // premultiplied by the contraction weights
          for(int d=0;d<3;d++)
          {
            RealT dAr, dAi, dBr, dBi;
            rcp.sources( s_du[q][pv][d], dAr, dAi, dBr, dBi );
            const RealT dvr = cj_mul_r( da_r[d], da_i[d], Ar, Ai ) + cj_mul_r( a_r, a_i, dAr, dAi ) + cj_mul_r( db_r[d], db_i[d], Br, Bi ) + cj_mul_r( b_r, b_i, dBr, dBi );
            const RealT dvi = cj_mul_i( da_r[d], da_i[d], Ar, Ai ) + cj_mul_i( a_r, a_i, dAr, dAi ) + cj_mul_i( db_r[d], db_i[d], Br, Bi ) + cj_mul_i( b_r, b_i, dBr, dBi );
            dv[d] = Cplx<RealT>{ dvr , dvi };
            fq[d] += ( dsfac_w * vr * ux[d] + sfac_w * dvr ) * yr + ( dsfac_w * vi * ux[d] + sfac_w * dvi ) * yi;
          }
        };

        if constexpr ( Staged )
        {
          // one pair per thread (block size >= 64 >= G), at most EMax elements of a level per thread. Threads of
          // consecutive ids work on the same element of different pairs (one table load for all of them)
          static constexpr int EMax = ( NLevHalf + (64/G) - 1 ) / (64/G);
          const int q = map.q0 , lane = map.lane , L = map.lanes;
          const bool active = q < nq;
          RealT a_r=0, a_i=0, b_r=0, b_i=0, sfac_w=0, dsfac_w=0;
          RealT da_r[3], da_i[3], db_r[3], db_i[3], ux[3];
          if( active )
          {
            a_r = s_pd[q][0]; a_i = s_pd[q][1]; b_r = s_pd[q][2]; b_i = s_pd[q][3];
            sfac_w = s_pd[q][19]; dsfac_w = s_pd[q][20];
            for(int d=0;d<3;d++) { da_r[d] = s_pd[q][4+d]; da_i[d] = s_pd[q][7+d]; db_r[d] = s_pd[q][10+d]; db_i[d] = s_pd[q][13+d]; ux[d] = s_pd[q][16+d]; }
          }
          // level 0: half element (0,0), u = 1, du = 0 (centre: weight 1, real part only), on lane 0
          RealT fq[3] = { RealT(0) , RealT(0) , RealT(0) };
          if( active && lane == 0 ) for(int d=0;d<3;d++) fq[d] = dsfac_w * ux[d] * y_r[0];
          for(int j=1;j<NLev;j++)
          {
            const int hoff = half_offset(j) , nhalf = half_count(j);
            Cplx<RealT> v[EMax];
            Cplx<RealT> dv[EMax][3];
            if( active )
            {
#             pragma unroll
              for(int n=0;n<EMax;n++)
              {
                const int e = lane + n * L;
                if( e < nhalf ) element( q, 0, hoff+e, a_r, a_i, b_r, b_i, sfac_w, dsfac_w, da_r, da_i, db_r, db_i, ux, v[n], dv[n], fq );
              }
            }
            ONIKA_CU_BLOCK_SYNC();
            if( active )
            {
#             pragma unroll
              for(int n=0;n<EMax;n++)
              {
                const int e = lane + n * L;
                if( e < nhalf ) { s_u[q][0][e] = v[n]; for(int d=0;d<3;d++) s_du[q][0][d][e] = dv[n][d]; }
              }
            }
            ONIKA_CU_BLOCK_SYNC();
          }
          // the last barrier of the level loop ends all reads of s_du: s_f may overwrite it
          if( active ) for(int d=0;d<3;d++) s_f[q][d][lane] = fq[d];
          ONIKA_CU_BLOCK_SYNC();
        }
        else
        {
          for(int j=1;j<NLev;j++)
          {
            const int pv = (j-1)&1 , cu = j&1;
            const int hoff = half_offset(j) , nhalf = half_count(j);
            for(int q=map.q0; q<nq; q+=map.qstep)
            {
              const RealT a_r = s_pd[q][0] , a_i = s_pd[q][1] , b_r = s_pd[q][2] , b_i = s_pd[q][3];
              const RealT sfac_w = s_pd[q][19] , dsfac_w = s_pd[q][20];
              RealT da_r[3], da_i[3], db_r[3], db_i[3], ux[3];
              for(int d=0;d<3;d++) { da_r[d] = s_pd[q][4+d]; da_i[d] = s_pd[q][7+d]; db_r[d] = s_pd[q][10+d]; db_i[d] = s_pd[q][13+d]; ux[d] = s_pd[q][16+d]; }
              RealT fq[3] = { RealT(0) , RealT(0) , RealT(0) };
              for(int e=map.lane; e<nhalf; e+=map.lanes)
              {
                Cplx<RealT> v, dv[3];
                element( q, pv, hoff+e, a_r, a_i, b_r, b_i, sfac_w, dsfac_w, da_r, da_i, db_r, db_i, ux, v, dv, fq );
                s_u[q][cu][e] = v;
                for(int d=0;d<3;d++) s_du[q][cu][d][e] = dv[d];
              }
              for(int d=0;d<3;d++) s_f[q][d][map.lane] += fq[d];
            }
            ONIKA_CU_BLOCK_SYNC();
          }
        }

        for(int q=tid; q<nq; q+=bs)
        {
          double fij[3] = { 0.0 , 0.0 , 0.0 };
          const int lanes = ( bs >= G ) ? bs / G : 1;
          for(int l=0;l<lanes;l++) for(int d=0;d<3;d++) fij[d] += double( s_f[q][d][l] );
          for(int d=0;d<3;d++) fij[d] *= m_force_scale;
          const uint32_t jg = s_j[q];
          ONIKA_CU_ATOMIC_ADD( m_force[i].x , fij[0] );
          ONIKA_CU_ATOMIC_ADD( m_force[i].y , fij[1] );
          ONIKA_CU_ATOMIC_ADD( m_force[i].z , fij[2] );
          ONIKA_CU_ATOMIC_ADD( m_force[jg].x , -fij[0] );
          ONIKA_CU_ATOMIC_ADD( m_force[jg].y , -fij[1] );
          ONIKA_CU_ATOMIC_ADD( m_force[jg].z , -fij[2] );
          if constexpr ( HasVirial )
          {
            if( m_virial != nullptr )
            {
              double * v = & m_virial[i].m11;   // Mat3d: m11 m12 m13 m21 ... row-major
              for(int d=0;d<3;d++) for(int c=0;c<3;c++) ONIKA_CU_ATOMIC_ADD( v[3*d+c] , -fij[d] * s_dr[q][c] );
            }
          }
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // lane exchange inside groups of `width` consecutive threads of a warp (GPU only; every thread of the warp
    // must reach the call)
    template<class T> ONIKA_HOST_DEVICE_FUNC inline T group_shfl( T v , int src , int width )
    {
#     if defined(__HIP_DEVICE_COMPILE__)
      return __shfl( v , src , width );
#     elif defined(__CUDA_ARCH__)
      return __shfl_sync( 0xFFFFFFFFu , v , src , width );
#     else
      (void)src; (void)width; return v;
#     endif
    }
    template<class T> ONIKA_HOST_DEVICE_FUNC inline T group_shfl_xor( T v , int mask , int width )
    {
#     if defined(__HIP_DEVICE_COMPILE__)
      return __shfl_xor( v , mask , width );
#     elif defined(__CUDA_ARCH__)
      return __shfl_xor_sync( 0xFFFFFFFFu , v , mask , width );
#     else
      (void)mask; (void)width; return v;
#     endif
    }

    // ---------------------------------------------------------------------------------------------------------
    // Force kernel, row by row (GPU only; option force_rows): one block per (atom, group of P neighbors), 2J+1
    // lanes per neighbor (lane = column ma), as many neighbors per warp as fit (MI250X: 7 per wavefront of 64). The half elements are visited column mb by column mb (outer loop), level j
    // by level j (inner loop): element (j,ma,mb) only needs row mb of level j-1, or, for the first element of a
    // column (j = 2mb), row mb-1 of level 2mb-1, kept from the previous column. Both rows live in registers (one
    // element per lane) and the recursion sources are read from the neighbor lanes by shuffles: no shared memory
    // for u / du, no block barrier in the recursion (LAMMPS-KOKKOS's ComputeFusedDeidrj ordering). Same recipes,
    // so the same arithmetic per element as the level-by-level kernels.
#   ifdef ONIKA_HIP_VERSION
    static inline constexpr int RowWarpSize = 64;   // same value in the host and device compilation passes
#   else
    static inline constexpr int RowWarpSize = 32;
#   endif
    template<class RealT, int TwoJ, bool HasXForm, bool HasVirial, int BS>
    struct SnapOptimForceRowFunctor
    {
      static inline constexpr int W = TwoJ + 1;               // lanes per neighbor
      static inline constexpr int NH = half_size(TwoJ);
      static inline constexpr int PPW = RowWarpSize / W;      // neighbors per warp
      static_assert( PPW >= 1 , "force_rows: 2J+1 exceeds the warp size" );
      static inline constexpr int G = ( BS / RowWarpSize ) * PPW;   // neighbors per block

      SnapOptimTablesView m_t;
      const uint32_t * m_owned = nullptr;
      const PackedPosition * m_pos = nullptr;
      const uint32_t * m_pair_j = nullptr;
      const uint32_t * m_npair = nullptr;
      unsigned int m_pair_width = 0;
      LinearXForm m_xform = {};
      const RealT * m_y_r = nullptr;
      const RealT * m_y_i = nullptr;
      Vec3d * m_force = nullptr;
      Mat3d * m_virial = nullptr;
      double m_force_scale = 1.0;

      ONIKA_HOST_DEVICE_FUNC static inline constexpr unsigned int groups( unsigned int width ) { return ( width + G - 1 ) / G; }
      ONIKA_HOST_DEVICE_FUNC static inline constexpr unsigned int blocks_per_atom( unsigned int width ) { return groups( width ); }

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t b ) const
      {
        if constexpr ( gpu_device_execution() )
        {
          const unsigned int ngroups = groups( m_pair_width );
          const size_t k = size_t(b) / ngroups;
          const int first = int( size_t(b) % ngroups ) * G;
          const int npair = m_npair[k];
          if( first >= npair ) return; // uniform in the block
          const int nq = ( npair - first < G ) ? ( npair - first ) : G;
          const int tid = ONIKA_CU_THREAD_IDX;
          const int wl = tid % RowWarpSize , qw = wl / W;
          const bool lane_used = qw < PPW;                        // the last lanes of a warp may be left over
          const int l = lane_used ? ( wl % W ) : 0;
          const int q = ( tid / RowWarpSize ) * PPW + ( lane_used ? qw : 0 );
          const int gbase = lane_used ? qw * W : wl;              // first lane of the neighbor in the warp
          auto src_lane = [&]( int ll ) -> int { return lane_used ? gbase + ll : wl; };

          ONIKA_CU_BLOCK_SHARED RealT s_pd[G][21];   // a(2) b(2) da_r(3) da_i(3) db_r(3) db_i(3) ux(3) sfac*w dsfac*w
          ONIKA_CU_BLOCK_SHARED double s_dr[G][3];
          ONIKA_CU_BLOCK_SHARED uint32_t s_j[G];
          ONIKA_CU_BLOCK_SHARED Cplx<RealT> s_y[NH];   // Y of the atom, shared by the neighbors of the block

          const size_t i = m_owned[k];
          const RealT * __restrict__ y_r = m_y_r + k * NH;
          const RealT * __restrict__ y_i = m_y_i + k * NH;

          for(int t=tid; t<NH; t+=BS) s_y[t] = Cplx<RealT>{ y_r[t] , y_i[t] };
          if( tid < nq )
          {
            const int qq = tid;
            const PackedPosition pi = m_pos[i];
            const int itype = int( pi.type );
            const uint32_t jg = m_pair_j[ k * m_pair_width + first + qq ];
            const PackedPosition pj = m_pos[jg];
            PairGeometry g; double rcut;
            pair_geometry<HasXForm>( m_t, pi, itype, pj, m_xform, g, rcut );
            const double r = g.r , rsq = r*r;
            const double rscale0 = m_t.rfac0 * M_PI / ( rcut - m_t.rmin0 );
            const double theta0 = ( r - m_t.rmin0 ) * rscale0;
            const double z0 = r * cos(theta0) / sin(theta0);
            const double dz0dr = z0 / r - ( r * rscale0 ) * ( rsq + z0*z0 ) / rsq;
            const double r0inv = 1.0 / sqrt( r*r + z0*z0 );
            const double dr0invdr = - r0inv * r0inv * r0inv * ( r + z0 * dz0dr );
            const double ux[3] = { g.dx / r , g.dy / r , g.dz / r };
            double da_r[3], da_i[3], db_r[3], db_i[3];
            for(int d=0;d<3;d++)
            {
              const double dr0inv = dr0invdr * ux[d];
              da_r[d] = dz0dr * ux[d] * r0inv + z0 * dr0inv;
              da_i[d] = - g.dz * dr0inv;
              db_r[d] = g.dy * dr0inv;
              db_i[d] = - g.dx * dr0inv;
            }
            da_i[2] += - r0inv;
            db_i[0] += - r0inv;
            db_r[1] += r0inv;
            s_pd[qq][0] = g.a_r; s_pd[qq][1] = g.a_i; s_pd[qq][2] = g.b_r; s_pd[qq][3] = g.b_i;
            for(int d=0;d<3;d++) { s_pd[qq][4+d] = da_r[d]; s_pd[qq][7+d] = da_i[d]; s_pd[qq][10+d] = db_r[d]; s_pd[qq][13+d] = db_i[d]; s_pd[qq][16+d] = ux[d]; }
            s_pd[qq][19] = g.sfac_w;
            s_pd[qq][20] = m_t.species_weight[ int(pj.type) ] * switching_derivative( r, rcut, m_t.rmin0, m_t.switch_flag );
            s_dr[qq][0] = g.dx; s_dr[qq][1] = g.dy; s_dr[qq][2] = g.dz;
            s_j[qq] = jg;
          }
          ONIKA_CU_BLOCK_SYNC();

          const bool active = lane_used && q < nq;
          RealT a_r=0, a_i=0, b_r=0, b_i=0, sfac_w=0, dsfac_w=0;
          RealT da_r[3]={0,0,0}, da_i[3]={0,0,0}, db_r[3]={0,0,0}, db_i[3]={0,0,0}, ux[3]={0,0,0};
          if( active )
          {
            a_r = s_pd[q][0]; a_i = s_pd[q][1]; b_r = s_pd[q][2]; b_i = s_pd[q][3];
            sfac_w = s_pd[q][19]; dsfac_w = s_pd[q][20];
            for(int d=0;d<3;d++) { da_r[d] = s_pd[q][4+d]; da_i[d] = s_pd[q][7+d]; db_r[d] = s_pd[q][10+d]; db_i[d] = s_pd[q][13+d]; ux[d] = s_pd[q][16+d]; }
          }

          // level 0: half element (0,0), u = 1, du = 0 (centre: weight 1, real part only), on lane 0
          RealT fq[3] = { RealT(0) , RealT(0) , RealT(0) };
          if( active && l == 0 ) for(int d=0;d<3;d++) fq[d] = dsfac_w * ux[d] * s_y[0].r;

          // cur: element (j-1, ma=l, mb) of the current column; sav: element (2mb+1, l, mb), start of column mb+1
          Cplx<RealT> cu = { RealT( l == 0 ? 1 : 0 ) , RealT(0) } , cd[3] = { {0,0} , {0,0} , {0,0} };
          Cplx<RealT> su = { RealT(0) , RealT(0) } , sd[3] = { {0,0} , {0,0} , {0,0} };

#         pragma unroll
          for(int mb=0; 2*mb<=TwoJ; mb++)
          {
#           pragma unroll
            for(int j = ( mb == 0 ? 1 : 2*mb ); j<=TwoJ; j++)
            {
              const bool from_sav = ( j == 2*mb );
              const int nrow = ( 2*mb < j ) ? ( j + 1 ) : ( mb + 1 );
              const bool valid = active && l < nrow;
              const int h = half_offset(j) + mb * (j+1) + ( l < nrow ? l : 0 );
              const ElementRecipe<RealT> rcp( m_t, h );
              const int la = src_lane( rcp.sa % j ) , lb = src_lane( rcp.sb % j );   // level j-1 rows have j elements
              const Cplx<RealT> xu = from_sav ? su : cu;
              const RealT Ar = rcp.ca_r * group_shfl( xu.r , la , RowWarpSize ) , Ai = rcp.ca_i * group_shfl( xu.i , la , RowWarpSize );
              const RealT Br = rcp.cb_r * group_shfl( xu.r , lb , RowWarpSize ) , Bi = rcp.cb_i * group_shfl( xu.i , lb , RowWarpSize );
              const RealT vr = cj_mul_r( a_r, a_i, Ar, Ai ) + cj_mul_r( b_r, b_i, Br, Bi );
              const RealT vi = cj_mul_i( a_r, a_i, Ar, Ai ) + cj_mul_i( b_r, b_i, Br, Bi );
              const Cplx<RealT> yh = s_y[h];
              const RealT yr = yh.r , yi = yh.i;   // premultiplied by the contraction weights
              Cplx<RealT> dv[3];
#             pragma unroll
              for(int d=0;d<3;d++)
              {
                const Cplx<RealT> xd = from_sav ? sd[d] : cd[d];
                const RealT dAr = rcp.ca_r * group_shfl( xd.r , la , RowWarpSize ) , dAi = rcp.ca_i * group_shfl( xd.i , la , RowWarpSize );
                const RealT dBr = rcp.cb_r * group_shfl( xd.r , lb , RowWarpSize ) , dBi = rcp.cb_i * group_shfl( xd.i , lb , RowWarpSize );
                const RealT dvr = cj_mul_r( da_r[d], da_i[d], Ar, Ai ) + cj_mul_r( a_r, a_i, dAr, dAi ) + cj_mul_r( db_r[d], db_i[d], Br, Bi ) + cj_mul_r( b_r, b_i, dBr, dBi );
                const RealT dvi = cj_mul_i( da_r[d], da_i[d], Ar, Ai ) + cj_mul_i( a_r, a_i, dAr, dAi ) + cj_mul_i( db_r[d], db_i[d], Br, Bi ) + cj_mul_i( b_r, b_i, dBr, dBi );
                dv[d] = Cplx<RealT>{ dvr , dvi };
                if( valid ) fq[d] += ( dsfac_w * vr * ux[d] + sfac_w * dvr ) * yr + ( dsfac_w * vi * ux[d] + sfac_w * dvi ) * yi;
              }
              cu = Cplx<RealT>{ vr , vi };
              for(int d=0;d<3;d++) cd[d] = dv[d];
              if( j == 2*mb+1 ) { su = cu; for(int d=0;d<3;d++) sd[d] = dv[d]; }
            }
          }

          // sum over the lanes of the neighbor (in double), then one thread adds the pair force
          double fij[3] = { double(fq[0]) , double(fq[1]) , double(fq[2]) };
#         pragma unroll
          for(int t=1; t<W; t++) for(int d=0;d<3;d++) { const double o = group_shfl( double(fq[d]) , src_lane(t) , RowWarpSize ); if( l == 0 ) fij[d] += o; }
          if( active && l == 0 )
          {
            for(int d=0;d<3;d++) fij[d] *= m_force_scale;
            const uint32_t jg = s_j[q];
            ONIKA_CU_ATOMIC_ADD( m_force[i].x , fij[0] );
            ONIKA_CU_ATOMIC_ADD( m_force[i].y , fij[1] );
            ONIKA_CU_ATOMIC_ADD( m_force[i].z , fij[2] );
            ONIKA_CU_ATOMIC_ADD( m_force[jg].x , -fij[0] );
            ONIKA_CU_ATOMIC_ADD( m_force[jg].y , -fij[1] );
            ONIKA_CU_ATOMIC_ADD( m_force[jg].z , -fij[2] );
            if constexpr ( HasVirial )
            {
              if( m_virial != nullptr )
              {
                double * v = & m_virial[i].m11;   // Mat3d: m11 m12 m13 m21 ... row-major
                for(int d=0;d<3;d++) for(int c=0;c<3;c++) ONIKA_CU_ATOMIC_ADD( v[3*d+c] , -fij[d] * s_dr[q][c] );
              }
            }
          }
        }
        else
        {
          (void)b;   // never launched on the CPU (the operator selects the level-by-level kernel there)
        }
      }
    };

    // ---------------------------------------------------------------------------------------------------------
    // per step: add the accumulated forces (all particles, ghosts included), energies and virials to the grid
    template<class CellsT, class EpFieldT, class VirialFieldT, bool HasEnergy, bool HasVirial>
    struct SnapOptimUnpackFunctor
    {
      CellsT m_cells;
      const size_t * m_offset = nullptr;
      IJK m_dims = {0,0,0};
      const Vec3d * m_force = nullptr;
      const double * m_energy = nullptr;  // null: no energy this step
      const Mat3d * m_virial = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
      {
        const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
        const unsigned int n = m_cells[cell].size();
        double * __restrict__ fx = m_cells[cell].field_pointer_or_null(field::fx);
        double * __restrict__ fy = m_cells[cell].field_pointer_or_null(field::fy);
        double * __restrict__ fz = m_cells[cell].field_pointer_or_null(field::fz);
        const size_t base = m_offset[cell];
        for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE)
        {
          const Vec3d f = m_force[base+p];
          fx[p] += f.x; fy[p] += f.y; fz[p] += f.z;
        }
        if constexpr ( HasEnergy )
        {
          if( m_energy != nullptr )
          {
            auto * __restrict__ ep = m_cells[cell].field_pointer_or_null( onika::soatl::FieldId<EpFieldT>{} );
            for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE) ep[p] += m_energy[base+p];
          }
        }
        if constexpr ( HasVirial )
        {
          auto * __restrict__ vir = m_cells[cell].field_pointer_or_null( onika::soatl::FieldId<VirialFieldT>{} );
          for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE) vir[p] += m_virial[base+p];
        }
      }
    };

  }
}

namespace onika
{
  namespace parallel
  {
    template<class C, class V> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimPackFunctor<C,V> > { static inline constexpr bool CudaCompatible = true; };
    template<class C> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimEllBuildFunctor<C> > { static inline constexpr bool CudaCompatible = true; };
    template<class R, int T, bool X, int G> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimUiYiFunctor<R,T,X,G> > { static inline constexpr bool CudaCompatible = true; };
    template<class R, int T> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimYAtomFunctor<R,T> > { static inline constexpr bool CudaCompatible = true; };
    template<class R, int T, int A> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimYMultiFunctor<R,T,A> > { static inline constexpr bool CudaCompatible = true; };
    template<class R, int T, bool X> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimPairListFunctor<R,T,X> > { static inline constexpr bool CudaCompatible = true; };
    template<class R, int T, bool X, int G> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimUGroupFunctor<R,T,X,G> > { static inline constexpr bool CudaCompatible = true; };
    template<class R, int T, bool X, bool V, int G> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimForceFunctor<R,T,X,V,G> > { static inline constexpr bool CudaCompatible = true; };
    template<class R, int T, bool X, bool V, int G> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimForceFusedFunctor<R,T,X,V,G> > { static inline constexpr bool CudaCompatible = true; };
    template<class R, int T, bool X, bool V, int P> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimForceRowFunctor<R,T,X,V,P> > { static inline constexpr bool CudaCompatible = true; };
    template<class C, class E, class V, bool HE, bool HV> struct BlockParallelForFunctorTraits< exaStamp::snap_optim::SnapOptimUnpackFunctor<C,E,V,HE,HV> > { static inline constexpr bool CudaCompatible = true; };
  }
}

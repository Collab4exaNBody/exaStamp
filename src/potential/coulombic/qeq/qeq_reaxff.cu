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

// qeq_reaxff: ReaxFF charge equilibration, writes field::charge of owned and ghost atoms before the force operators
// that use the charges (reaxff_nonbonded, coulombic_*).
//
//   minimise  sum_i chi_i q_i + 1/2 eta_i q_i^2 + sum_{i<j} H_ij q_i q_j   with  sum_i q_i = 0,
//   H_ij = Tap(r_ij) * 14.4 / cbrt( r_ij^3 + (gamma_i gamma_j)^-3/2 )    (eV, angstrom, e)
//
// Jacobi-preconditioned conjugate gradient on H s = -chi and H t = -1 (fused: one CG on the interleaved columns, each
// stopping when converged), q = s - (sum s / sum t) t, initial guesses extrapolated from the previous 4 calls. Each
// owned atom holds its full matrix row (neighbours within swb): one forward ghost exchange per iteration, on the device.
// Parameters chi, eta, gamma: from the ReaxFF force field (from_reaxff: true) or a file "itype chi eta gamma",
// itype = species index + 1. The s/t history is remapped by particle id when atoms move between cells or ranks.

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exanb/mpi/ghosts_comm_scheme.h>
#include <exaStamp/particle_species/particle_specie.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>
#include <onika/file_utils.h>
#include <onika/memory/allocator.h>

#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_launch.h>
#include <exaStamp/reactive/reactive_math.h>
#include <exaStamp/reactive/reactive_flat_ghosts.h>
#include <exanb/mpi/update_ghost_config.h>
#include <exaStamp/reactive/reaxff_params.h>

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include <iomanip>
#include <sstream>
#include <unordered_map>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  namespace qeq
  {
    static constexpr double COULOMB_EV_ANG = 14.4;       // e^2/(4 pi eps0) in eV.ang, rounded as in the reference codes
    static constexpr size_t kBlock = 16;                  // atoms per thread of the vector kernels
    static constexpr unsigned int kLanes = 16;            // GPU threads per matrix row (lane groups of the *Lanes kernels)

    // sum over the kLanes consecutive lanes of a group (lane 0 of the group gets the total). GPU only: every lane of the
    // group must call it. Groups never straddle a wavefront (kLanes divides the warp size).
    template<unsigned int W = kLanes>
    ONIKA_HOST_DEVICE_FUNC inline double lane_group_sum( double v )
    {
#     if defined(__HIP_DEVICE_COMPILE__)
      for(unsigned int d=W/2;d>0;d/=2) v += __shfl_down( v, d, W );
#     elif defined(__CUDA_ARCH__)
      for(unsigned int d=W/2;d>0;d/=2) v += __shfl_down_sync( 0xffffffffu, v, d, W );
#     endif
      return v;
    }

    // column matrix matvec on GPU: kColLanes lanes per row, lane g on the entries c = g mod kColLanes. With kSlice rows
    // per slice and kColLanes * kSlice lanes per wavefront, a wavefront reads kColLanes * kSlice consecutive entries
    static constexpr unsigned int kColLanes = 8;
    static inline unsigned int column_rows_per_block()
    {
      const unsigned int bs = std::min( unsigned(ONIKA_CU_MAX_THREADS_PER_BLOCK) , unsigned( onika::parallel::ParallelExecutionContext::gpu_block_size() ) );
      return std::max( bs / kColLanes , 1u );
    }

    // rows handled by one block of the *Lanes kernels: the host sizes the grid with rows_per_block, the kernel loops if
    // the block it gets is smaller (any block size multiple of kLanes works)
    static inline unsigned int lanes_rows_per_block()
    {
      const unsigned int bs = std::min( unsigned(ONIKA_CU_MAX_THREADS_PER_BLOCK) , unsigned( onika::parallel::ParallelExecutionContext::gpu_block_size() ) );
      return std::max( bs / kLanes , 1u );
    }

    struct QEqParamsRO
    {
      const double* chi = nullptr;      // [ntypes]
      const double* eta = nullptr;
      const double* gamma = nullptr;
      const double* shld = nullptr;      // [ntypes*ntypes] (gamma_i gamma_j)^-3/2, from ShieldingTableFunctor
      int ntypes = 0;
      double Tap[8] = {0,0,0,0,0,0,0,0};
      double coul = COULOMB_EV_ANG;      // e^2/(4 pi eps0) of the matrix (eV.ang)
    };

    // matrix value of a pair at distance^2 d2 (same arithmetic as CoulombMatrixFunctor)
    ONIKA_HOST_DEVICE_FUNC inline double coulomb_value( const QEqParamsRO* P, int ti, int tj, double d2 )
    {
      const double r = sqrt( d2 );
      const double shld = P->shld[ ti * P->ntypes + tj ];
      double Taper = P->Tap[7] * r + P->Tap[6];
      Taper = Taper * r + P->Tap[5];
      Taper = Taper * r + P->Tap[4];
      Taper = Taper * r + P->Tap[3];
      Taper = Taper * r + P->Tap[2];
      Taper = Taper * r + P->Tap[1];
      Taper = Taper * r + P->Tap[0];
      const double rdenom = reactive::inv_cbrt( r * r * r + shld );
      return Taper * P->coul * rdenom;
    }

    // Column matrix (sliced ELLPACK), see reactive::build_column_list: rows in slices of kSlice, column-major in a
    // slice: entry c of row i at ( (i/kSlice) * cap + c ) * kSlice + i%kSlice, cnt[i] entries. Consecutive rows at
    // consecutive addresses (coalesced), and a slice in one contiguous block (plain column-major over all n rows puts
    // the entries of a row n apart: one page per entry, the TLB misses made the matvec 2x slower than CSR).
    // flags[0]: rows over cap, flags[1]: longest of them.
    static constexpr size_t kSlice = 8;
    ONIKA_HOST_DEVICE_FUNC inline size_t column_index( size_t i, size_t c, size_t cap )
    {
      return ( ( i / kSlice ) * cap + c ) * kSlice + ( i % kSlice );
    }
    struct EmitCoulombColumn
    {
      static constexpr bool kColumn = true;
      int* j = nullptr; double* val = nullptr; uint32_t* cnt = nullptr; unsigned int* flags = nullptr;
      int64_t cap = 0; const QEqParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline bool active() const { return j != nullptr; }
      ONIKA_HOST_DEVICE_FUNC inline void col( size_t i, int64_t c, uint32_t jf, int ti, int tj, const Vec3d&, double d2 ) const
      {
        if( c >= cap ) return;
        const size_t q = column_index( i, size_t(c), size_t(cap) );
        j[q] = int( jf );
        val[q] = coulomb_value( P, ti, tj, d2 );
      }
      ONIKA_HOST_DEVICE_FUNC inline void end_row( size_t i, int64_t entries ) const
      {
        cnt[i] = uint32_t( entries < cap ? entries : cap );
        if( entries > cap )
        {
          ONIKA_CU_ATOMIC_ADD( flags[0] , 1u );
          ONIKA_CU_ATOMIC_MAX( flags[1] , static_cast<unsigned int>( entries ) );
        }
      }
    };
    struct ColumnMatrix
    {
      using emit_type = EmitCoulombColumn;
      // entries: device memory on a GPU (device_memory), else managed; written and read by the kernels only
      struct Entries { EllBuffer<int> j; EllBuffer<double> val; };
      size_t cap = 0, n = 0;
      bool device_memory = true;
      std::shared_ptr<Entries> dev;
      onika::memory::CudaMMVector<int> jmm;
      onika::memory::CudaMMVector<double> valmm;
      int* j = nullptr; double* val = nullptr;
      onika::memory::CudaMMVector<uint32_t> cnt;
      reactive::DeviceArray<unsigned int> flags;
      const QEqParamsRO* P = nullptr;
      inline EmitCoulombColumn make_emit( size_t n_nodes, bool gpu )
      {
        n = n_nodes;
        const size_t nv = std::max( cap * ( ( n + kSlice - 1 ) / kSlice ) * kSlice , size_t(1) );
        if( gpu && device_memory )
        {
          if( dev == nullptr ) dev = std::make_shared<Entries>();
          dev->j.reserve( nv, gpu ); dev->val.reserve( nv, gpu );
          j = dev->j.data(); val = dev->val.data();
        }
        else
        {
          reactive::grow_device( jmm, nv ); reactive::grow_device( valmm, nv );
          j = jmm.data(); val = valmm.data();
        }
        reactive::grow_device( cnt, std::max( n , size_t(1) ) );
        flags.resize( 2, gpu );
        flags.host()[0] = flags.host()[1] = 0; flags.to_device( 2 );
        return EmitCoulombColumn{ j, val, cnt.data(), flags.data(), int64_t(cap), P };
      }
      inline bool complete() { flags.to_host( 2 ); return flags.host()[0] == 0; }
      inline size_t longest() const { return flags.m_host[1]; }
    };

    struct QEqWork
    {
      reactive::BondList H;                                 // matrix rows (CSR over all atoms, used for owned rows)
      onika::memory::CudaMMVector<double> Hval;             // [nnz]
      ColumnMatrix Hc;                                      // the matrix in column storage (ell_matrix)
      onika::memory::CudaMMVector<char> local;              // [n]
      onika::memory::CudaMMVector<int64_t> tag;             // [n]
      onika::memory::CudaMMVector<double> x, b, r, d, q, p;   // [2n] columns s,t interleaved: x[2i] = s_i, x[2i+1] = t_i
      onika::memory::CudaMMVector<double> Hdia_inv, eta_i, charge;  // [n]
      onika::memory::CudaMMVector<double> s_hist, t_hist;   // [4n]
      reactive::DeviceArray<double> red;                    // reduction accumulators
      onika::memory::CudaMMVector<double> chi, eta, gamma;  // per species
      onika::memory::CudaMMVector<double> shld;             // per species pair
      reactive::FlatGhostExchanger ghosts;
      onika::memory::CudaMMVector<int64_t> prev_key;        // [n] previous call: particle id of owned atoms, -1 else
      size_t prev_n = 0;
      bool has_prev = false;
    };

    // flat atoms: owned flag, id (thread per cell)
    template<class CellsT>
    struct QEqGatherFunctor
    {
      CellsT* cells = nullptr; const size_t* poff = nullptr; IJK dims; ssize_t gl = 0;
      char* local = nullptr; int64_t* tag = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t c ) const
      {
        const IJK loc = grid_index_to_ijk( dims, c );
        const char own = ( loc.i >= gl && loc.j >= gl && loc.k >= gl && loc.i < dims.i - gl && loc.j < dims.j - gl && loc.k < dims.k - gl ) ? 1 : 0;
        const unsigned int np = cells[c].size();
        for(unsigned int p=0;p<np;p++) { const size_t i = poff[c] + p; local[i] = own; tag[i] = cells[c][field::id][p]; }
      }
    };

    // shielding per species pair, on the device (same pow as the per-entry evaluation it replaces: same values)
    struct ShieldingTableFunctor
    {
      const double* gamma = nullptr; int nt = 0; double* shld = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t k ) const
      {
        const int ti = int(k) / nt, tj = int(k) % nt;
        shld[k] = pow( gamma[ti] * gamma[tj], -1.5 );
      }
    };

    // matrix values of the owned rows (calculate_H)
    struct CoulombMatrixFunctor
    {
      reactive::BondListView H; const char* local = nullptr; const QEqParamsRO* P = nullptr; double* val = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        if( !local[i] ) return;
        const int ti = H.type[i];
        for(int64_t q=H.offset[i];q<H.offset[i+1];q++)
        {
          const int tj = H.type[ H.j[q] ];
          const double* d = H.rij + 3*q;
          const double r = sqrt( d[0]*d[0] + d[1]*d[1] + d[2]*d[2] );
          const double shld = P->shld[ ti * P->ntypes + tj ];
          double Taper = P->Tap[7] * r + P->Tap[6];
          Taper = Taper * r + P->Tap[5];
          Taper = Taper * r + P->Tap[4];
          Taper = Taper * r + P->Tap[3];
          Taper = Taper * r + P->Tap[2];
          Taper = Taper * r + P->Tap[1];
          Taper = Taper * r + P->Tap[0];
          const double rdenom = reactive::inv_cbrt( r * r * r + shld );
          val[q] = Taper * P->coul * rdenom;
        }
      }
    };

    // ELL builds: the fill pass of the pattern writes the matrix values directly (no rij), same arithmetic as
    // CoulombMatrixFunctor (same values)
    struct EmitCoulomb
    {
      static constexpr bool kColumn = false;
      int* j = nullptr; double* val = nullptr; const QEqParamsRO* P = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline bool active() const { return j != nullptr; }
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( int64_t q, uint32_t jf, int ti, int tj, const Vec3d&, double d2 ) const
      {
        j[q] = int( jf );
        val[q] = coulomb_value( P, ti, tj, d2 );
      }
    };
    struct EmitCoulombFactory
    {
      using emit_type = EmitCoulomb;
      static constexpr bool kRij = false;
      onika::memory::CudaMMVector<double>* Hval = nullptr; const QEqParamsRO* P = nullptr;
      template<class BL> inline EmitCoulomb operator () ( BL& bl ) const
      {
        const size_t nv = std::max( size_t(bl.nbonds) , size_t(1) );
        reactive::grow_device( *Hval, nv );
        return EmitCoulomb{ bl.j.data(), Hval->data(), P };
      }
    };

    // same as CoulombMatrixFunctor with kLanes threads per row: consecutive lanes on consecutive entries (coalesced)
    struct CoulombMatrixLanesFunctor
    {
      reactive::BondListView H; const char* local = nullptr; const QEqParamsRO* P = nullptr; double* val = nullptr;
      size_t n = 0; unsigned int rows_per_block = 1;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t blk ) const
      {
        const unsigned int t = ONIKA_CU_THREAD_IDX, lane = t % kLanes, groups = ONIKA_CU_BLOCK_SIZE / kLanes;
        for(unsigned int g=t/kLanes; g<rows_per_block; g+=groups)
        {
          const size_t i = blk * rows_per_block + g;
          if( i >= n || !local[i] ) continue;
          const int ti = H.type[i];
          for(int64_t q=H.offset[i]+lane;q<H.offset[i+1];q+=kLanes)
          {
            const int tj = H.type[ H.j[q] ];
            const double* d = H.rij + 3*q;
            const double r = sqrt( d[0]*d[0] + d[1]*d[1] + d[2]*d[2] );
            const double shld = P->shld[ ti * P->ntypes + tj ];
            double Taper = P->Tap[7] * r + P->Tap[6];
            Taper = Taper * r + P->Tap[5];
            Taper = Taper * r + P->Tap[4];
            Taper = Taper * r + P->Tap[3];
            Taper = Taper * r + P->Tap[2];
            Taper = Taper * r + P->Tap[1];
            Taper = Taper * r + P->Tap[0];
            const double rdenom = reactive::inv_cbrt( r * r * r + shld );
            val[q] = Taper * P->coul * rdenom;
          }
        }
      }
    };

    // per-atom setup and extrapolated initial guesses (init_matvec), owned atoms
    struct InitFunctor
    {
      const char* local = nullptr; const int* type = nullptr; const QEqParamsRO* P = nullptr;
      double *Hdia_inv, *b, *x, *eta_i; const double *s_hist, *t_hist;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        if( !local[i] ) { x[2*i] = x[2*i+1] = 0.0; return; }
        const int ti = type[i];
        eta_i[i] = P->eta[ti];
        Hdia_inv[i] = 1. / P->eta[ti];
        b[2*i] = -P->chi[ti];
        b[2*i+1] = -1.0;
        const double* th = t_hist + 4*i;
        const double* sh = s_hist + 4*i;
        x[2*i] = 4*( sh[0] + sh[2] ) - ( 6*sh[1] + sh[3] );
        x[2*i+1] = th[2] + 3 * ( th[0] - th[1] );
      }
    };

    // y = eta x + H x on both columns (owned rows, x needed on ghosts)
    struct MatvecFunctor
    {
      reactive::BondListView H; const double* val = nullptr; const char* local = nullptr; const double* eta_i = nullptr;
      const double* x = nullptr; double* y = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        if( !local[i] ) return;
        double y0 = eta_i[i] * x[2*i], y1 = eta_i[i] * x[2*i+1];
        for(int64_t q=H.offset[i];q<H.offset[i+1];q++)
        {
          const int j = H.j[q];
          y0 += val[q] * x[2*j];
          y1 += val[q] * x[2*j+1];
        }
        y[2*i] = y0; y[2*i+1] = y1;
      }
    };

    // same as MatvecFunctor (same sum order) on the column matrix: a thread per row, coalesced reads
    struct MatvecColumnFunctor
    {
      const int* jc = nullptr; const double* val = nullptr; const uint32_t* cnt = nullptr; size_t cap = 0;
      const char* local = nullptr; const double* eta_i = nullptr; const double* x = nullptr; double* y = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        if( !local[i] ) return;
        double y0 = eta_i[i] * x[2*i], y1 = eta_i[i] * x[2*i+1];
        const unsigned int nc = cnt[i];
        for(unsigned int c=0;c<nc;c++)
        {
          const size_t q = column_index( i, c, cap );
          const int j = jc[q];
          y0 += val[q] * x[2*j];
          y1 += val[q] * x[2*j+1];
        }
        y[2*i] = y0; y[2*i+1] = y1;
      }
    };

    // same as MatvecColumnFunctor with kColLanes threads per row (sum order as the lane kernels: partial sums, then a
    // reduction over the lanes)
    struct MatvecColumnLanesFunctor
    {
      const int* jc = nullptr; const double* val = nullptr; const uint32_t* cnt = nullptr; size_t cap = 0;
      const char* local = nullptr; const double* eta_i = nullptr; const double* x = nullptr; double* y = nullptr;
      size_t n = 0; unsigned int rows_per_block = 1;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t blk ) const
      {
        const unsigned int t = ONIKA_CU_THREAD_IDX, lane = t % kColLanes, groups = ONIKA_CU_BLOCK_SIZE / kColLanes;
        for(unsigned int g=t/kColLanes; g<rows_per_block; g+=groups)
        {
          const size_t i = blk * rows_per_block + g;
          const bool row = i < n && local[i];
          double y0 = 0.0, y1 = 0.0;
          if( row )
          {
            const unsigned int nc = cnt[i];
            for(unsigned int c=lane;c<nc;c+=kColLanes)
            {
              const size_t q = column_index( i, c, cap );
              const int j = jc[q];
              const double v = val[q];
              y0 += v * x[2*j];
              y1 += v * x[2*j+1];
            }
          }
          y0 = lane_group_sum<kColLanes>( y0 );
          y1 = lane_group_sum<kColLanes>( y1 );
          if( row && lane == 0 ) { y[2*i] = eta_i[i] * x[2*i] + y0; y[2*i+1] = eta_i[i] * x[2*i+1] + y1; }
        }
      }
    };

    // same as MatvecFunctor with kLanes threads per row (partial sums per lane, then a lane-group reduction: the sum order
    // differs from the scalar kernel, results differ in the last bits)
    struct MatvecLanesFunctor
    {
      reactive::BondListView H; const double* val = nullptr; const char* local = nullptr; const double* eta_i = nullptr;
      const double* x = nullptr; double* y = nullptr;
      size_t n = 0; unsigned int rows_per_block = 1;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t blk ) const
      {
        const unsigned int t = ONIKA_CU_THREAD_IDX, lane = t % kLanes, groups = ONIKA_CU_BLOCK_SIZE / kLanes;
        // every lane of a group runs the same number of outer iterations (g depends only on t/kLanes): the shuffles
        // below are reached by the whole group
        for(unsigned int g=t/kLanes; g<rows_per_block; g+=groups)
        {
          const size_t i = blk * rows_per_block + g;
          const bool row = i < n && local[i];
          double y0 = 0.0, y1 = 0.0;
          if( row )
          {
            for(int64_t q=H.offset[i]+lane;q<H.offset[i+1];q+=kLanes)
            {
              const int j = H.j[q];
              const double v = val[q];
              y0 += v * x[2*j];
              y1 += v * x[2*j+1];
            }
          }
          y0 = lane_group_sum( y0 );
          y1 = lane_group_sum( y1 );
          if( row && lane == 0 ) { y[2*i] = eta_i[i] * x[2*i] + y0; y[2*i+1] = eta_i[i] * x[2*i+1] + y1; }
        }
      }
    };

    // blocked vector operations on the owned atoms, both columns (column c updated only if act[c]); partial sums reduced
    // by atomics into red[0..3]
    struct VecFunctor
    {
      enum Op { RESIDUAL_PRECOND, DOT, AXPY_PRECOND, UPDATE_D, SUM_X, SUM_Q } op = DOT;
      size_t n = 0; const char* local = nullptr; const double* Hdia_inv = nullptr;
      double *x = nullptr, *r = nullptr, *d = nullptr, *p = nullptr; const double *b = nullptr, *q = nullptr;
      double alpha[2] = {0,0}, beta[2] = {0,0}; int act[2] = {1,1};
      double* red = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t blk ) const
      {
        const size_t i1 = ( blk + 1 ) * kBlock < n ? ( blk + 1 ) * kBlock : n;
        double s[4] = {0,0,0,0};
        for(size_t i=blk*kBlock;i<i1;i++)
        {
          if( !local[i] ) continue;
          for(int c=0;c<2;c++)
          {
            const size_t k = 2*i + c;
            switch( op )
            {
              case RESIDUAL_PRECOND: r[k] = b[k] - q[k]; d[k] = r[k] * Hdia_inv[i]; s[c] += r[k] * d[k]; s[2+c] += b[k] * b[k]; break;
              case DOT: if( act[c] ) s[c] += d[k] * q[k]; break;
              case AXPY_PRECOND: if( act[c] ) { x[k] += alpha[c] * d[k]; r[k] -= alpha[c] * q[k]; p[k] = r[k] * Hdia_inv[i]; s[c] += r[k] * p[k]; } break;
              case UPDATE_D: if( act[c] ) d[k] = p[k] + beta[c] * d[k]; break;
              case SUM_X: s[c] += x[k]; break;
              case SUM_Q: if( c == 0 ) s[0] += q[i]; break;
            }
          }
        }
        if( red != nullptr ) for(int c=0;c<4;c++) if( s[c] != 0.0 ) ONIKA_CU_ATOMIC_ADD( red[c] , s[c] );
      }
    };

    // number of atoms whose key (particle id if owned, else -1) differs from the previous call
    struct KeyCompareFunctor
    {
      size_t n = 0; const char* local = nullptr; const int64_t* tag = nullptr; const int64_t* prev_key = nullptr; double* red = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t blk ) const
      {
        const size_t i1 = ( blk + 1 ) * kBlock < n ? ( blk + 1 ) * kBlock : n;
        double cnt = 0.0;
        for(size_t i=blk*kBlock;i<i1;i++) if( ( local[i] ? tag[i] : int64_t(-1) ) != prev_key[i] ) cnt += 1.0;
        if( cnt != 0.0 ) ONIKA_CU_ATOMIC_ADD( red[0] , cnt );
      }
    };

    // history shift after a solve: s_hist = { s, s_hist[0..2] }, t_hist likewise, keys of this call
    struct HistoryShiftFunctor
    {
      const char* local = nullptr; const int64_t* tag = nullptr; const double* x = nullptr;
      double *s_hist = nullptr, *t_hist = nullptr; int64_t* prev_key = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        double* sh = s_hist + 4*i; double* th = t_hist + 4*i;
        if( !local[i] ) { for(int k=0;k<4;k++) sh[k] = th[k] = 0.0; prev_key[i] = -1; return; }
        for(int k=3;k>0;k--) { sh[k] = sh[k-1]; th[k] = th[k-1]; }
        sh[0] = x[2*i]; th[0] = x[2*i+1];
        prev_key[i] = tag[i];
      }
    };

    // q = s - u t on the owned atoms
    struct ChargeFunctor
    {
      const char* local = nullptr; const double* x = nullptr; double u = 0; double* qout = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const { if( local[i] ) qout[i] = x[2*i] - u * x[2*i+1]; }
    };

    // flat charges into field::charge, ghosts included (thread per cell)
    template<class CellsT>
    struct ScatterChargeFunctor
    {
      CellsT* cells = nullptr; const size_t* poff = nullptr; const double* qflat = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t c ) const
      {
        const unsigned int np = cells[c].size();
        for(unsigned int p=0;p<np;p++) cells[c][field::charge][p] = qflat[ poff[c] + p ];
      }
    };
  }

  template<class GridT, class = AssertGridHasFields< GridT, field::_type, field::_id, field::_charge > >
  class QEqReaxFF : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi               , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid              , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain            , INPUT , REQUIRED );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors   , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( GhostCommunicationScheme  , ghost_comm_scheme , INPUT , OPTIONAL , DocString{"ghost scheme of the last ghost update"} );
    ADD_SLOT( UpdateGhostConfig         , update_ghost_config , INPUT , UpdateGhostConfig{} , DocString{"MPI gets the GPU buffers of the charges if gpu_buffer_pack is true and staging_buffer false (GPU-aware MPI), else host memory"} );
    ADD_SLOT( ParticleSpecies           , species           , INPUT , REQUIRED );
    ADD_SLOT( reaxff::ReaxFFContext     , reaxff            , INPUT , OPTIONAL , DocString{"ReaxFF parameters (from_reaxff)"} );
    ADD_SLOT( bool                      , from_reaxff       , INPUT , false , DocString{"chi, eta, gamma from the ReaxFF force field (needs reaxff_init)"} );
    ADD_SLOT( std::string               , param_file        , INPUT , "" , DocString{"parameter file: itype chi eta gamma, itype = species index + 1"} );
    ADD_SLOT( double                    , swa               , INPUT , 0.0 , DocString{"lower taper radius (ang)"} );
    ADD_SLOT( double                    , swb               , INPUT , 10.0 , DocString{"upper taper radius (ang), interaction cutoff"} );
    ADD_SLOT( double                    , tolerance         , INPUT , 1.0e-6 , DocString{"CG relative residual tolerance"} );
    ADD_SLOT( bool                      , consistent_coulomb, INPUT , false , DocString{"matrix Coulomb constant 332.06371/23.02 = 14.4250 eV.ang, consistent with the ReaxFF energy (332.06371 kcal/mol.ang, chi and eta x 23.02): the charges then minimise the reported energy and the forces are its exact gradient. Default false: 14.4, as the reference codes (forces not exactly conservative)"} );
    ADD_SLOT( long                      , maxiter           , INPUT , 200 , DocString{"maximum CG iterations"} );
    ADD_SLOT( bool                      , verbose           , INPUT , false , DocString{"print iterations and charge sums"} );
    ADD_SLOT( bool                      , lane_kernels      , INPUT , true , DocString{"GPU: matrix values and products with 16 threads per row (false: one thread per row)"} );
    ADD_SLOT( bool                      , use_ell           , INPUT , true , DocString{"pair candidates from the shared ELL list (decoded once per neighbor list build) instead of the chunk streams at every call; needs chunk size 1, else the streams are used"} );
    ADD_SLOT( long                      , ell_matrix        , INPUT , -1 , DocString{"with use_ell: matrix in sliced column (ELLPACK) storage, written in one pass (no count pass) and read by a thread per row, coalesced on GPU. -1: on GPU only, 0: never, 1: always. Same entries and sums as the CSR matrix with lane_kernels false"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( EllNeighborsCache         , ell_neighbors     , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );
    ADD_SLOT( bool                      , device_matrix     , INPUT , true , DocString{"column matrix in GPU memory instead of managed memory (HIP)"} );
    ADD_SLOT( double                    , rcut_max          , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( long                      , qeq_iterations    , OUTPUT , DocString{"matrix-vector products of the last call (s and t solves)"} );
    // not PRIVATE: compute_force is instantiated twice (initial evaluation, time loop); one state for both keeps the charge
    // history of the first solve and allocates the matrix once
    ADD_SLOT( qeq::QEqWork              , qeq_work          , INPUT_OUTPUT , qeq::QEqWork{} , DocString{"work arrays, matrix and charge history"} );

    template<class T> static inline void grow(onika::memory::CudaMMVector<T>& v, size_t n) { reactive::grow_device( v, n ); }

    inline void load_parameters()
    {
      qeq::QEqWork& wk = *qeq_work;
      const size_t ns = species->size();
      if( wk.chi.size() == ns ) return;
      wk.chi.assign( ns, 0.0 ); wk.eta.assign( ns, 0.0 ); wk.gamma.assign( ns, 0.0 );
      if( *from_reaxff )
      {
        if( ! reaxff.has_value() || ! reaxff->initialized ) fatal_error() << "qeq_reaxff: from_reaxff needs reaxff_init" << std::endl;
        for(size_t s=0;s<ns;s++)
        {
          const int t = reaxff->species_type[s];
          if( t < 0 ) continue;
          const auto& sb = reaxff->params.atom_prm[ reaxff->ptype_to_ffield[t] ];
          wk.chi[s] = sb.chi; wk.eta[s] = sb.eta; wk.gamma[s] = sb.gamma;
        }
      }
      else
      {
        const std::string fname = onika::data_file_path( *param_file );
        std::ifstream in( fname );
        if( ! in ) fatal_error() << "qeq_reaxff: cannot open param file '" << fname << "'" << std::endl;
        std::string line;
        size_t nread = 0;
        while( std::getline( in, line ) && nread < ns )
        {
          std::istringstream ss( line );
          int itype; double c, e, g;
          if( ! ( ss >> itype >> c >> e >> g ) ) continue;
          if( itype < 1 || size_t(itype) > ns ) fatal_error() << "qeq_reaxff: invalid type " << itype << " in " << fname << std::endl;
          wk.chi[itype-1] = c; wk.eta[itype-1] = e; wk.gamma[itype-1] = g;
          ++ nread;
        }
      }
      for(size_t s=0;s<ns;s++)
      {
        lout << "QEq " << species->at(s).name() << " : chi=" << wk.chi[s] << " eta=" << wk.eta[s] << " gamma=" << wk.gamma[s] << std::endl;
        if( wk.eta[s] == 0.0 ) fatal_error() << "qeq_reaxff: no QEq parameters for species " << species->at(s).name() << std::endl;
      }
    }

    // bond list options with the ELL candidates of the shared list when enabled and possible
    inline reactive::BondListOptions bond_list_options( bool reverse, bool owned_rows_only )
    {
      reactive::BondListOptions o; o.reverse = reverse; o.owned_rows_only = owned_rows_only;
      if( *use_ell && chunk_neighbors->m_chunk_size == 1 )
      {
        o.ell = & ell_neighbors->state();
        o.ell_build_id = chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr;
        o.ell_streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
      }
      ldbg << pathname() << ": pair candidates from " << ( o.ell != nullptr ? "the ELL list" : "the chunk streams" ) << " (chunk size "
           << chunk_neighbors->m_chunk_size << ", build id " << ( chunk_neighbors_build_id.has_value() ? "present" : "absent" ) << ")" << std::endl;
      return o;
    }

  public:
    inline void execute() override final
    {
      *rcut_max = std::max( *rcut_max , *swb );
      if( grid->number_of_cells() == 0 ) return;
      using namespace qeq;
      const reactive::OnikaLauncher<QEqReaxFF> pec{ this };
      QEqWork& wk = *qeq_work;
      load_parameters();

      // parameters and taper (init_taper)
      QEqParamsRO Pv;
      Pv.chi = wk.chi.data(); Pv.eta = wk.eta.data(); Pv.gamma = wk.gamma.data(); Pv.ntypes = int( wk.chi.size() );
      {
        const double a = *swa, b = *swb;
        const double d7 = pow( b - a, 7 ), a2 = a*a, a3 = a2*a, b2 = b*b, b3 = b2*b;
        Pv.coul = *consistent_coulomb ? reaxff::COULOMB_KCAL_ANG / reaxff::EV_TO_KCALMOL : COULOMB_EV_ANG;
        Pv.Tap[7] =  20.0 / d7;
        Pv.Tap[6] = -70.0 * (a + b) / d7;
        Pv.Tap[5] =  84.0 * (a2 + 3.0*a*b + b2) / d7;
        Pv.Tap[4] = -35.0 * (a3 + 9.0*a2*b + 9.0*a*b2 + b3) / d7;
        Pv.Tap[3] = 140.0 * (a3*b + 3.0*a2*b2 + a*b3) / d7;
        Pv.Tap[2] =-210.0 * (a3*b2 + a2*b3) / d7;
        Pv.Tap[1] = 140.0 * a3 * b3 / d7;
        Pv.Tap[0] = (-35.0*a3*b2*b2 + 21.0*a2*b3*b2 - 7.0*a*b3*b3 + b3*b3*b) / d7;
      }
      {
        const size_t nt = wk.chi.size();
        if( wk.shld.size() != nt * nt )
        {
          wk.shld.assign( nt * nt, 0.0 );
          pec.flat( nt * nt , ShieldingTableFunctor{ wk.gamma.data(), int(nt), wk.shld.data() } , "qeq_shielding_table" );
        }
        Pv.shld = wk.shld.data();
      }
      onika::memory::CudaMMVector<QEqParamsRO> Pmm( 1, Pv );
      const QEqParamsRO* P = Pmm.data();

      // matrix pattern: all neighbours within swb, species index as type. Owned rows only (the matrix kernels skip the
      // ghost rows) and no reverse indices (unused here; O(entries x row length) for ~370-entry rows)
      std::vector<int> sp_type( species->size() );
      for(size_t s=0;s<sp_type.size();s++) sp_type[s] = int(s);
      // ELL candidates: matrix values written by the fill pass (no rij); chunk streams: rij, then CoulombMatrix*Functor
      const reactive::BondListOptions hopt = bond_list_options( /*reverse*/ false, /*owned_rows_only*/ true );
      const bool values_in_fill = hopt.ell != nullptr;
      const bool column = values_in_fill && ( *ell_matrix > 0 || ( *ell_matrix < 0 && pec.gpu() ) );
      if( column )
      {
        wk.Hc.P = P; wk.Hc.device_memory = *device_matrix;
        reactive::build_column_list( *grid, *chunk_neighbors, *domain, sp_type, reactive::KeepWithinCutoff{ (*swb) * (*swb) }, wk.H, pec,
                                     hopt, wk.Hc );
        ldbg << "qeq_reaxff: column matrix, " << wk.Hc.cap << " entries per row" << std::endl;
      }
      else
      {
        reactive::build_bond_list( *grid, *chunk_neighbors, *domain, sp_type, reactive::KeepWithinCutoff{ (*swb) * (*swb) }, wk.H, pec,
                                  hopt, qeq::EmitCoulombFactory{ &wk.Hval, P } );
      }
      const reactive::BondListView Hv = wk.H.view();
      const size_t n = grid->number_of_particles();
      const size_t na = std::max( n , size_t(1) );
      grow( wk.Hval, std::max( size_t(wk.H.nbonds) , size_t(1) ) );
      grow( wk.local, na ); grow( wk.tag, na );
      for( auto* v : { &wk.x, &wk.b, &wk.r, &wk.d, &wk.q, &wk.p } ) grow( *v, 2*na );
      for( auto* v : { &wk.Hdia_inv, &wk.eta_i, &wk.charge } ) grow( *v, na );
      wk.red.resize( 4, pec.gpu() );

      QEqGatherFunctor<typename GridT::CellParticles> ga{ grid->kernel_cells( pec.gpu(), false ), grid->cell_particle_offset_data(), grid->dimension(), ssize_t( grid->ghost_layers() ), wk.local.data(), wk.tag.data() };
      pec.flat( grid->number_of_cells() , ga , "qeq_gather" );
      const bool lanes = *lane_kernels && pec.gpu();       // lane-group kernels (GPU only)
      const unsigned int rpb = lanes_rows_per_block();
      const unsigned int crpb = column_rows_per_block();
      const size_t nrowblk = ( n + rpb - 1 ) / rpb;
      if( values_in_fill ) {}
      else if( lanes ) pec.block( nrowblk , CoulombMatrixLanesFunctor{ Hv, wk.local.data(), P, wk.Hval.data(), n, rpb } , "qeq_coulomb_matrix" );
      else             pec.flat( n , CoulombMatrixFunctor{ Hv, wk.local.data(), P, wk.Hval.data() } , "qeq_coulomb_matrix" );

      // history of the owned atoms: kept in flat order if the owned atoms did not move in the flat order, else remapped
      bool same_order = wk.has_prev && wk.prev_n == n;
      if( same_order )
      {
        wk.red.host()[0] = 0.0; wk.red.to_device( 1 );
        pec.flat( ( n + kBlock - 1 ) / kBlock , KeyCompareFunctor{ n, wk.local.data(), wk.tag.data(), wk.prev_key.data(), wk.red.data() } , "qeq_history_check" );
        wk.red.to_host( 1 );
        same_order = ( wk.red.host()[0] == 0.0 );
      }
      if( ! same_order )
      {
        std::unordered_map<int64_t, size_t> old_index;
        std::vector<double> old_s, old_t;
        if( wk.has_prev )
        {
          old_index.reserve( wk.prev_n );
          for(size_t i=0;i<wk.prev_n;i++) if( wk.prev_key[i] >= 0 ) old_index[ wk.prev_key[i] ] = i;
          old_s.assign( wk.s_hist.begin(), wk.s_hist.begin() + 4*wk.prev_n );
          old_t.assign( wk.t_hist.begin(), wk.t_hist.begin() + 4*wk.prev_n );
        }
        grow( wk.s_hist, 4*na ); grow( wk.t_hist, 4*na ); grow( wk.prev_key, na );
        for(size_t i=0;i<n;i++)
        {
          double* sh = wk.s_hist.data() + 4*i; double* th = wk.t_hist.data() + 4*i;
          for(int k=0;k<4;k++) sh[k] = th[k] = 0.0;
          if( ! wk.local[i] ) continue;
          auto it = old_index.find( wk.tag[i] );
          if( it != old_index.end() ) for(int k=0;k<4;k++) { sh[k] = old_s[ 4*it->second + k ]; th[k] = old_t[ 4*it->second + k ]; }
        }
      }
      pec.flat( n , InitFunctor{ wk.local.data(), Hv.type, P, wk.Hdia_inv.data(), wk.b.data(), wk.x.data(), wk.eta_i.data(),
                                  wk.s_hist.data(), wk.t_hist.data() } , "qeq_init" );

      // forward ghost exchange of a flat vector of ncol values per atom
      const GhostCommunicationScheme* scheme = ghost_comm_scheme.has_value() ? ghost_comm_scheme.get_pointer() : nullptr;
      int nprocs = 1; MPI_Comm_size( *mpi, &nprocs );
      const size_t* poff = grid->cell_particle_offset_data();
      if( scheme == nullptr )
      {
        if( nprocs > 1 || grid->ghost_layers() > 0 ) fatal_error() << "qeq_reaxff: no ghost communication scheme (a ghost update must run before qeq_reaxff)" << std::endl;
      }
      else wk.ghosts.build( *mpi, *scheme, poff );
      const bool gpu_aware_mpi = update_ghost_config->gpu_buffer_pack && ! update_ghost_config->staging_buffer;
      auto to_ghosts = [&](onika::memory::CudaMMVector<double>& v, size_t ncol)
      {
        if( scheme != nullptr ) wk.ghosts.forward( *mpi, v.data(), int(ncol), pec, gpu_aware_mpi );
      };
      const size_t nblk = ( n + kBlock - 1 ) / kBlock;
      auto vec = [&](VecFunctor f, double red_out[4])
      {
        double* rh = wk.red.host();
        for(int c=0;c<4;c++) rh[c] = 0.0;
        wk.red.to_device( 4 );
        f.n = n; f.local = wk.local.data(); f.Hdia_inv = wk.Hdia_inv.data(); f.red = wk.red.data();
        pec.flat( nblk , f , "qeq_vector" );
        wk.red.to_host( 4 );
        double loc[4] = { rh[0], rh[1], rh[2], rh[3] };
        MPI_Allreduce( loc, red_out, 4, MPI_DOUBLE, MPI_SUM, *mpi );
      };
      auto matvec = [&](onika::memory::CudaMMVector<double>& x, onika::memory::CudaMMVector<double>& y)
      {
        to_ghosts( x, 2 );
        if( column && lanes ) pec.block( ( n + crpb - 1 ) / crpb , MatvecColumnLanesFunctor{ wk.Hc.j, wk.Hc.val, wk.Hc.cnt.data(), wk.Hc.cap, wk.local.data(), wk.eta_i.data(), x.data(), y.data(), n, crpb } , "qeq_matvec" );
        else if( column ) pec.flat( n , MatvecColumnFunctor{ wk.Hc.j, wk.Hc.val, wk.Hc.cnt.data(), wk.Hc.cap, wk.local.data(), wk.eta_i.data(), x.data(), y.data() } , "qeq_matvec" );
        else if( lanes ) pec.block( nrowblk , MatvecLanesFunctor{ Hv, wk.Hval.data(), wk.local.data(), wk.eta_i.data(), x.data(), y.data(), n, rpb } , "qeq_matvec" );
        else             pec.flat( n , MatvecFunctor{ Hv, wk.Hval.data(), wk.local.data(), wk.eta_i.data(), x.data(), y.data() } , "qeq_matvec" );
      };

      // fused preconditioned conjugate gradient on the columns s, t (a column stops when converged)
      double red[4];
      matvec( wk.x, wk.q );
      VecFunctor f0; f0.op = VecFunctor::RESIDUAL_PRECOND; f0.b = wk.b.data(); f0.q = wk.q.data(); f0.r = wk.r.data(); f0.d = wk.d.data();
      vec( f0, red );
      double sig_new[2] = { red[0], red[1] };
      const double b_norm[2] = { sqrt( red[2] ), sqrt( red[3] ) };
      int act[2], iters[2] = { 1, 1 };
      auto update_active = [&]() { for(int c=0;c<2;c++) act[c] = ( iters[c] < *maxiter && sqrt( sig_new[c] ) / b_norm[c] > *tolerance ) ? 1 : 0; };
      update_active();
      while( act[0] || act[1] )
      {
        matvec( wk.d, wk.q );
        VecFunctor fd; fd.op = VecFunctor::DOT; fd.d = wk.d.data(); fd.q = wk.q.data(); fd.act[0] = act[0]; fd.act[1] = act[1];
        vec( fd, red );
        VecFunctor fa; fa.op = VecFunctor::AXPY_PRECOND; fa.x = wk.x.data(); fa.d = wk.d.data(); fa.r = wk.r.data(); fa.q = wk.q.data(); fa.p = wk.p.data();
        for(int c=0;c<2;c++) { fa.act[c] = act[c]; fa.alpha[c] = act[c] ? sig_new[c] / red[c] : 0.0; }
        vec( fa, red );
        VecFunctor fu; fu.op = VecFunctor::UPDATE_D; fu.d = wk.d.data(); fu.p = wk.p.data();
        for(int c=0;c<2;c++)
        {
          fu.act[c] = act[c];
          if( act[c] ) { fu.beta[c] = red[c] / sig_new[c]; sig_new[c] = red[c]; ++ iters[c]; }
        }
        // nothing to reduce: no host round trip nor MPI reduction
        fu.n = n; fu.local = wk.local.data(); fu.red = nullptr;
        update_active();
        if( act[0] || act[1] ) pec.flat( nblk , fu , "qeq_vector" );
      }
      for(int c=0;c<2;c++) if( iters[c] >= *maxiter ) lout << "qeq_reaxff: CG convergence failed after " << iters[c] << " iterations (" << ( c == 0 ? "s" : "t" ) << ")" << std::endl;
      const int it_s = iters[0], it_t = iters[1];
      *qeq_iterations = it_s + it_t;

      // charges (calculate_Q), history, ghosts
      double sums[4];
      VecFunctor fs; fs.op = VecFunctor::SUM_X; fs.x = wk.x.data();
      vec( fs, sums );
      const double u = sums[0] / sums[1];
      pec.flat( n , ChargeFunctor{ wk.local.data(), wk.x.data(), u, wk.charge.data() } , "qeq_charges" );
      pec.flat( n , HistoryShiftFunctor{ wk.local.data(), wk.tag.data(), wk.x.data(), wk.s_hist.data(), wk.t_hist.data(), wk.prev_key.data() } , "qeq_history" );
      wk.prev_n = n; wk.has_prev = true;
      to_ghosts( wk.charge, 1 );
      ScatterChargeFunctor<typename GridT::CellParticles> sc{ grid->kernel_cells( pec.gpu() ), poff, wk.charge.data() };
      pec.flat( grid->number_of_cells() , sc , "qeq_scatter" );

      if( *verbose )
      {
        double qs[4];
        VecFunctor fq; fq.op = VecFunctor::SUM_Q; fq.q = wk.charge.data();
        vec( fq, qs );
        lout << std::setprecision(10) << "qeq_reaxff: iterations s=" << it_s << " t=" << it_t << " total charge=" << qs[0] << std::endl;
      }
    }
  };

  template<class GridT> using QEqReaxFFTmpl = QEqReaxFF<GridT>;

  ONIKA_AUTORUN_INIT(qeq_reaxff)
  {
    OperatorNodeFactory::instance()->register_factory( "qeq_reaxff", make_grid_variant_operator<QEqReaxFFTmpl> );
  }
}

namespace onika
{
  namespace parallel
  {
    template<> struct BlockParallelForFunctorTraits< exaStamp::qeq::CoulombMatrixLanesFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::qeq::MatvecLanesFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::qeq::MatvecColumnLanesFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

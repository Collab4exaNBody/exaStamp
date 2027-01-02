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

// Descriptor parts on the GPU, as rows of a per-atom array, for the models that concatenate descriptors (hybrid) or feed them
// to further layers (DPA2 repinit / three-body):
//   RowsOp     : a DeepmdForceOp descriptor (se_e2_a, se_e2_r, se_e3, se_t_tebd) as a cell-pair pass, one block per atom:
//                forward_desc -> rows, or forward_desc again, dE/drow -> backward_desc, forces and virials into the grid
//   AttenPart  : a se_atten descriptor on the flat bonds (deepmd_atten_gpu.h kernels): rows, then from dE/drow forces and
//                virials into flat arrays (scattered by the caller)
//   hybrid_gpu_compute : the hybrid descriptor, its parts as above, the fitting network (DPA3's kernel), one scatter

#include "deepmd_force_op.h"
#include "deepmd_atten_op.h"
#include "deepmd_atten_gpu.h"
#include "deepmd_dpa3_gpu.h"

#include <exaStamp/mlip_utils/mlip_flat_bonds.h>

#include <memory>
#include <vector>

namespace exaStamp
{
  namespace desc_gpu
  {
    using onika::memory::CudaMMVector;

    inline DeepmdAttenView atten_view_of( const DeepmdContext& c )
    {
      DeepmdAttenView av;
      av.layers = c.attn_layers.data(); av.nlayers = c.attn_layers.size(); av.hidden = c.attn_hidden; av.tebd_dim = c.tebd_dim;
      av.scaling = c.attn_scaling; av.shift = c.attn_shift; av.normalize = c.attn_normalize; av.smooth = c.attn_smooth;
      av.dotr = c.attn_dotr; av.strip = c.strip; av.concat_output_tebd = c.concat_output_tebd;
      av.tebd = c.tebd.data(); av.strip_table = c.strip_table.data();
      return av;
    }

    // ------------------------------------------------------------------ DeepmdForceOp descriptor rows, cell-pair pass

    struct RowsOp
    {
      DeepmdForceOp op;
      const size_t* poff = nullptr;
      double* out = nullptr;            // forward: rows [n_nodes][stride], values off .. off + dim
      const double* in = nullptr;       // backward: dE/drow, same layout
      int stride = 0, off = 0, dim = 0, backward = 0;

      template <class ComputeBufferT, class CellParticlesT>
      ONIKA_HOST_DEVICE_FUNC inline void operator()(size_t n, ComputeBufferT &buf, double &en, double &fx, double &fy, double &fz, int type, CellParticlesT cells) const
      { FakeMat3d virial; ComputePairOptionalLocks<false> locks; FakeParticleLock lock_a; this->operator()(n, buf, en, fx, fy, fz, type, virial, cells, locks, lock_a); }
      template <class ComputeBufferT, class CellParticlesT>
      ONIKA_HOST_DEVICE_FUNC inline void operator()(size_t n, ComputeBufferT &buf, double &en, double &fx, double &fy, double &fz, int type, Mat3d &virial, CellParticlesT cells) const
      { ComputePairOptionalLocks<false> locks; FakeParticleLock lock_a; this->operator()(n, buf, en, fx, fy, fz, type, virial, cells, locks, lock_a); }
      template <class ComputeBufferT, class CellParticlesT, class GridCellLocksT, class ParticleLockT>
      ONIKA_HOST_DEVICE_FUNC inline void operator()(size_t n, ComputeBufferT &buf, double &en, double &fx, double &fy, double &fz, int type, CellParticlesT cells, GridCellLocksT locks, ParticleLockT &lock_a) const
      { FakeMat3d virial; this->operator()(n, buf, en, fx, fy, fz, type, virial, cells, locks, lock_a); }

      template <class ComputeBufferT, class CellParticlesT, class Mat3dT, class GridCellLocksT, class ParticleLockT>
      ONIKA_HOST_DEVICE_FUNC inline void operator()(size_t nn, ComputeBufferT &buf, double &, double &fx, double &fy, double &fz, int type, Mat3dT &virial, CellParticlesT cells, GridCellLocksT, ParticleLockT &) const
      {
        static constexpr bool compute_virial = std::is_same_v<Mat3dT, Mat3d>;
        const int tid = ONIKA_CU_THREAD_IDX;
        const int bs = ONIKA_CU_BLOCK_SIZE;
        auto& x = buf.ext;
        const size_t i = poff[buf.cell] + buf.part;
        op.forward_desc( nn, buf, type );
        if( !backward )
        {
          for(int c = tid; c < dim; c += bs) out[ i * stride + off + c ] = x.desc[c];
          return;
        }
        for(int c = tid; c < dim; c += bs) x.desc[c] = in[ i * stride + off + c ];
        ONIKA_CU_BLOCK_SYNC();
        op.template backward_desc<compute_virial>( buf, type, cells );
        if( tid == 0 )
        {
          atomic_add_contribution( fx, x.fi[0] );
          atomic_add_contribution( fy, x.fi[1] );
          atomic_add_contribution( fz, x.fi[2] );
          if constexpr ( compute_virial ) virial += Mat3d{ x.vir[0], x.vir[1], x.vir[2], x.vir[3], x.vir[4], x.vir[5], x.vir[6], x.vir[7], x.vir[8] };
        }
      }
    };

    // ------------------------------------------------------------------ row copies of the central atoms

    // dst[i][off + c] = src[i][c] for c < nin, the type embedding of the atom for nin <= c < dim
    struct RowsInFunctor
    {
      const int* central_atoms;
      const int* type;
      const double* src;
      int sstride;
      double* dst;
      int dstride, off, nin, dim;
      const double* tebd;
      int tdim;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const
      {
        const size_t q = x / dim;
        const int c = int( x % dim );
        const size_t i = size_t( central_atoms[q] );
        dst[ i * dstride + off + c ] = c < nin ? src[ i * sstride + c ] : tebd[ size_t( type[i] ) * tdim + ( c - nin ) ];
      }
    };

    // dst[i][c] = src[i][off + c], c < n
    struct RowsOutFunctor
    {
      const int* central_atoms;
      const double* src;
      int sstride, off;
      double* dst;
      int dstride, n;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t x ) const
      {
        const size_t q = x / n;
        const int c = int( x % n );
        const size_t i = size_t( central_atoms[q] );
        dst[ i * dstride + c ] = src[ i * sstride + off + c ];
      }
    };

    // ------------------------------------------------------------------ se_atten descriptor rows

    struct AttenPart
    {
      atten_gpu::AttenView v;
      atten_gpu::AttenBuffers B;
      atten_gpu::AttenPrepared P;
      int dim = 0;                       // ng m2, + the type embedding when concatenated to the output

      // false: a shape the kernels do not take (host path)
      bool view( const DeepmdContext& c, double conv )
      {
        if( !atten_gpu::make_view( c, DeepmdModelView( c, conv ), atten_view_of( c ), v ) ) return false;
        dim = v.nd + ( v.a.concat_output_tebd ? v.a.tebd_dim : 0 );
        return true;
      }

      template<class GridT, class LaunchT>
      void prepare( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain, const DeepmdContext& c,
                    double scratch_gb, const LaunchT& pec )
      {
        const std::vector<int> sp( c.species_type.begin(), c.species_type.end() );
        atten_gpu::atten_gpu_prepare( grid, chunk_neighbors, domain, c, v, sp, B, scratch_gb, 0, pec, P );
      }

      // rows D[i][off .. off + dim) of the central atoms
      template<class LaunchT>
      void forward_rows( double* D, int stride, int off, const LaunchT& pec )
      {
        for(size_t k = 0; k + 1 < P.cuts.size(); k++)
        {
          const size_t nq = atten_gpu::set_chunk( P, B, k );
          pec.block( nq, atten_gpu::ForwardFunctor{ v, P.g, P.sc, B.DESC.data() }, "atten_forward" );
        }
        pec.flat( size_t( P.n_central ) * dim, RowsInFunctor{ P.bv.central_atoms, P.bv.type, B.DESC.data(), v.nd, D, stride, off, v.nd, dim, v.a.tebd, v.a.tebd_dim },
                  "atten_rows" );
      }

      // from dE/dD[i][off .. off + nd): forces (eV / length) and virials of the part added into f [3 n_nodes], virial_atom [9 n_nodes]
      template<class LaunchT>
      void backward_rows( const double* dD, int stride, int off, double* f, double* virial_atom, const LaunchT& pec )
      {
        pec.flat( size_t( P.n_central ) * v.nd, RowsOutFunctor{ P.bv.central_atoms, dD, stride, off, B.DDESC.data(), v.nd, v.nd }, "atten_rows" );
        for(size_t k = 0; k + 1 < P.cuts.size(); k++)
        {
          const size_t nq = atten_gpu::set_chunk( P, B, k );
          pec.block( nq, atten_gpu::ForwardFunctor{ v, P.g, P.sc, B.DESC.data() }, "atten_forward" );
          pec.block( nq, atten_gpu::BackwardFunctor{ v, P.g, P.sc, B.DDESC.data(), f, virial_atom }, "atten_backward" );
        }
      }
    };

    // ------------------------------------------------------------------ hybrid descriptor

    struct HybridBuffers
    {
      std::vector< std::unique_ptr<AttenPart> > atten;   // per sub-descriptor, null for the DeepmdForceOp ones
      const DeepmdContext* built_for = nullptr;
      bool ok = false;
      mlip_utils::FlatBonds flat;                         // central atoms when there is no attention part
      CudaMMVector<double> D, dD, f, energy_atom, virial_atom, FX;
    };

    // false (nothing computed) when a part runs on the host only. pair_pass( const RowsOp& ) runs a cell-pair pass with the
    // neighbours of the hybrid cutoff
    template<class GridT, class PairPassT, class LaunchT>
    inline bool hybrid_gpu_compute( GridT& grid, const exanb::GridChunkNeighbors& chunk_neighbors, const exanb::Domain& domain,
                                    const DeepmdContext& c, HybridBuffers& B, double scratch_gb, const PairPassT& pair_pass, const LaunchT& pec )
    {
      using namespace exanb;
      static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;
      static constexpr double conv_energy = EXASTAMP_CONST_QUANTITY( 1. * eV );
      const int ns = int( c.subs.size() );
      if( B.built_for != &c )
      {
        B.built_for = &c;
        B.ok = true;
        B.atten.clear();
        B.atten.resize( ns );
        for(int k = 0; k < ns; k++)
        {
          const DeepmdContext& s = *c.subs[k];
          if( s.descriptor != DP_SE_ATTEN ) continue;
          B.atten[k] = std::make_unique<AttenPart>();
          if( !B.atten[k]->view( s, conv_energy ) || B.atten[k]->dim != s.dim
              || std::vector<int>( s.species_type.begin(), s.species_type.end() ) != std::vector<int>( c.species_type.begin(), c.species_type.end() ) )
            B.ok = false;
        }
      }
      if( !B.ok ) return false;

      const size_t n_nodes = grid.number_of_particles();
      const size_t* poff = grid.cell_particle_offset_data();
      int nd = 0;
      for(int k = 0; k < ns; k++) nd += c.subs[k]->dim;

      // central atoms, model types: the bonds of the first attention part, or a gather
      for(int k = 0; k < ns; k++) if( B.atten[k] ) B.atten[k]->prepare( grid, chunk_neighbors, domain, *c.subs[k], scratch_gb, pec );
      mlip_utils::BondsView bv;
      {
        int k0 = -1;
        for(int k = 0; k < ns && k0 < 0; k++) if( B.atten[k] ) k0 = k;
        if( k0 >= 0 ) bv = B.atten[k0]->P.bv;
        else
        {
          mlip_utils::OutputsView out;
          const std::vector<int> sp( c.species_type.begin(), c.species_type.end() );
          mlip_utils::gather_bonds_gpu( grid, chunk_neighbors, domain, sp, c.ntypes, c.rcut, false, B.flat, bv, out, pec );
        }
      }
      const int n_central = bv.n_central;

      atten_gpu::grow( B.D, n_nodes * nd + 1 ); atten_gpu::grow( B.dD, n_nodes * nd + 1 );
      atten_gpu::grow( B.f, 3 * n_nodes + 1 ); atten_gpu::grow( B.energy_atom, n_nodes + 1 ); atten_gpu::grow( B.virial_atom, 9 * n_nodes + 1 );
      pec.flat( 3 * n_nodes, dpa3_gpu::ZeroFunctor{ B.f.data() }, "hybrid_zero" );
      pec.flat( 9 * n_nodes, dpa3_gpu::ZeroFunctor{ B.virial_atom.data() }, "hybrid_zero" );
      pec.flat( n_nodes, dpa3_gpu::ZeroFunctor{ B.energy_atom.data() }, "hybrid_zero" );

      // ---- forward parts, concatenated descriptor
      {
        int off = 0;
        for(int k = 0; k < ns; k++)
        {
          const DeepmdContext& s = *c.subs[k];
          if( B.atten[k] ) B.atten[k]->forward_rows( B.D.data(), nd, off, pec );
          else pair_pass( RowsOp{ DeepmdForceOp{ DeepmdModelView( s, conv_energy ) }, poff, B.D.data(), nullptr, nd, off, s.dim, 0 } );
          off += s.dim;
        }
      }

      // ---- fitting network: energies, dE/ddescriptor; chunks of atoms within scratch_gb
      {
        const DeepmdModelView top( c, conv_energy );
        int wmax = 1, nlmax = 1;
        const int nfit = top.fitting_mixed_types ? 1 : c.ntypes;
        for(int t = 0; t < nfit; t++)
        {
          const DPNet& net = c.fitting[t];
          nlmax = std::max( nlmax, net.nlayers );
          for(int l = 0; l < net.nlayers; l++) wmax = std::max( wmax, c.layers[ net.first_layer + l ].nout );
        }
        const int gw = std::max( wmax, nd );
        const int kx = gw + 2 * nlmax * wmax + 3 * gw;
        const size_t per = std::max( size_t(1), size_t( scratch_gb * 1e9 / 8.0 ) / size_t(kx) );
        atten_gpu::grow( B.FX, std::min( per, size_t( std::max( n_central, 1 ) ) ) * kx + 1 );
        for(size_t q0 = 0; q0 < size_t(n_central); q0 += per)
        {
          const size_t nq = std::min( per, size_t(n_central) - q0 );
          pec.block( nq, dpa3_gpu::FitFunctor{ top, nd, 0, 0, nullptr, bv.central_atoms + q0, bv.type, B.D.data(), B.dD.data(), B.energy_atom.data(),
                                               B.FX.data(), kx, wmax, gw }, "hybrid_fit" );
        }
      }

      // ---- backward parts
      {
        int off = 0;
        for(int k = 0; k < ns; k++)
        {
          const DeepmdContext& s = *c.subs[k];
          if( B.atten[k] ) B.atten[k]->backward_rows( B.dD.data(), nd, off, B.f.data(), B.virial_atom.data(), pec );
          else pair_pass( RowsOp{ DeepmdForceOp{ DeepmdModelView( s, conv_energy ) }, poff, nullptr, B.dD.data(), nd, off, s.dim, 1 } );
          off += s.dim;
        }
      }
      pec.flat( grid.number_of_cells(), dpa3_gpu::ScatterFunctor<typename GridT::CellParticles, has_virial_field>{ grid.kernel_cells( pec.gpu() ), poff, B.f.data(),
                B.energy_atom.data(), B.virial_atom.data(), conv_energy }, "hybrid_scatter" );
      return true;
    }
  }
}

namespace exanb
{
  template <> struct ComputePairTraits<exaStamp::desc_gpu::RowsOp>
  {
    static inline constexpr bool ComputeBufferCompatible = true;
    static inline constexpr bool BufferLessCompatible = false;
    static inline constexpr bool BlockSharedComputeBuffer = true;
    static inline constexpr bool CudaCompatible = true;
    static inline constexpr bool HasParticleContextStart = false;
    static inline constexpr bool HasParticleContextStop = false;
    static inline constexpr bool HasParticleContext = false;
    static inline constexpr bool RequiresNbhOptionalData = true;
    static inline constexpr bool ComputeEmptyNeighborhood = true;
  };
}

namespace onika
{
  namespace parallel
  {
    template<> struct ParallelForFunctorTraits< exaStamp::desc_gpu::RowsInFunctor > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::desc_gpu::RowsOutFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

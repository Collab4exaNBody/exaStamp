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

#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exanb/mpi/flat_buffer_ghosts.h>
#include <exaStamp/mlip_mace/mace_driver.h>
#include <exaStamp/mlip_mace/mace_spline_build.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include <exaStamp/mlip_utils/mlip_onika_launch.h>

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>

#include <omp.h>
#include <sstream>
#include <unistd.h>
#include <algorithm>

#include "mace_config.h"

namespace exaStamp
{
  using namespace exanb;

  template <class GridT, class = AssertGridHasFields<GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type>>
  class MaceForce : public OperatorNode
  {
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors   , INPUT        , exanb::GridChunkNeighbors{} , DocString{"neighbor list (full, not symmetric)"} );
    ADD_SLOT( GridT                     , grid              , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain            , INPUT        , REQUIRED );
    ADD_SLOT( MaceContext               , mace_ctx          , INPUT_OUTPUT , REQUIRED , DocString{"model built by mace_init"} );
    ADD_SLOT( MPI_Comm                  , mpi               , INPUT        , MPI_COMM_WORLD );
    ADD_SLOT( GhostCommunicationScheme  , ghost_comm_scheme , INPUT        , OPTIONAL , DocString{"ghost scheme of the last ghost update: node features exchanged between interaction layers"} );
    ADD_SLOT( std::string               , device_path       , INPUT        , std::string("auto") , DocString{"auto: onika kernels when a GPU is available, host code otherwise; on: onika kernels always (on the CPU without a GPU, for testing); off: host code"} );
    ADD_SLOT( double                    , radial_scratch_gb , INPUT        , 0.5 , DocString{"GPU path: scratch of the radial MLP tiles (GB), launched by chunks within it"} );
    ADD_SLOT( std::string               , radial            , INPUT        , std::string("exact") , DocString{"radial functions: exact (the radial MLPs) or spline (cubic Hermite tables built at the first call, within spline_tol)"} );
    ADD_SLOT( double                    , spline_tol        , INPUT        , 1.0e-7 , DocString{"radial: spline. Largest error of the tables (value, and derivative times 0.1 Angstrom) relative to each column's largest magnitude"} );
    ADD_SLOT( double                    , spline_rmin       , INPUT        , 0.4 , DocString{"radial: spline. Below this distance (Angstrom) the table accuracy is not enforced"} );
    ADD_SLOT( double                    , spline_memory_mb  , INPUT        , 2048.0 , DocString{"radial: spline. Largest size of the tables (MB per MPI process); exact radial functions beyond"} );
    ADD_SLOT( double                    , edge_memory_gb    , INPUT        , -1.0 , DocString{"radial values of all bonds above this size (GB, per MPI process): recomputed by bond chunks of this size for each conv instead of stored (less memory, one more radial forward pass). Negative: 40% of the GPU memory (device path) or of the node memory shared by the processes of the node (host path)"} );

    static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(

MACE machine-learning potential (models of mace_init, TurboMACE .tmace format) forces, energies and virial, evaluated
natively: no mace-torch, libtorch or TurboMACE library at run time. Message passing: the node features of each
interaction layer after the first are copied from their owners to the ghosts with the ghost communication scheme of
the last ghost update, and their gradients summed back, so the ghost layer only needs the model cutoff. Central atoms
and their ghost neighbours are gathered into flat arrays, forces are computed on every atom, ghosts included, so
forces and energies must be zeroed in the ghost layer before and ghost contributions folded back afterwards:

init_parameters:
  - species
  - mace_init:
      parameters: { file: "mace-mp-0-small.tmace" }

compute_force_prolog:
  - zero_force_energy: { ghost: true }
compute_force_epilog:
  - update_force_energy_from_ghost
  - force_to_accel

compute_force:
  - mace_force

Per-atom energy: the site energy of the model (E0 of the element included). Per-atom virial: the whole virial of each
bond on its receiving (central) atom.

GPU: with a GPU (device_path: auto) every op runs as onika kernels (CUDA or HIP) on unified memory, the ghost exchanges
of node features going through the host between kernels; results match the host code to rounding. Models with edge_mlp
ops (attention blocks) or harmonics beyond l = 4 run on the host. Memory: the radial weights of every bond and their
gradients are stored, in place (8 bytes x radial width per bond, e.g. 14 kB per bond for MACE-MP-0 medium; twice that
on the host path). Above edge_memory_gb, they are recomputed by bond chunks of that size for each consumer (conv,
edge_sum) in the forward and backward passes instead: memory bounded, one more radial forward pass. The default
(edge_memory_gb: -1) takes 40% of the GPU memory, or on the host 40% of the node memory divided by the number of MPI
processes on the node.

Radial functions: exact by default. radial: spline replaces the radial MLPs by cubic Hermite tables in r (one per
element pair when the radial functions depend on it), built at the first call from the exact functions with adaptive
knots until the error is within spline_tol (relative to each column's largest value; 1e-7: forces within about 1e-7
relative of the exact ones). Faster on GPUs (about 3x per step for MACE-MP-0 medium on a laptop GPU), little on CPUs
(about 1.2x). The tables take spline_memory_mb at most (e.g. about 420 MB for MACE-MP-0 medium), exact radial functions
beyond; every MPI process holds its own copy, so on CPU nodes run with few processes and many threads each.

)EOF";
    }

    inline void execute() override final
    {
      MaceContext& ctx = *mace_ctx;
      if( ctx.program == nullptr ) fatal_error() << "mace_force: no model, mace_init must run first" << std::endl;
      if( grid->number_of_cells() == 0 ) return;
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );
      const mlip_mace::MaceProgram& P = *ctx.program;
      const int nth = omp_get_max_threads();

      // device path: onika kernels (GPU, or OpenMP when forced without one)
      if( ctx.gpu_unsupported.empty() && ctx.gpu.built_for == nullptr && !ctx.gpu_logged ) ctx.gpu_unsupported = mace_gpu::mace_gpu_unsupported( P );
      const mlip_utils::OnikaLauncher<MaceForce> L{ this };
      bool use_dev = false;
      if( *device_path == "on" ) use_dev = true;
      else if( *device_path == "auto" ) use_dev = L.gpu();
      else if( *device_path != "off" ) fatal_error() << "mace_force: device_path must be auto, on or off" << std::endl;
      if( use_dev && !ctx.gpu_unsupported.empty() )
      {
        if( !ctx.gpu_logged ) lout << "mace_force: host path, the device path does not support this model (" << ctx.gpu_unsupported << ")" << std::endl;
        use_dev = false;
      }
      if( !ctx.gpu_logged ) lout << "mace_force: " << ( use_dev ? "device path (onika kernels)" : "host path" ) << std::endl;
      ctx.gpu_logged = true;

      // radial tables
      if( *radial != "exact" && *radial != "spline" ) fatal_error() << "mace_force: radial must be exact or spline" << std::endl;
      if( *radial == "spline" && !( *spline_tol > 0.0 ) ) fatal_error() << "mace_force: spline_tol must be positive" << std::endl;
      {
        std::ostringstream key;
        key << *radial << ' ' << *spline_tol << ' ' << *spline_rmin << ' ' << *spline_memory_mb;
        for(int t : ctx.type_map) key << ' ' << t;
        if( key.str() != ctx.spline_key )
        {
          ctx.spline_key = key.str();
          ctx.spline.reset();
          if( *radial == "spline" )
          {
            std::vector<int> present;
            for(int t : ctx.type_map) if( t >= 0 && std::find( present.begin(), present.end(), t ) == present.end() ) present.push_back( t );
            std::sort( present.begin(), present.end() );
            auto sp = std::make_shared<mlip_mace::MaceSpline>();
            const double t0 = omp_get_wtime();
            const std::string err = mlip_mace::mace_build_splines( P, present, *spline_tol, *spline_rmin, size_t( *spline_memory_mb * 1e6 ), *sp );
            if( !err.empty() ) lout << "mace_force: exact radial functions, the spline tables were not built: " << err << " (spline_memory_mb)" << std::endl;
            else
            {
              size_t nint = 0; int ntab = 0; double e = 0.0;
              for(const auto& T : sp->tables) { nint += T.n_int; ntab += T.ntab; e = std::max( e, T.err ); }
              lout << "mace_force: spline radial functions, " << ntab << " table(s), " << nint << " intervals, " << sp->bytes() / 1e6
                   << " MB, sampled error " << e << " (tol " << *spline_tol << "), built in " << omp_get_wtime() - t0 << " s" << std::endl;
              ctx.spline = sp;
            }
          }
        }
      }
      ctx.work.spline = ctx.spline.get();
      ctx.gpu.spline = ctx.spline.get();

      // memory budget of the radial values (bond chunks above it)
      if( ctx.edge_budget_gb < 0.0 || ctx.edge_budget_dev != int(use_dev) || ctx.edge_budget_set != *edge_memory_gb )
      {
        double gb = *edge_memory_gb;
        if( gb < 0.0 )
        {
          double mem = 0.0;
          if( use_dev && global_cuda_ctx() != nullptr && !global_cuda_ctx()->m_devices.empty() )
            mem = double( global_cuda_ctx()->m_devices[0].m_deviceProp.totalGlobalMem );
          else
          {
            MPI_Comm node;
            int nloc = 1;
            MPI_Comm_split_type( *mpi, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node );
            MPI_Comm_size( node, &nloc );
            MPI_Comm_free( &node );
            mem = double( sysconf( _SC_PHYS_PAGES ) ) * double( sysconf( _SC_PAGE_SIZE ) ) / std::max( nloc, 1 );
          }
          gb = mem > 0.0 ? 0.4 * mem / 1e9 : 8.0;
        }
        ctx.edge_budget_gb = gb; ctx.edge_budget_dev = int(use_dev); ctx.edge_budget_set = *edge_memory_gb;
        ldbg << "mace_force: radial values budget " << gb << " GB" << std::endl;
      }
      ctx.gpu.edge_memory_gb = ctx.edge_budget_gb;
      ctx.work.edge_memory_gb = ctx.edge_budget_gb;

      mlip_utils::BondsView bv;
      mlip_utils::OutputsView out;
      if( use_dev ) mlip_utils::gather_bonds_gpu( *grid, *chunk_neighbors, *domain, ctx.type_map, P.n_el(), P.r_max, has_virial_field, ctx.flat, bv, out, L );
      else mlip_utils::gather_bonds( *grid, *chunk_neighbors, *domain, ctx.type_map, P.r_max, has_virial_field, ctx.flat, bv, out, nth );

      const size_t* poff = grid->cell_particle_offset_data();
      const GhostCommunicationScheme* scheme = ghost_comm_scheme.has_value() ? ghost_comm_scheme.get_pointer() : nullptr;
      MPI_Comm comm = *mpi;
      int tag = 0;
      mlip_mace::MaceExchange exchange = [&](double* buf, size_t row, bool to_ghost)
      {
        if( scheme == nullptr ) fatal_error() << "mace_force: no ghost communication scheme (a ghost update must run before mace_force)" << std::endl;
        GhostFlatBuffer fb;
        fb.m_data = buf; fb.m_row_size = row; fb.m_row_stride = row; fb.m_nrows = size_t( bv.n_nodes ); fb.m_type = GhostFlatBuffer::ValueType::Double;
        const int t = 360 + ( tag++ % 64 );
        if( to_ghost ) flat_buffer_ghost_exchange<true>( comm, *scheme, poff, fb, t );
        else flat_buffer_ghost_exchange<false>( comm, *scheme, poff, fb, t );
      };

      if( use_dev )
      {
        ctx.gpu.radial_scratch_gb = *radial_scratch_gb;
        mace_gpu::mace_compute_gpu( P, bv, out, exchange, ctx.gpu, L );
        if( ctx.gpu.last_chunks > 1 && !ctx.chunk_logged ) { lout << "mace_force: radial values recomputed by " << ctx.gpu.last_chunks << " bond chunks (edge_memory_gb " << ctx.edge_budget_gb << ")" << std::endl; ctx.chunk_logged = true; }
        mlip_utils::scatter_outputs_gpu( *grid, ctx.flat, has_virial_field, L );
        return;
      }

      mlip_mace::MaceGraph G;
      G.n_nodes = bv.n_nodes; G.type = bv.type; G.n_central = bv.n_central; G.central_atoms = bv.central_atoms; G.offset = bv.offset; G.nbh = bv.j; G.rij = bv.rij;
      mlip_mace::MaceOutputs mo;
      mo.f = out.f; mo.energy_atom = out.energy_atom; mo.virial_atom = out.virial_atom;
      mlip_mace::mace_compute( P, G, mo, exchange, ctx.work, true );
      if( ctx.work.last_chunks > 1 && !ctx.chunk_logged ) { lout << "mace_force: radial values recomputed by " << ctx.work.last_chunks << " bond chunks (edge_memory_gb " << ctx.edge_budget_gb << ")" << std::endl; ctx.chunk_logged = true; }

      mlip_utils::scatter_outputs( *grid, ctx.flat, nth );
    }
  };

  template<class GridT> using MaceForceTmpl = MaceForce<GridT>;

  ONIKA_AUTORUN_INIT(mace_force)
  {
    OperatorNodeFactory::instance()->register_factory( "mace_force", make_grid_variant_operator<MaceForceTmpl> );
  }

}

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

// nmf_project: instantaneous pseudo-species concentrations, by projection of the current bond-graph frame on a fixed
// NMF basis (nmf_basis_<k>comp.dat of nmf_concentrations, from a reference run). A single frame cannot define NMF
// components (rank 1), but with fixed components H the frame histogram x gives the amounts w >= 0 minimising
// |H^T w - x| (non-negative least squares), C = w / sum(w).
//  - global: C_i(t) of the whole system, appended to `filename` (rank 0);
//  - per_cell: C_i(x,t) per grid cell, from the histogram of the atoms of the cells within `radius` cells (ghost
//    cells exchanged), written in grid_cell_values fields <field>_C (k comps) and <field>_natoms (1 comp), for
//    write_grid_vtk. Cells with fewer than min_atoms counted atoms get C = 0.
// Run after reaxff_bond_graph in the same analysis block.

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/grid_cell_particles/grid_cell_values.h>
#include <exanb/mpi/update_ghosts.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>

#include <exaStamp/reactive/reactive_launch.h>
#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_bond_graph.h>
#include <exaStamp/reactive/nmf.h>

#include <mpi.h>
#include <cstdio>
#include <set>
#include <string>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  namespace nmf
  {
    struct NMFProjectState
    {
      std::string basis_file;
      int k = 0, nrows = 0;
      std::vector<double> G;                          // k x k Gram matrix of the basis rows
      reactive::DeviceArray<double> B;                // k x nrows
      reactive::DeviceArray<double> Gd;               // k x k
      GridCellValues hist;                            // per-cell environment histograms (private, not written)
      onika::memory::CudaMMVector<uint32_t> cell_of;
    };

    // one thread per flat atom: histogram of the cell of each counted atom
    struct CellHistFunctor
    {
      const int* env_row = nullptr; const uint32_t* cell_of = nullptr;
      double* hist = nullptr; size_t stride = 0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        const int r = env_row[i];
        if( r >= 0 ) ONIKA_CU_ATOMIC_ADD( hist[ size_t( cell_of[i] ) * stride + size_t(r) ] , 1.0 );
      }
    };

    // one thread per cell: neighbourhood sum, NNLS on the basis, concentrations
    struct CellProjectFunctor
    {
      const double* hist = nullptr; size_t hstride = 0;
      const double* B = nullptr; const double* G = nullptr; int k = 0; int nrows = 0;
      IJK dims; int gl = 0; int radius = 1; double min_atoms = 1.0;
      double* out = nullptr; size_t ostride = 0; size_t c_off = 0; size_t n_off = 0;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t cell ) const
      {
        const IJK loc = grid_index_to_ijk( dims, ssize_t(cell) );
        double* o = out + cell * ostride;
        const bool inner = loc.i >= gl && loc.j >= gl && loc.k >= gl && loc.i < dims.i - gl && loc.j < dims.j - gl && loc.k < dims.k - gl;
        if( !inner ) { for(int c=0;c<k;c++) o[c_off+c] = 0.0; o[n_off] = 0.0; return; }
        double cvec[kMaxComp]; double w[kMaxComp];
        for(int c=0;c<k;c++) cvec[c] = 0.0;
        double natoms = 0.0;
        for(int dk=-radius;dk<=radius;dk++) for(int dj=-radius;dj<=radius;dj++) for(int di=-radius;di<=radius;di++)
        {
          const IJK nl = { loc.i+di, loc.j+dj, loc.k+dk };
          const double* h = hist + size_t( grid_ijk_to_index( dims, nl ) ) * hstride;
          for(int r=0;r<nrows;r++)
          {
            const double x = h[r];
            if( x == 0.0 ) continue;
            natoms += x;
            for(int c=0;c<k;c++) cvec[c] += B[ c*nrows + r ] * x;
          }
        }
        o[n_off] = natoms;
        if( natoms < min_atoms || natoms <= 0.0 ) { for(int c=0;c<k;c++) o[c_off+c] = 0.0; return; }
        nnls( G, cvec, k, w );
        double s = 0.0;
        for(int c=0;c<k;c++) s += w[c];
        for(int c=0;c<k;c++) o[c_off+c] = ( s > 0.0 ) ? w[c] / s : 0.0;
      }
    };
  }

  template<class GridT>
  class NMFProject : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                , mpi              , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                   , grid             , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( Domain                  , domain           , INPUT , REQUIRED );
    ADD_SLOT( long                    , timestep         , INPUT , 0 );
    ADD_SLOT( reactive::BondGraphData , bond_graph       , INPUT , REQUIRED , DocString{"current frame of reaxff_bond_graph"} );
    ADD_SLOT( std::string             , basis_file       , INPUT , REQUIRED , DocString{"nmf_basis_<k>comp.dat of nmf_concentrations"} );
    ADD_SLOT( std::string             , filename         , INPUT , std::string("concentrations_insitu.dat") , DocString{"global C_i(t), appended (empty: none)"} );
    ADD_SLOT( bool                    , per_cell         , INPUT , false , DocString{"per grid cell concentrations into grid_cell_values"} );
    ADD_SLOT( long                    , radius           , INPUT , 1 , DocString{"cells summed around each cell (<= ghost layers): 1 -> 3x3x3 cells"} );
    ADD_SLOT( double                  , min_atoms        , INPUT , 10.0 , DocString{"cells with fewer counted atoms in their neighbourhood get C = 0"} );
    ADD_SLOT( std::string             , field            , INPUT , std::string("nmf") , DocString{"cell fields <field>_C and <field>_natoms"} );
    ADD_SLOT( GridCellValues          , grid_cell_values , INPUT_OUTPUT , OPTIONAL );
    ADD_SLOT( nmf::NMFProjectState    , nmf_project_state, PRIVATE );

    using generic_real_accessor_t = std::remove_cv_t< std::remove_reference_t< decltype( std::declval<GridT>().field_accessor( field::generic_real{""} ) ) > >;
    using generic_vec3_accessor_t = std::remove_cv_t< std::remove_reference_t< decltype( std::declval<GridT>().field_accessor( field::generic_vec3{""} ) ) > >;
    using generic_mat3_accessor_t = std::remove_cv_t< std::remove_reference_t< decltype( std::declval<GridT>().field_accessor( field::generic_mat3{""} ) ) > >;
    using UpdateGhostsScratch = UpdateGhostsUtils::UpdateGhostsScratchWithOptionalFields<generic_real_accessor_t,generic_vec3_accessor_t,generic_mat3_accessor_t>;
    ADD_SLOT( GhostCommunicationScheme , ghost_comm_scheme   , INPUT_OUTPUT , OPTIONAL );
    ADD_SLOT( UpdateGhostConfig        , update_ghost_config , INPUT , UpdateGhostConfig{} );
    ADD_SLOT( UpdateGhostsScratch      , ghost_comm_buffers  , PRIVATE );

    // ghost cells of the histogram (cell values only, as the ghost_update_* operators with an empty field set)
    inline void update_hist_ghosts( GridCellValues& cv )
    {
      using onika::cuda::make_input_array_span;
      constexpr std::integral_constant<size_t,1> embedded_copy_size = {};
      using GridCellValueType = typename GridCellValues::GridCellValueType;
      using CellParticlesUpdateData = typename UpdateGhostsUtils::GhostCellParticlesUpdateData;
      using CellsAccessorT = std::remove_cv_t< std::remove_reference_t< decltype( grid->cells_accessor() ) > >;
      auto upd_config = *update_ghost_config;
      if( upd_config.gpu_buffer_pack && upd_config.alloc_on_device == nullptr )
      {
        if( global_cuda_ctx()!=nullptr && global_cuda_ctx()->has_devices() && global_cuda_ctx()->global_gpu_enable() )
          upd_config.alloc_on_device = & ( global_cuda_ctx()->m_devices[0] );
        else { upd_config.gpu_buffer_pack = false; upd_config.alloc_on_device = nullptr; }
      }
      auto & opt_real = ghost_comm_buffers->m_opt_real_fields; opt_real.clear();
      auto & opt_vec3 = ghost_comm_buffers->m_opt_vec3_fields; opt_vec3.clear();
      auto & opt_mat3 = ghost_comm_buffers->m_opt_mat3_fields; opt_mat3.clear();
      auto update_fields = onika::make_flat_tuple( make_input_array_span(opt_real,embedded_copy_size)
                                                 , make_input_array_span(opt_vec3,embedded_copy_size)
                                                 , make_input_array_span(opt_mat3,embedded_copy_size) );
      using FieldAccTupleT = std::remove_cv_t< std::remove_reference_t< decltype( update_fields ) > >;
      using PackGhostFunctor = UpdateGhostsUtils::GhostSendPackFunctor<CellsAccessorT,GridCellValueType,CellParticlesUpdateData,FieldAccTupleT>;
      using UnpackGhostFunctor = UpdateGhostsUtils::GhostReceiveUnpackFunctor<CellsAccessorT,GridCellValueType,CellParticlesUpdateData,false,FieldAccTupleT>;
      using UpdateGhostsCommManager = UpdateGhostsUtils::UpdateGhostsCommManager<PackGhostFunctor,UnpackGhostFunctor>;
      auto pecfunc = [self=this](auto ... args) { return self->parallel_execution_context(args ...); };
      auto peqfunc = [self=this]() -> onika::parallel::ParallelExecutionQueue& { return self->parallel_execution_queue(); };
      if( ghost_comm_buffers->m_comm_resources == nullptr ) ghost_comm_buffers->m_comm_resources = std::make_shared<UpdateGhostsCommManager>();
      UpdateGhostsCommManager * ghost_scratch = static_cast<UpdateGhostsCommManager*>( ghost_comm_buffers->m_comm_resources.get() );
      grid_update_ghosts( ldbg, *mpi, *ghost_comm_scheme, grid.get_pointer(), *domain, &cv,
                          * ghost_scratch, pecfunc, peqfunc, update_fields, upd_config, std::integral_constant<bool,false>{} );
    }

  public:
    inline bool is_sink() const override final { return true; }

    inline void execute() override final
    {
      int rank = 0; MPI_Comm_rank( *mpi, &rank );
      const reactive::BondGraphData& g = *bond_graph;
      nmf::NMFProjectState& st = *nmf_project_state;
      const reactive::OnikaLauncher<NMFProject> pec{ this };
      const bool gpu = pec.gpu();

      // basis
      if( st.basis_file != *basis_file )
      {
        std::vector<std::string> labels;
        nmf::Matrix basis;
        if( ! nmf::read_basis_file( *basis_file, labels, basis ) ) fatal_error() << "nmf_project: cannot read " << *basis_file << std::endl;
        if( labels != g.labels ) fatal_error() << "nmf_project: environments of " << *basis_file << " differ from those of reaxff_bond_graph (species order, max_bonds)" << std::endl;
        if( basis.rows < 1 || basis.rows > size_t( nmf::kMaxComp ) ) fatal_error() << "nmf_project: 1.." << nmf::kMaxComp << " components" << std::endl;
        st.basis_file = *basis_file; st.k = int( basis.rows ); st.nrows = int( basis.cols );
        const int k = st.k, nr = st.nrows;
        st.G.assign( size_t(k*k), 0.0 );
        for(int a=0;a<k;a++) for(int b=0;b<k;b++) { double s = 0.0; for(int r=0;r<nr;r++) s += basis(a,r) * basis(b,r); st.G[a*k+b] = s; }
        st.B.resize( size_t(k*nr), gpu ); for(size_t i=0;i<size_t(k*nr);i++) st.B.host()[i] = basis.a[i]; st.B.to_device( size_t(k*nr) );
        st.Gd.resize( size_t(k*k), gpu ); for(size_t i=0;i<size_t(k*k);i++) st.Gd.host()[i] = st.G[i]; st.Gd.to_device( size_t(k*k) );
      }
      const int k = st.k, nr = st.nrows;

      // global
      if( rank == 0 && ! filename->empty() && ! g.frames.empty() )
      {
        const std::vector<double>& x = g.frames.back();
        double cvec[nmf::kMaxComp] = {}, w[nmf::kMaxComp] = {};
        for(int c=0;c<k;c++) { double s = 0.0; for(int r=0;r<nr;r++) s += st.B.host()[c*nr+r] * x[r]; cvec[c] = s; }
        nmf::nnls( st.G.data(), cvec, k, w );
        double s = 0.0; for(int c=0;c<k;c++) s += w[c];
        static std::set<std::string> opened;     // one instance per place in the simulation graph, one file
        const bool first = opened.insert( *filename ).second;
        FILE* fp = std::fopen( filename->c_str(), first ? "w" : "a" );
        if( fp == nullptr ) fatal_error() << "nmf_project: cannot open " << *filename << std::endl;
        if( first ) { std::fprintf( fp, "# step t[ps]" ); for(int c=0;c<k;c++) std::fprintf( fp, " C%d", c+1 ); std::fprintf( fp, "  (basis %s)\n", basis_file->c_str() ); }
        std::fprintf( fp, "%ld %.6f", *timestep, g.times.back() );
        for(int c=0;c<k;c++) std::fprintf( fp, " %.6f", s > 0.0 ? w[c] / s : 0.0 );
        std::fprintf( fp, "\n" );
        std::fclose( fp );
      }

      if( ! *per_cell ) return;
      const size_t n = grid->number_of_particles();
      if( g.timestep != *timestep || g.n_atoms != n ) fatal_error() << "nmf_project: no reaxff_bond_graph frame for time step " << *timestep << std::endl;
      if( ! grid_cell_values.has_value() ) fatal_error() << "nmf_project: per_cell needs grid_cell_values (resize_grid_cell_values before)" << std::endl;
      if( *radius < 0 || *radius > ssize_t( grid->ghost_layers() ) ) fatal_error() << "nmf_project: radius must be in 0.." << grid->ghost_layers() << " (ghost layers)" << std::endl;
      if( *radius > 0 && ! ghost_comm_scheme.has_value() ) fatal_error() << "nmf_project: radius > 0 needs ghost_comm_scheme" << std::endl;

      // per-cell histograms of the owned atoms, ghost cells exchanged
      GridCellValues& hc = st.hist;
      hc.set_ghost_layers( grid->ghost_layers() );
      hc.set_grid_offset( grid->offset() );
      if( ! hc.has_field("env") ) hc.add_field( "env", 1, size_t(nr) );
      hc.set_grid_dims( grid->dimension() );
      const size_t ncells = grid->number_of_cells();
      double* hd = hc.data().data();
      for(size_t i=0;i<ncells*hc.components();i++) hd[i] = 0.0;
      reactive::build_atom_cell_map( *grid, st.cell_of, pec );
      pec.flat( n, nmf::CellHistFunctor{ g.env_row.data(), st.cell_of.data(), hd, hc.components() }, "nmf_cell_hist" );
      if( gpu ) { ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() ); }
      if( *radius > 0 ) update_hist_ghosts( hc );

      // output fields
      GridCellValues& cv = *grid_cell_values;
      const std::string fc = *field + "_C", fn = *field + "_natoms";
      if( ! cv.has_field(fc) ) cv.add_field( fc, 1, size_t(k) );
      if( ! cv.has_field(fn) ) cv.add_field( fn, 1, 1 );
      if( cv.field(fc).m_components != size_t(k) ) fatal_error() << "nmf_project: field " << fc << " has another number of components" << std::endl;
      if( cv.number_of_cells() != ncells ) fatal_error() << "nmf_project: grid_cell_values not sized for the grid (resize_grid_cell_values)" << std::endl;
      nmf::CellProjectFunctor f;
      f.hist = hd; f.hstride = hc.components(); f.B = st.B.data(); f.G = st.Gd.data(); f.k = k; f.nrows = nr;
      f.dims = grid->dimension(); f.gl = int( grid->ghost_layers() ); f.radius = int( *radius ); f.min_atoms = *min_atoms;
      f.out = cv.data().data(); f.ostride = cv.components(); f.c_off = cv.field(fc).m_offset; f.n_off = cv.field(fn).m_offset;
      pec.flat( ncells, f, "nmf_cell_project" );
      if( gpu ) { ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() ); }
    }
  };

  template<class GridT> using NMFProjectTmpl = NMFProject<GridT>;

  ONIKA_AUTORUN_INIT(nmf_project)
  {
    OperatorNodeFactory::instance()->register_factory( "nmf_project", make_grid_variant_operator<NMFProjectTmpl> );
  }
}

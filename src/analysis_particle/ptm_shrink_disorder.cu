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

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/math/basic_types.h>
#include <onika/memory/allocator.h>

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/compute/compute_cell_particle_pairs.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exanb/mpi/ghosts_comm_scheme.h>
#include <exanb/mpi/flat_buffer_ghosts.h>
#include <exaStamp/analysis_particle/bounded_pair_buffer.h>
#include <exaStamp/analysis_particle/stats_file.h>

#include <ptm_constants.h>

#include <mpi.h>
#include <vector>
#include <algorithm>
#include <sstream>
#include <string>

// After compute_ptm: an unmatched atom takes the structure type shared by a majority of its neighbors
// within rcut, repeated n_iterations times. Keeps strained lattice around defects crystalline.
namespace exaStamp
{
  using namespace exanb;

  struct PTMShrinkDisorderFunctor
  {
    const size_t * const __restrict__ m_cell_particle_offset = nullptr;
    const double * const __restrict__ m_struct_type_in = nullptr;  // previous pass
    double * const __restrict__ m_struct_type_out = nullptr;       // this pass
    double m_min_fraction = 0.5;
    long * const m_n_overflow = nullptr; // particles with more neighbors than the buffer holds

    template<class ComputeBufferT, class CellParticlesT>
    inline void operator () ( int jnum, ComputeBufferT& buf, CellParticlesT /*cells*/ ) const
    {
      if( buf.ext.overflow )
      {
        // the vote needs every neighbor within rcut
        buf.ext.overflow = false;
#       pragma omp atomic
        ++ (*m_n_overflow);
        return;
      }
      const size_t i = m_cell_particle_offset[buf.cell] + buf.part;
      if( m_struct_type_in[i] != static_cast<double>(PTM_MATCH_NONE) || jnum <= 0 ) { return; }

      // structure types 0..5 (PTM_MATCH_NONE..SC)
      int counts[6] = {0,0,0,0,0,0};
      for(int j=0;j<jnum;j++)
      {
        size_t c=0, p=0;
        buf.nbh.get(j,c,p);
        const int t = static_cast<int>( m_struct_type_in[ m_cell_particle_offset[c] + p ] );
        if( t>=0 && t<6 ) { ++counts[t]; }
      }

      int best_t = -1, best_count = 0;
      for(int t=1;t<6;t++) { if( counts[t] > best_count ) { best_count = counts[t]; best_t = t; } }

      if( best_t >= 1 && static_cast<double>(best_count)/static_cast<double>(jnum) >= m_min_fraction )
      {
        m_struct_type_out[i] = static_cast<double>(best_t);
      }
    }
  };

  template<class GridT>
  class PTMShrinkDisorder : public OperatorNode
  {
    ADD_SLOT( MPI_Comm            , mpi             , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT               , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain              , domain          , INPUT , REQUIRED );
    ADD_SLOT( GhostCommunicationScheme , ghost_comm_scheme , INPUT , REQUIRED , DocString{"Scheme of the last ghost update, used to send the structure types to the ghosts before each pass"} );
    ADD_SLOT( double              , rcut            , INPUT , REQUIRED , DocString{"Neighbor search cutoff, usually the rcut of compute_ptm"} );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( double              , rcut_max        , INPUT_OUTPUT , 0.0 , DocString{"Updated max rcut"} );
    ADD_SLOT( onika::memory::CudaMMVector<double> , ptm_struct_type , INPUT_OUTPUT , DocString{"compute_ptm structure types, updated in place"} );
    ADD_SLOT( double              , min_neighbor_fraction , INPUT , 0.5 , DocString{"Fraction of the neighbors that must share a structure type"} );
    ADD_SLOT( long                , n_iterations    , INPUT , 3 , DocString{"Number of passes, each one using the previous result"} );
    ADD_SLOT( long , timestep , INPUT , 0 );
    ADD_SLOT( double , physical_time , INPUT , 0.0 );
    ADD_SLOT( std::string , stats_file , INPUT , std::string("") , DocString{"If not empty, CSV file receiving one line of statistics per call"} );
    ADD_SLOT( bool , stats_append , INPUT , false , DocString{"Continue an existing stats_file (restart) instead of starting a new one"} );
    ADD_SLOT( long                , n_recovered     , OUTPUT , DocString{"Number of recovered particles on this rank"} );

  public:
    // runs for its log and files even if its outputs are not used
    inline bool is_sink() const override final { return true; }

    inline void execute () override final
    {
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );
      *rcut_max = std::max( *rcut , *rcut_max );
      if( grid->number_of_cells() == 0 ) return;

      if( chunk_neighbors->m_chunk_size != 1 )
      {
        fatal_error() << "ptm_shrink_disorder: requires chunk_neighbors built with chunk_size=1 (set random_access: true"
                       << " on the chunk_neighbors config), got chunk_size=" << chunk_neighbors->m_chunk_size << std::endl;
      }

      const size_t total_particles = grid->number_of_particles();
      const size_t * const cell_particle_offset = grid->cell_particle_offset_data();

      // compute_ptm fills the owned particles only: the votes need the ghosts' structure types too
      std::vector<double> buf_a( ptm_struct_type->begin(), ptm_struct_type->end() );
      std::vector<double> buf_b( buf_a );
      const GhostFlatBuffer gb_a { buf_a.data(), 1, 1, total_particles, GhostFlatBuffer::ValueType::Double };

      using ComputeBuffer = OverflowFlagComputeBuffer<true>; // with neighbor (cell,particle)
      ComputePairOptionalLocks<false> cp_locks {};
      exanb::GridChunkNeighborsLightWeightIt<false> nbh_it{ *chunk_neighbors };
      auto compute_buf = make_compute_pair_buffer<ComputeBuffer>();

      ComputePairNullWeightIterator cp_weight{};
      LinearXForm cp_xform { domain->xform() };
      auto optional = make_compute_pair_optional_args( nbh_it, cp_weight, cp_xform, cp_locks );
      static constexpr onika::FlatTuple<> compute_field_set = {};
      static constexpr DefaultPositionFields posfields = {};
      static constexpr ComputeParticlePairOpts<false,true,false> cp_opts = {}; // Symmetric=false, PreferComputeBuffer=true

      const IJK dims = grid->dimension();
      const ssize_t gl = grid->ghost_layers();
      const auto cells = grid->cells();
      const double rcut2 = (*rcut) * (*rcut);
      const double min_fraction = *min_neighbor_fraction;
      const long n_iter = std::max( 1L, *n_iterations );

      for(long iter=0; iter<n_iter; iter++)
      {
        flat_buffer_ghost_exchange<true>( *mpi, *ghost_comm_scheme, cell_particle_offset, gb_a, 0x5d1 );
        buf_b = buf_a;
        long n_overflow = 0;
        PTMShrinkDisorderFunctor compute_op = { cell_particle_offset, buf_a.data(), buf_b.data(), min_fraction, &n_overflow };

#       pragma omp parallel for collapse(3) schedule(dynamic)
        for(ssize_t k=gl;k<dims.k-gl;k++)
        for(ssize_t j=gl;j<dims.j-gl;j++)
        for(ssize_t i=gl;i<dims.i-gl;i++)
        {
          const IJK cell_a_loc{i,j,k};
          const size_t cell_a = static_cast<size_t>( grid_ijk_to_index(dims,cell_a_loc) );
          compute_cell_particle_pairs_cell( cells, dims, cell_a_loc, cell_a, rcut2
                                           , compute_buf, optional, compute_op
                                           , compute_field_set, cp_opts
                                           , posfields, std::index_sequence<>{} );
        }

        if( n_overflow > 0 )
        {
          fatal_error() << "ptm_shrink_disorder: " << n_overflow << " particle(s) have more than "
                        << overflow_flag_buffer_capacity<true> << " neighbors within rcut=" << *rcut
                        << ", rcut is far too large (use about the first-neighbor shell distance)" << std::endl;
        }

        std::copy( buf_b.begin(), buf_b.end(), buf_a.begin() );
      }
      flat_buffer_ghost_exchange<true>( *mpi, *ghost_comm_scheme, cell_particle_offset, gb_a, 0x5d2 );

      // count owned particles only
      static constexpr int n_types = 6;
      static const char* type_names[n_types] = { "other", "FCC", "HCP", "BCC", "ICO", "SC" };
      unsigned long long counts[2+n_types] = {}; // recovered, all atoms, atoms of each type
      for(ssize_t k=gl;k<dims.k-gl;k++)
      for(ssize_t j=gl;j<dims.j-gl;j++)
      for(ssize_t i=gl;i<dims.i-gl;i++)
      {
        const size_t cell = static_cast<size_t>( grid_ijk_to_index(dims,IJK{i,j,k}) );
        const size_t np = cells[cell].size();
        for(size_t p=0;p<np;p++)
        {
          const size_t f = cell_particle_offset[cell] + p;
          ++ counts[1];
          ++ counts[ 2 + static_cast<int>( buf_a[f] ) ];
          if( (*ptm_struct_type)[f] == static_cast<double>(PTM_MATCH_NONE) && buf_a[f] != static_cast<double>(PTM_MATCH_NONE) ) { ++ counts[0]; }
        }
      }
      std::copy( buf_a.begin(), buf_a.end(), ptm_struct_type->begin() );

      *n_recovered = static_cast<long>( counts[0] );
      MPI_Allreduce( MPI_IN_PLACE, counts, 2+n_types, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );
      lout << "ptm_shrink_disorder: " << counts[0] << " / " << counts[1] << " particles recovered by neighbor consensus" << std::endl;

      int rank = 0;
      MPI_Comm_rank( *mpi, &rank );
      if( rank == 0 && ! stats_file->empty() )
      {
        std::ostringstream columns, values;
        columns << "atoms,recovered"; values << counts[1] << "," << counts[0];
        for(int t=0;t<n_types;t++) { columns << "," << type_names[t]; values << "," << counts[2+t]; }
        write_stats_line( "ptm_shrink_disorder" , *stats_file , *stats_append , *timestep , *physical_time , columns.str() , values.str() );
      }
    }

    inline std::string documentation() const override final
    {
      return R"EOF(

Gives an atom with no PTM structure the structure type shared by at least min_neighbor_fraction of
its neighbors within rcut, n_iterations times. Run right after compute_ptm. Defect cores, whose
neighbors are disordered too, stay unmatched.

stats_file: one CSV line per call with the timestep, the time, the number of atoms, of recovered atoms,
and of atoms of each structure type after the recovery.
A run starts a new file, unless stats_append is true: an existing file is then continued, without its lines at or
after the current timestep.

Usage example:

compute_ptm: { rcut: 5.0 ang, rmsd_cutoff: 0.2 }
ptm_shrink_disorder: { rcut: 5.0 ang, min_neighbor_fraction: 0.5, n_iterations: 3 }
ptm_fields: {}

# time evolution, every simulation_analysis_frequency steps
perform_analysis:
  - compute_ptm: { rcut: 5.0 ang, rmsd_cutoff: 0.2 }
  - ptm_shrink_disorder: { rcut: 5.0 ang, stats_file: "ptm_shrink.csv" }

)EOF";
    }
  };

  ONIKA_AUTORUN_INIT(ptm_shrink_disorder)
  {
    OperatorNodeFactory::instance()->register_factory( "ptm_shrink_disorder", make_grid_variant_operator< PTMShrinkDisorder > );
  }

}

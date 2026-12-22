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
#include <onika/cuda/cuda.h>

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/compute/compute_cell_particle_pairs.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/analysis_particle/stats_file.h>

#include <mpi.h>
#include <algorithm>
#include <functional>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

// Common Neighborhood Parameter: CNP_i = 1/n_i sum_j | sum_k ( R_ik + R_jk ) |^2 , k: common neighbors of i and j.
// R_jk = R_ik - R_ij: only the neighbors of i are needed.
namespace exaStamp
{
  using namespace exanb;

  static constexpr int CNP_MAX_NEIGHBORS = 64;

  struct alignas(onika::memory::DEFAULT_ALIGNMENT) CNPExtStorage
  {
    double rx[CNP_MAX_NEIGHBORS];
    double ry[CNP_MAX_NEIGHBORS];
    double rz[CNP_MAX_NEIGHBORS];
    int count = 0; // may exceed CNP_MAX_NEIGHBORS
  };

  struct alignas(onika::memory::DEFAULT_ALIGNMENT) CNPFunctor
  {
    const double m_rcut2 = 0.0;
    const size_t * const __restrict__ m_cell_particle_offset = nullptr;
    double * const __restrict__ m_cnp = nullptr;      // 1 per particle
    int * const __restrict__ m_max_count = nullptr;   // set on overflow only

    template<class ComputeBufferT, class LocalCellsT>
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ComputeBufferT& ctx, LocalCellsT, size_t, size_t, exanb::ComputePairParticleContextStart ) const
    {
      ctx.ext.count = 0;
    }

    template<class ComputeBufferT, class LocalCellsT>
    ONIKA_HOST_DEVICE_FUNC ONIKA_ALWAYS_INLINE void operator () (
        ComputeBufferT& ctx
      , const Vec3d& dr, double d2
      , LocalCellsT, size_t, size_t
      , double /*scale*/ ) const
    {
      if( d2 >= m_rcut2 ) return;
      const int n = ctx.ext.count++;
      if( n >= CNP_MAX_NEIGHBORS ) return;
      ctx.ext.rx[n] = dr.x;
      ctx.ext.ry[n] = dr.y;
      ctx.ext.rz[n] = dr.z;
    }

    template<class ComputeBufferT, class LocalCellsT>
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ComputeBufferT& ctx, LocalCellsT, size_t cell_a, size_t p_a, exanb::ComputePairParticleContextStop ) const
    {
      const auto& nb = ctx.ext;
      const int n = nb.count;
      double cnp = 0.0;
      if( n > CNP_MAX_NEIGHBORS )
      {
        ONIKA_CU_ATOMIC_MAX( *m_max_count , n );
      }
      else if( n > 0 )
      {
        for(int j=0;j<n;j++)
        {
          double sx = 0.0, sy = 0.0, sz = 0.0;
          for(int k=0;k<n;k++)
          {
            if( k == j ) continue;
            const double jx = nb.rx[k] - nb.rx[j], jy = nb.ry[k] - nb.ry[j], jz = nb.rz[k] - nb.rz[j]; // R_jk
            if( jx*jx + jy*jy + jz*jz >= m_rcut2 ) continue;
            sx += nb.rx[k] + jx;
            sy += nb.ry[k] + jy;
            sz += nb.rz[k] + jz;
          }
          cnp += sx*sx + sy*sy + sz*sz;
        }
        cnp /= n;
      }
      m_cnp[ m_cell_particle_offset[cell_a] + p_a ] = cnp;
    }
  };
}

namespace exanb
{
  template<>
  struct ComputePairTraits< exaStamp::CNPFunctor >
  {
    static inline constexpr bool ComputeBufferCompatible = false;
    static inline constexpr bool BufferLessCompatible    = true;
    static inline constexpr bool CudaCompatible          = true;
    static inline constexpr bool HasParticleContextStart = true;
    static inline constexpr bool HasParticleContext      = true;
    static inline constexpr bool HasParticleContextStop  = true;
  };
}

namespace exaStamp
{
  template<class GridT>
  class ComputeCNP : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi             , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT , REQUIRED );
    ADD_SLOT( double                    , rcut            , INPUT , REQUIRED , DocString{"Neighbor cutoff, first shell for FCC/HCP, between the 2nd and 3rd shells for BCC"} );
    ADD_SLOT( std::string               , cnp_field       , INPUT , std::string("cnp") , DocString{"Name of the resulting per-particle grid field (at most 15 characters)"} );
    ADD_SLOT( long                      , timestep        , INPUT , 0 );
    ADD_SLOT( double                    , physical_time   , INPUT , 0.0 );
    ADD_SLOT( std::string               , stats_file      , INPUT , std::string("") , DocString{"If not empty, CSV file receiving one line of statistics per call"} );
    ADD_SLOT( bool                      , stats_append    , INPUT , false , DocString{"Continue an existing stats_file (restart) instead of starting a new one"} );
    ADD_SLOT( std::vector<double>       , thresholds      , INPUT , std::vector<double>{} , DocString{"Increasing CNP values, the statistics then include the number of atoms in each interval between them"} );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( double                    , rcut_max        , INPUT_OUTPUT , 0.0 , DocString{"Updated max rcut"} );

  public:
    // runs for its log even if its field is not used
    inline bool is_sink() const override final { return true; }

    inline void execute () override final
    {
      *rcut_max = std::max( *rcut , *rcut_max );
      if( cnp_field->empty() || cnp_field->size() > 15 ) fatal_error() << "compute_cnp: cnp_field '" << *cnp_field << "' must have 1 to 15 characters" << std::endl;
      const std::vector<double>& thr = *thresholds;
      if( std::adjacent_find( thr.begin() , thr.end() , std::greater_equal<double>{} ) != thr.end() ) fatal_error() << "compute_cnp: thresholds must be increasing" << std::endl;
      if( grid->number_of_cells() == 0 ) return;
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );

      // ghost particles are not computed and stay zero
      const size_t n_particles = grid->number_of_particles();
      double * cnp = grid->flat_array_data( field::mk_generic_real( *cnp_field ) );
      std::fill( cnp , cnp + n_particles , 0.0 );
      onika::memory::CudaMMVector<int> max_count;
      max_count.assign( 1 , 0 );

      using ComputeBuffer = ComputePairBuffer2<false,false,CNPExtStorage>;
      ComputePairOptionalLocks<false> cp_locks {};
      exanb::GridChunkNeighborsLightWeightIt<false> nbh_it{ *chunk_neighbors };
      auto compute_buf = make_compute_pair_buffer<ComputeBuffer>();
      CNPFunctor compute_op = { (*rcut)*(*rcut) , grid->cell_particle_offset_data() , cnp , max_count.data() };

      LinearXForm cp_xform { domain->xform() };
      auto optional = make_compute_pair_optional_args( nbh_it, ComputePairNullWeightIterator{}, cp_xform, cp_locks );
      static constexpr onika::FlatTuple<> compute_field_set = {};
      static constexpr DefaultPositionFields posfields = {};
      static constexpr std::integral_constant<bool,true> force_use_cells_accessor = {};
      compute_cell_particle_pairs2( *grid, *rcut, false, optional, compute_buf, compute_op, compute_field_set
                                   , posfields, parallel_execution_context(), force_use_cells_accessor );

      if( max_count[0] > 0 )
      {
        fatal_error() << "compute_cnp: a particle has " << max_count[0] << " neighbors within rcut, maximum is " << CNP_MAX_NEIGHBORS << " (reduce rcut)" << std::endl;
      }

      // statistics over all ranks
      std::vector<long long> counts( thr.size() + 2 , 0 ); // intervals, then total
      double sum = 0.0;
      double bounds[2] = { std::numeric_limits<double>::max() , std::numeric_limits<double>::max() }; // min, -max
      const size_t * poff = grid->cell_particle_offset_data();
      for(size_t c=0;c<grid->number_of_cells();c++)
      {
        if( grid->is_ghost_cell(c) ) continue;
        for(size_t p=poff[c];p<poff[c+1];p++)
        {
          sum += cnp[p];
          bounds[0] = std::min( bounds[0] , cnp[p] );
          bounds[1] = std::min( bounds[1] , -cnp[p] );
          ++ counts[ std::upper_bound( thr.begin() , thr.end() , cnp[p] ) - thr.begin() ];
          ++ counts.back();
        }
      }
      MPI_Allreduce( MPI_IN_PLACE , counts.data() , int(counts.size()) , MPI_LONG_LONG , MPI_SUM , *mpi );
      MPI_Allreduce( MPI_IN_PLACE , &sum , 1 , MPI_DOUBLE , MPI_SUM , *mpi );
      MPI_Allreduce( MPI_IN_PLACE , bounds , 2 , MPI_DOUBLE , MPI_MIN , *mpi );
      const long long natoms = counts.back();
      if( natoms == 0 ) { bounds[0] = bounds[1] = 0.0; }

      std::ostringstream columns, values;
      values.precision( 10 );
      columns << "atoms,mean,min,max";
      values << natoms << "," << ( natoms > 0 ? sum / natoms : 0.0 ) << "," << bounds[0] << "," << 0.0 - bounds[1];
      if( ! thr.empty() ) for(size_t k=0;k<=thr.size();k++)
      {
        if( k == 0 ) columns << ",below_" << thr[0];
        else if( k == thr.size() ) columns << ",above_" << thr[k-1];
        else columns << ",from_" << thr[k-1] << "_to_" << thr[k];
        values << "," << counts[k];
      }
      lout << "compute_cnp: " << columns.str() << " = " << values.str() << std::endl;

      int rank = 0;
      MPI_Comm_rank( *mpi , &rank );
      if( rank == 0 && ! stats_file->empty() )
      {
        write_stats_line( "compute_cnp" , *stats_file , *stats_append , *timestep , *physical_time , columns.str() , values.str() );
      }
    }

    inline std::string documentation() const override final
    {
      return R"EOF(

Common Neighborhood Parameter (Tsuzuki, Branicio, Rino, Comput. Phys. Commun. 177, 518 (2007)):

  CNP_i = 1/n_i sum_j | sum_k ( R_ik + R_jk ) |^2

where j runs over the n_i neighbors of i within rcut and k over the common neighbors of i and j. In squared
length units: 0 in perfect FCC and BCC, positive in HCP, at defects and surfaces.
The neighbor lists must reach rcut: set rcut_max in global if the potential cutoff is shorter.
Written to a per-particle grid field, owned particles only (run ghost_update_opt on the field if ghosts
need it). GPU compatible.

stats_file: one CSV line per call with the timestep, the time, the number of atoms, the mean, minimum and maximum
CNP and, with thresholds, the number of atoms in each interval (a value equal to a threshold is above it). A run
starts a new file, unless stats_append is true: an existing file is then continued, without its lines at or after
the current timestep.

YAML example:

global: { simulation_analysis_frequency: 100 }

# time evolution, every simulation_analysis_frequency steps
perform_analysis:
  - compute_cnp: { rcut: 3.1 ang, stats_file: "cnp.csv", thresholds: [ 1.0 , 5.0 ] }

simulation_epilog:
  - compute_cnp:
      rcut: 3.1 ang
      cnp_field: cnp
  - timestep_file: "cnp.xyz"
  - write_xyz: { fields: [ id, cnp ] }

)EOF";
    }
  };

  ONIKA_AUTORUN_INIT(compute_cnp)
  {
    OperatorNodeFactory::instance()->register_factory( "compute_cnp", make_grid_variant_operator< ComputeCNP > );
  }

}

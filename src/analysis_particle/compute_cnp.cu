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

#include <algorithm>
#include <string>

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
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT , REQUIRED );
    ADD_SLOT( double                    , rcut            , INPUT , REQUIRED , DocString{"Neighbor cutoff, first shell for FCC/HCP, between the 2nd and 3rd shells for BCC"} );
    ADD_SLOT( std::string               , cnp_field       , INPUT , std::string("cnp") , DocString{"Name of the resulting per-particle grid field (at most 15 characters)"} );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( double                    , rcut_max        , INPUT_OUTPUT , 0.0 , DocString{"Updated max rcut"} );

  public:
    inline void execute () override final
    {
      *rcut_max = std::max( *rcut , *rcut_max );
      if( cnp_field->empty() || cnp_field->size() > 15 ) fatal_error() << "compute_cnp: cnp_field '" << *cnp_field << "' must have 1 to 15 characters" << std::endl;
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

YAML example:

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

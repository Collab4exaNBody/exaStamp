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

// <potential>_compute_force_ell : same computation as <potential>_compute_force (single material, single parameter
// set), but each particle loops over an ELL (fixed-width, transposed) neighbor list decoded from the chunk neighbor
// lists once per list rebuild (include/exaStamp/ell_neighbors.h), with positions packed in one 32-byte record.
// Per pair, it calls the very same ForceOp as <potential>_compute_force, in the same neighbor order, accumulating
// from the particle's current field values: the results are identical to <potential>_compute_force.
// Limits: no pair weights (compact_nbh_weight), chunk size 1, full lists. Use it in place of the
// <potential>_compute_force operator, e.g. 'compute_force: lj_compute_force_ell' with a lj_compute_force_ell block.
// Copied from the ELL scheme of exaNBody branch hip-optim-lj (lennard_jones_force_ell), generalized to all pair potentials.
// Energy and virial: computed only when trigger_thermo_state is true (or absent);
// the other steps compute forces only. On those steps a potential that defines USTAMP_POTENTIAL_FORCE_R2 (and
// USTAMP_POTENTIAL_FORCE_R2_PARAMS) in its potential.h uses that r^2 form instead of ForceOp (e.g. LJ: one division,
// no square root), unless force_r2 is false. The r^2 form changes round-off only.

#define OPERATOR_NAME_STR USTAMP_STR(OPERATOR_NAME)
#define PRIV_NAMESPACE_NAME USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_details)
#define CONSTRUCTOR_FUNC_NAME USTAMP_CONCAT(OPERATOR_NAME,_init)
#define POTENTIAL_REGISTER_INIT() _POTENTIAL_REGISTER_INIT( CONSTRUCTOR_FUNC_NAME )
#define _POTENTIAL_REGISTER_INIT(name) CONSTRUCTOR_ATTRIB void MAKE_UNIQUE_NAME(name,_,__LINE__,ONIKA_CURRENT_PACKAGE_NAME) ()

#include <exaStamp/ell_neighbors.h>
#include <onika/parallel/block_parallel_for.h>

namespace exaStamp
{
  using namespace exanb;

  namespace PRIV_NAMESPACE_NAME
  {
    struct alignas(32) EllPackedPos { double x, y, z, w; };

    // packs the positions of all particles (ghosts included) in grid particle offset order
    template<class CellsT>
    struct EllPackPositionsFunctor
    {
      CellsT m_cells;
      const size_t * m_offset = nullptr;
      EllPackedPos * m_pos = nullptr;
      IJK m_dims = {0,0,0};
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
      {
        const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
        const unsigned int n = m_cells[cell].size();
        const double * __restrict__ rx = m_cells[cell][field::rx];
        const double * __restrict__ ry = m_cells[cell][field::ry];
        const double * __restrict__ rz = m_cells[cell][field::rz];
        const size_t base = m_offset[cell];
        for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE) m_pos[base+p] = EllPackedPos{ rx[p], ry[p], rz[p], 0.0 };
      }
    };

    // block = cell, one thread per particle, loop over its ELL neighbors
    template<class CellsT, class XFormT, bool HasEp, bool HasVirial>
    struct EllPairForceFunctor
    {
      CellsT m_cells;
      const size_t * m_offset = nullptr;
      const EllPackedPos * m_pos = nullptr;
      const uint32_t * m_nbh = nullptr;
      const uint32_t * m_count = nullptr;
      size_t m_stride = 0;
      IJK m_dims = {0,0,0};
      double m_rcut2 = 0.0;
      XFormT m_xform = {};
      ForceOp m_force;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
      {
        const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
        const unsigned int n = m_cells[cell].size();
        double * __restrict__ fx = m_cells[cell][field::fx];
        double * __restrict__ fy = m_cells[cell][field::fy];
        double * __restrict__ fz = m_cells[cell][field::fz];
        double * __restrict__ ep = nullptr;
        Mat3d * __restrict__ vir = nullptr;
        if constexpr ( HasEp ) ep = m_cells[cell][field::ep];
        if constexpr ( HasVirial ) vir = m_cells[cell][field::virial];
        const size_t base = m_offset[cell];
        for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE)
        {
          const size_t i = base + p;
          const EllPackedPos a = m_pos[i];
          const unsigned int nn = m_count[i];
          // start from the field values, as compute_cell_particle_pairs accumulates directly into them
          double _fx = fx[p], _fy = fy[p], _fz = fz[p];
          double _ep = 0.0;
          Mat3d _vir = {};
          if constexpr ( HasEp ) _ep = ep[p];
          if constexpr ( HasVirial ) _vir = vir[p];
          for(unsigned int j=0;j<nn;j++)
          {
            const EllPackedPos b = m_pos[ m_nbh[ size_t(j) * m_stride + i ] ];
            const Vec3d dr = m_xform.transformCoord( Vec3d{ b.x - a.x , b.y - a.y , b.z - a.z } );
            const double d2 = norm2(dr);
            if( d2 > 0.0 && d2 <= m_rcut2 )
            {
              if constexpr (  HasEp &&  HasVirial ) m_force( dr, d2, _ep, _fx, _fy, _fz, _vir, m_cells, size_t(0), size_t(0), 1.0 );
              if constexpr (  HasEp && !HasVirial ) m_force( dr, d2, _ep, _fx, _fy, _fz,       m_cells, size_t(0), size_t(0), 1.0 );
              if constexpr ( !HasEp &&  HasVirial ) m_force( dr, d2,      _fx, _fy, _fz, _vir, m_cells, size_t(0), size_t(0), 1.0 );
              if constexpr ( !HasEp && !HasVirial ) m_force( dr, d2,      _fx, _fy, _fz,       m_cells, size_t(0), size_t(0), 1.0 );
            }
          }
          fx[p] = _fx; fy[p] = _fy; fz[p] = _fz;
          if constexpr ( HasEp ) ep[p] = _ep;
          if constexpr ( HasVirial ) vir[p] = _vir;
        }
      }
    };

#   ifdef USTAMP_POTENTIAL_FORCE_R2
    using EllR2Params = decltype( USTAMP_POTENTIAL_FORCE_R2_PARAMS( USTAMP_POTENTIAL_PARAMS{} ) );

    // force-only steps: block = cell, one thread per particle, f_i += (dE/dr)/r (d2) * (r_j - r_i)
    template<class CellsT, class XFormT>
    struct EllPairForceR2Functor
    {
      CellsT m_cells;
      const size_t * m_offset = nullptr;
      const EllPackedPos * m_pos = nullptr;
      const uint32_t * m_nbh = nullptr;
      const uint32_t * m_count = nullptr;
      size_t m_stride = 0;
      IJK m_dims = {0,0,0};
      double m_rcut2 = 0.0;
      XFormT m_xform = {};
      EllR2Params m_p = {};

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
      {
        const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
        const unsigned int n = m_cells[cell].size();
        double * __restrict__ fx = m_cells[cell][field::fx];
        double * __restrict__ fy = m_cells[cell][field::fy];
        double * __restrict__ fz = m_cells[cell][field::fz];
        const size_t base = m_offset[cell];
        for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE)
        {
          const size_t i = base + p;
          const EllPackedPos a = m_pos[i];
          const unsigned int nn = m_count[i];
          double sx = 0.0, sy = 0.0, sz = 0.0;
          for(unsigned int j=0;j<nn;j++)
          {
            const EllPackedPos b = m_pos[ m_nbh[ size_t(j) * m_stride + i ] ];
            const Vec3d dr = m_xform.transformCoord( Vec3d{ b.x - a.x , b.y - a.y , b.z - a.z } );
            const double d2 = norm2(dr);
            if( d2 > 0.0 && d2 <= m_rcut2 )
            {
              const double de_r = USTAMP_POTENTIAL_FORCE_R2( m_p , d2 );
              sx += de_r * dr.x;
              sy += de_r * dr.y;
              sz += de_r * dr.z;
            }
          }
          fx[p] += sx; fy[p] += sy; fz[p] += sz;
        }
      }
    };
#   endif
  }
}

namespace onika
{
  namespace parallel
  {
#   ifdef USTAMP_POTENTIAL_ENABLE_CUDA
    static inline constexpr bool USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_ell_cuda) = true;
#   else
    static inline constexpr bool USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_ell_cuda) = false;
#   endif
    template<class CellsT> struct BlockParallelForFunctorTraits< exaStamp::PRIV_NAMESPACE_NAME::EllPackPositionsFunctor<CellsT> >
    { static inline constexpr bool CudaCompatible = true; };
    template<class CellsT, class XFormT, bool E, bool V> struct BlockParallelForFunctorTraits< exaStamp::PRIV_NAMESPACE_NAME::EllPairForceFunctor<CellsT,XFormT,E,V> >
    { static inline constexpr bool CudaCompatible = USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_ell_cuda); };
#   ifdef USTAMP_POTENTIAL_FORCE_R2
    template<class CellsT, class XFormT> struct BlockParallelForFunctorTraits< exaStamp::PRIV_NAMESPACE_NAME::EllPairForceR2Functor<CellsT,XFormT> >
    { static inline constexpr bool CudaCompatible = USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_ell_cuda); };
#   endif
  }
}

namespace exaStamp
{
  using namespace exanb;

  template< class GridT, class = AssertGridHasFields< GridT ,field::_fx ,field::_fy ,field::_fz > >
  class OPERATOR_NAME : public OperatorNode
  {
    using ForceOp = PRIV_NAMESPACE_NAME::ForceOp;
    using EllPackedPos = PRIV_NAMESPACE_NAME::EllPackedPos;
    static inline constexpr bool has_virial_field = GridHasField<GridT,field::_virial>::value;
    static inline constexpr bool has_ep_field = GridHasField<GridT,field::_ep>::value;

    ADD_SLOT( USTAMP_POTENTIAL_PARAMS   , parameters           , INPUT , USTAMP_POTENTIAL_PARAMS() );
    ADD_SLOT( double                    , rcut                 , INPUT , REQUIRED );
    ADD_SLOT( double                    , rcut_max             , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors      , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( ParticleSpecies           , species              , INPUT , OPTIONAL );
    ADD_SLOT( std::string               , type                 , INPUT , OPTIONAL );
    ADD_SLOT( bool                      , ghost                , INPUT , false );
    ADD_SLOT( GridT                     , grid                 , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain               , INPUT , REQUIRED );
    ADD_SLOT( CompactGridPairWeights    , compact_nbh_weight   , INPUT , OPTIONAL );
    ADD_SLOT( bool                      , enable_pair_weights  , INPUT , true );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is rebuilt at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( EllNeighborsCache         , ell_neighbors        , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );
    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"energy and virial needed at this step (absent: always computed)"} );
    ADD_SLOT( bool                      , force_r2             , INPUT , true , DocString{"steps without energy/virial: use the potential's r^2 force form if it has one"} );

    EllBuffer<EllPackedPos> m_pos;

  public:
    inline std::string documentation() const override final
    {
      return std::string("Same as ") + USTAMP_STR(USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_compute_force))
           + ", with ELL neighbor lists decoded once per list rebuild (faster GPU pair loop), energy and virial only on the steps"
           " that need them (trigger_thermo_state), r^2 force form on the other steps if the potential has one. No pair weights.";
    }

    inline void execute() override final
    {
      // as <potential>_compute_force: register the cutoff even without particles (the first call, before the
      // neighbor lists exist, sets rcut_max, from which the neighbor distance is computed)
      *rcut_max = std::max( *rcut_max , *rcut );
      if( grid->number_of_particles() == 0 ) return;
      if( ! species.has_value() ) fatal_error() << OPERATOR_NAME_STR << ": no species input, cannot continue" << std::endl;
      if( ! chunk_neighbors.has_value() ) fatal_error() << OPERATOR_NAME_STR << ": no neighbors, cannot continue" << std::endl;
      if( compact_nbh_weight.has_value() && *enable_pair_weights && ! compact_nbh_weight->empty() )
      {
        fatal_error() << OPERATOR_NAME_STR << ": pair weights are not supported, use " << USTAMP_STR(USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_compute_force)) << std::endl;
      }

      // same parameter setup as <potential>_compute_force (single material)
      size_t specy_index = 0;
      if( species->size() > 1 && ! type.has_value() )
      {
        fatal_error() << "Error: exactly 1 atom type expected (single material) but found "<<species->size()<<std::endl;
      }
      if( type.has_value() )
      {
        for(size_t s=0;s<species->size();s++) if( species->at(s).m_name == *type ) specy_index = s;
      }
      PairPotentialMinimalParameters pair_params;
      pair_params.m_atom_a = species->at(specy_index);
      pair_params.m_atom_b = species->at(specy_index);
      double ecut = 0.0;
      if( *rcut > 0.0 ) { double de = 0.0; USTAMP_POTENTIAL_COMPUTE( *parameters, pair_params, *rcut, ecut, de ); }
      const ForceOp force_op = ForceOp{ *parameters , pair_params , ecut };

      // the ELL buffers go to device memory when on_gpu: only if the force kernel runs on the GPU
      const bool on_gpu = ( global_cuda_ctx() != nullptr ) && global_cuda_ctx()->has_devices() && onika::parallel::USTAMP_CONCAT(USTAMP_POTENTIAL_NAME,_ell_cuda);
      const ssize_t gl = *ghost ? 0 : grid->ghost_layers();

      // 1. ELL list, only after a neighbor list rebuild (which also refreshes the grid particle offsets)
      EllNeighbors & ell = ell_neighbors->state();
      const bool streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
      ell.update( *grid, *chunk_neighbors, chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr,
                  streams_on_gpu, gl, on_gpu, [this](){ return parallel_execution_context("nbh_build"); }, OPERATOR_NAME_STR );

      // 2. pack positions (every call: positions change every step)
      const size_t nall = grid->number_of_particles();
      const IJK dims = grid->dimension();
      const size_t * offset = grid->cell_particle_offset_data();
      // device addresses of the particle arrays when the kernels run on the device (onika device mirror)
      auto cells = grid->kernel_cells( on_gpu );
      using CellsT = decltype(cells);
      m_pos.reserve( nall , on_gpu );
      if( on_gpu ) grid->check_cells_are_gpu_addressable();
      onika::parallel::ParallelExecutionSpace<3> all_cells = { {0,0,0} , {dims.i,dims.j,dims.k} };
      onika::parallel::ParallelExecutionSpace<3> force_cells = { {gl,gl,gl} , {dims.i-gl,dims.j-gl,dims.k-gl} };
      onika::parallel::block_parallel_for( all_cells, PRIV_NAMESPACE_NAME::EllPackPositionsFunctor<CellsT>{ cells, offset, m_pos.data(), dims }, parallel_execution_context("pack") );

      // 3. pair forces: energy and virial only when needed (trigger_thermo_state true or absent)
      const double rcut2 = (*rcut) * (*rcut);
      const bool need_ev = ! trigger_thermo_state.has_value() || *trigger_thermo_state;
      if( need_ev ) launch_force<has_ep_field,has_virial_field>( force_cells, cells, offset, ell, dims, rcut2, force_op );
#     ifdef USTAMP_POTENTIAL_FORCE_R2
      else if( *force_r2 ) launch_force_r2( force_cells, cells, offset, ell, dims, rcut2, USTAMP_POTENTIAL_FORCE_R2_PARAMS( *parameters ) );
#     endif
      else launch_force<false,false>( force_cells, cells, offset, ell, dims, rcut2, force_op );
    }

  private:
    template<bool HasEp, bool HasVirial, class CellsT>
    inline void launch_force( const onika::parallel::ParallelExecutionSpace<3>& force_cells, CellsT cells, const size_t * offset,
                              const EllNeighbors& ell, IJK dims, double rcut2, const ForceOp& force_op )
    {
      if( domain->xform_is_identity() )
      {
        using F = PRIV_NAMESPACE_NAME::EllPairForceFunctor<CellsT,NullXForm,HasEp,HasVirial>;
        onika::parallel::block_parallel_for( force_cells, F{ cells, offset, m_pos.data(), ell.nbh(), ell.count(), ell.stride(), dims, rcut2, NullXForm{}, force_op }, parallel_execution_context("force") );
      }
      else
      {
        using F = PRIV_NAMESPACE_NAME::EllPairForceFunctor<CellsT,LinearXForm,HasEp,HasVirial>;
        onika::parallel::block_parallel_for( force_cells, F{ cells, offset, m_pos.data(), ell.nbh(), ell.count(), ell.stride(), dims, rcut2, LinearXForm{ domain->xform() }, force_op }, parallel_execution_context("force") );
      }
    }

#   ifdef USTAMP_POTENTIAL_FORCE_R2
    template<class CellsT>
    inline void launch_force_r2( const onika::parallel::ParallelExecutionSpace<3>& force_cells, CellsT cells, const size_t * offset,
                                 const EllNeighbors& ell, IJK dims, double rcut2, const PRIV_NAMESPACE_NAME::EllR2Params& rp )
    {
      if( domain->xform_is_identity() )
      {
        using F = PRIV_NAMESPACE_NAME::EllPairForceR2Functor<CellsT,NullXForm>;
        onika::parallel::block_parallel_for( force_cells, F{ cells, offset, m_pos.data(), ell.nbh(), ell.count(), ell.stride(), dims, rcut2, NullXForm{}, rp }, parallel_execution_context("force") );
      }
      else
      {
        using F = PRIV_NAMESPACE_NAME::EllPairForceR2Functor<CellsT,LinearXForm>;
        onika::parallel::block_parallel_for( force_cells, F{ cells, offset, m_pos.data(), ell.nbh(), ell.count(), ell.stride(), dims, rcut2, LinearXForm{ domain->xform() }, rp }, parallel_execution_context("force") );
      }
    }
#   endif
  };

  namespace TemplateHelper
  {
    template<class GridT> using OPERATOR_NAME = ::exaStamp::OPERATOR_NAME < GridT >;
  }

  POTENTIAL_REGISTER_INIT()
  {
    OperatorNodeFactory::instance()->register_factory( OPERATOR_NAME_STR , make_grid_variant_operator< TemplateHelper::OPERATOR_NAME > );
  }

}

#undef OPERATOR_NAME
#undef OPERATOR_NAME_STR

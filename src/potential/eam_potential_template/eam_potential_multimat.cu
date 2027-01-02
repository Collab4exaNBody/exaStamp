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


#include <exanb/core/grid.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exanb/core/particle_type_pair.h>
#include <exanb/core/domain.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <onika/log.h>
#include <onika/cpp_utils.h>

#include <exaStamp/potential/eam/eam_buffer.h>
#include <exaStamp/potential/eam/eam_yaml.h>
#include "potential.h"

#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exanb/compute/compute_cell_particle_pairs.h>
#include <exanb/compute/compute_cell_particles.h>
#include <onika/parallel/memset.h>

#ifdef USTAMP_POTENTIAL_EAM_MM // operator compiled only if potential is multimaterial

#include "eam_force_op_multimat.h"
#include "eam_ell.h"

#ifndef USTAMP_POTENTIAL_EAM_MM_INIT_TYPES
#define USTAMP_POTENTIAL_EAM_MM_INIT_TYPES(p,nt,pe) /**/
#endif

// avoids name conflicts in resulting dynamic libraries
#define POTENTIAL_REGISTER_INIT() _POTENTIAL_REGISTER_INIT( CONSTRUCTOR_FUNC_NAME )
#define CONSTRUCTOR_FUNC_NAME USTAMP_CONCAT(EamPotentialOperatorName,_init_multimat)
#define _POTENTIAL_REGISTER_INIT(name) CONSTRUCTOR_ATTRIB void MAKE_UNIQUE_NAME(name,_,__LINE__,ONIKA_CURRENT_PACKAGE_NAME) ()

namespace exaStamp
{
  using namespace exanb;

  class EamParameterInitName : public OperatorNode
  {  
    ADD_SLOT( USTAMP_POTENTIAL_PARMS, parameters       , OUTPUT , REQUIRED );
  public:
    inline void execute () override final {}
  };

  template<
    class GridT,
    class = AssertGridHasFields< GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type >
    >
  class EamPotentialOperatorName : public OperatorNode
  {  
    using CellParticles = typename GridT::CellParticles;

    using EamScratch = EamMultimatPotentialScratch< USTAMP_POTENTIAL_PARMS >;
    using StringVector = std::vector< std::string >;
    template<bool Sym,class CPLocksT> using SymRhoOp = PRIV_NAMESPACE_NAME::SymRhoOp<Sym,CPLocksT>;
    // per-particle virial: only if the grid has the field. On other grids (grid_flavor_multimat) it is neither computed nor stored
    static inline constexpr bool has_virial_field = GridHasField<GridT,field::_virial>::value;
    template<bool Sym,class CPLocksT, class VirFieldT> using SymForceOp = PRIV_NAMESPACE_NAME::SymForceOp<Sym,CPLocksT,VirFieldT,has_virial_field>;
    using Rho2EmbOp = PRIV_NAMESPACE_NAME::Rho2EmbOp;
    using ForceOpExt = PRIV_NAMESPACE_NAME::ForceOpExtStorage;
    using ForceOpEnergyExt = PRIV_NAMESPACE_NAME::ForceEnergyOpExtStorage;
    using RhoOpExtStorage = PRIV_NAMESPACE_NAME::RhoOpExtStorage;

    // attributes processed during computation
    static inline constexpr FieldSet< field::_type > cp_emb_fields_v{};
    static inline constexpr FieldSet< field::_ep , field::_type > cp_emb_fields_energy_v{};

    // ========= I/O slots =======================
    ADD_SLOT( ParticleSpecies       , species          , INPUT , REQUIRED );
    ADD_SLOT( USTAMP_POTENTIAL_PARMS, parameters       , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( StringVector          , types            , INPUT , StringVector{} , DocString{"Empty list means all types are used, otherwise list types handled by this potential"} );
    ADD_SLOT( double                , rcut             , INPUT );
    ADD_SLOT( double                , rcut_max         , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( double                , ghost_dist_max   , INPUT_OUTPUT , 0.0 );   
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors  , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( GridT                 , grid             , INPUT_OUTPUT );
    ADD_SLOT( Domain                , domain           , INPUT , REQUIRED );

    ADD_SLOT( bool                  , trigger_thermo_state, INPUT , OPTIONAL );
    ADD_SLOT( bool                  , compute_virial   , INPUT , false , DocString{"no effect, kept for existing inputs: the virial is computed with the energies, if the grid has a virial field"} );

    ADD_SLOT( bool                  , eam_rho      , INPUT , true );
    ADD_SLOT( bool                  , eam_rho2emb  , INPUT , true );
    ADD_SLOT( bool                  , eam_ghost    , INPUT , true );
    ADD_SLOT( bool                  , eam_force    , INPUT , true );
    ADD_SLOT( bool                  , eam_symmetry , INPUT , false );

    ADD_SLOT( GridParticleLocks     , particle_locks      , INPUT_OUTPUT , OPTIONAL , DocString{"particle spin locks"} );

    ADD_SLOT( EamScratch            , eam_scratch      , PRIVATE );

    // ELL path (eam_ell.h): full lists only, chunk size 1, no particle locks
    ADD_SLOT( bool                  , use_ell          , INPUT , true , DocString{"use the shared ELL neighbor list for the rho and force passes (full lists, chunk size 1)"} );
    ADD_SLOT( uint64_t              , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is rebuilt at every call"} );
    ADD_SLOT( bool                  , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( EllNeighborsCache     , ell_neighbors    , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );

    ADD_SLOT( double                , nbh_dist_lab     , INPUT , OPTIONAL , DocString{"distance of the neighbor lists"} );
    ADD_SLOT( bool                  , use_short_list   , INPUT , true , DocString{"ELL path: list of the neighbors within rcut + skin, when the neighbor lists are longer (other potentials with longer cutoffs)"} );

    EllBuffer< PRIV_NAMESPACE_NAME::EamEllPos > m_ell_pos;
    EllBuffer< double > m_ell_emb;
    PRIV_NAMESPACE_NAME::KernelTables m_kernel_tables;
  public:

    // Operator execution
    inline void execute () override final
    {
      //MeamPotential meam( *rcut, *parameters );
      *rcut_max = std::max( *rcut , *rcut_max );
      if( ( *eam_rho || *eam_force ) && *eam_ghost )
      {
        *ghost_dist_max = std::max( *ghost_dist_max , (*rcut) * 2.0 );
      }

      size_t n_cells = grid->number_of_cells();
      if( n_cells == 0 ) { return ; } // short cut to avoid errors in pre-initialization step

      bool log_energy = false;
      if( trigger_thermo_state.has_value() )
      {
        log_energy = *trigger_thermo_state ;
      }
      else
      {
        ldbg << "trigger_thermo_state missing " << std::endl;
      }

      const bool need_particle_locks = ( omp_get_max_threads() > 1 ) && ( *eam_symmetry ) ;
      const bool need_virial = log_energy && has_virial_field;

      ldbg << "EAM Multimat: rho="<<std::boolalpha<< *eam_rho
           <<" , rho2emb="<< *eam_rho 
           <<" , rho2emb="<< *eam_rho2emb 
           <<" , force="<< *eam_force
           <<" , ghost="<< *eam_ghost 
           <<" , sym="<< *eam_symmetry
           <<" , eflag="<< log_energy
           <<" , virflag="<<need_virial
           <<" , need_locks="<< need_particle_locks << std::endl;
      
      size_t n_species = species->size();
      size_t n_type_pairs = unique_pair_count( n_species );
      
      bool initialize_scratch = eam_scratch->m_pair_enabled.empty();
      if( initialize_scratch )
      {
        eam_scratch->m_pair_enabled.assign( n_type_pairs , false );
        for(size_t i=0;i<n_type_pairs;i++)
        {
          unsigned int a=0, b=0;
          pair_id_to_type_pair(i,a,b);
          const bool a_enabled = types->empty() || ( std::find( types->begin() , types->end() , species->at(a).name() ) != types->end() );
          const bool b_enabled = types->empty() || ( std::find( types->begin() , types->end() , species->at(b).name() ) != types->end() );
          eam_scratch->m_pair_enabled[i] = ( a_enabled && b_enabled );
        }
      }
      USTAMP_POTENTIAL_EAM_MM_INIT_TYPES( *parameters , n_species , eam_scratch->m_pair_enabled.data() );

      auto rho_emb_field = grid->field_accessor( field_rho_dEmb );
      auto * rho_emb_ptr = rho_emb_field.m_flat_array_ptr;

      auto c_rho_emb_field = grid->field_const_accessor( field_rho_dEmb );
      const auto * c_rho_emb_ptr = c_rho_emb_field.m_flat_array_ptr;

      if( *use_ell && ! *eam_symmetry && chunk_neighbors->m_chunk_size == 1 && chunk_neighbors->m_cell_stream.size() == n_cells )
      {
        if( domain->xform_is_identity() ) execute_ell( log_energy, NullXForm{}, rho_emb_field, rho_emb_ptr, c_rho_emb_ptr );
        else                              execute_ell( log_energy, LinearXForm{domain->xform()}, rho_emb_field, rho_emb_ptr, c_rho_emb_ptr );
        return;
      }

      // execute the 2 passes
      auto compute_eam_force = [&]( const auto& cp_xform , const auto& cp_locks , auto cp_emb_fields , auto force_buf )
      {
        using CPLocksT = std::remove_reference_t<decltype(cp_locks)>;
        // common bricks for both compute passes
        exanb::GridChunkNeighborsLightWeightIt<false> nbh_it{ *chunk_neighbors };
        exanb::GridChunkNeighborsLightWeightIt<true> nbh_it_sym{ *chunk_neighbors };
        ComputePairNullWeightIterator cp_weight {};
        const auto * __restrict__ c_particle_offset = grid->cell_particle_offset_data();

        // 1st pass (new) computes rho then emb, without compute buffer
        if( *eam_rho )
        {
          onika::parallel::parallel_memset( rho_emb_ptr , grid->number_of_particles() , 0.0 , parallel_execution_context() );

          auto rho_op_fields = make_field_tuple_from_field_set( FieldSet< field::_type >{} );
          auto rho_buf_factory = ComputePairBufferFactory< ComputePairBuffer2<false,false,RhoOpExtStorage> > {}; // make_empty_pair_buffer<RhoOpExtStorage>();
          if( *eam_symmetry )
          {
            auto rho_optional = make_compute_pair_optional_args( nbh_it_sym, cp_weight , cp_xform , cp_locks, ComputePairTrivialCellFiltering{}, ComputePairTrivialParticleFiltering{} );
            SymRhoOp<true,CPLocksT> rho_op { *parameters, eam_scratch->m_pair_enabled.data(), c_particle_offset, rho_emb_ptr, cp_locks };
            compute_cell_particle_pairs( *grid, *rcut, *eam_ghost, rho_optional, rho_buf_factory, rho_op, rho_op_fields, parallel_execution_context() );
          }
          else
          {
            auto rho_optional = make_compute_pair_optional_args( nbh_it, cp_weight , cp_xform , cp_locks, ComputePairTrivialCellFiltering{}, ComputePairTrivialParticleFiltering{} );
            SymRhoOp<false,CPLocksT> rho_op { *parameters, eam_scratch->m_pair_enabled.data(), c_particle_offset, rho_emb_ptr, cp_locks };
            compute_cell_particle_pairs( *grid, *rcut, *eam_ghost, rho_optional, rho_buf_factory, rho_op, rho_op_fields, parallel_execution_context() );
          }
        }
        
        if( *eam_rho2emb )
        {
          Rho2EmbOp rho2emb_op { *parameters , eam_scratch->m_pair_enabled.data() };
          auto rho2emb_op_fields = make_field_tuple_from_field_set( cp_emb_fields , rho_emb_field );
          compute_cell_particles( *grid , *eam_ghost , rho2emb_op , rho2emb_op_fields , parallel_execution_context() );
        }

        // 2nd pass parameters: compute final force using the emb term, only for non ghost particles (but reading EMB terms from neighbor particles)
        if( *eam_force )
        {
          using VirFieldT = decltype( grid->field_accessor(field::virial) );
          VirFieldT vir_field = {};
          if constexpr ( has_virial_field ) { vir_field = grid->field_accessor(field::virial); }
          auto cp_force_fields_v = onika::make_flat_tuple( grid->field_accessor(field::type) );
          
          if( *eam_symmetry )
          {
            auto force_optional = make_compute_pair_optional_args( nbh_it_sym, cp_weight , cp_xform , cp_locks );
            SymForceOp<true,CPLocksT,VirFieldT> force_op { *parameters, eam_scratch->m_pair_enabled.data(), c_particle_offset, c_rho_emb_ptr , cp_locks , vir_field };
            compute_cell_particle_pairs( *grid, *rcut, false, force_optional, force_buf, force_op, cp_force_fields_v, parallel_execution_context() );
          }
          else
          {
            auto force_optional = make_compute_pair_optional_args( nbh_it, cp_weight , cp_xform , cp_locks );
            SymForceOp<false,CPLocksT,VirFieldT> force_op { *parameters, eam_scratch->m_pair_enabled.data(), c_particle_offset, c_rho_emb_ptr, cp_locks , vir_field };
            compute_cell_particle_pairs( *grid, *rcut, false, force_optional, force_buf, force_op, cp_force_fields_v, parallel_execution_context() );
          }          
        }
      };

      if( need_particle_locks && ! particle_locks.has_value() )
      {
        fatal_error()<<"particle_locks is needed, but corresponding slot has no value" << std::endl;
      }
      
      auto compute_eam_xform_locks = [&](const auto& cp_xform, const auto& cp_locks)
      {
        if( log_energy ) compute_eam_force( cp_xform, cp_locks, cp_emb_fields_energy_v , ComputePairBufferFactory< ComputePairBuffer2<false,false,ForceOpEnergyExt> >{} );
        else             compute_eam_force( cp_xform, cp_locks, cp_emb_fields_v        , ComputePairBufferFactory< ComputePairBuffer2<false,false,ForceOpExt> >{} );
      };

      if( domain->xform_is_identity() )
      {
        if( need_particle_locks ) compute_eam_xform_locks( exanb::NullXForm{} , exanb::ComputePairOptionalLocks<true>{particle_locks->data()} );
        else                      compute_eam_xform_locks( exanb::NullXForm{} , exanb::ComputePairOptionalLocks<false>{} );
      }
      else
      {
        if( need_particle_locks ) compute_eam_xform_locks( exanb::LinearXForm{domain->xform()} , exanb::ComputePairOptionalLocks<true>{particle_locks->data()} );
        else                      compute_eam_xform_locks( exanb::LinearXForm{domain->xform()} , exanb::ComputePairOptionalLocks<false>{} );
      }

    }

  private:
    template<class XFormT, class RhoEmbFieldT>
    inline void execute_ell( bool log_energy, const XFormT& xform, const RhoEmbFieldT& rho_emb_field, double * rho_emb_ptr, const double * c_rho_emb_ptr )
    {
      using onika::parallel::block_parallel_for;
      using onika::parallel::ParallelExecutionSpace;
      const bool on_gpu = ( global_cuda_ctx() != nullptr ) && global_cuda_ctx()->has_devices();

      // ELL list after a neighbor list rebuild, all cells (rho is also computed for the ghosts)
      EllNeighbors & ell = ell_neighbors->state();
      const bool streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
      ell.update( *grid, *chunk_neighbors, chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr,
                  streams_on_gpu, 0, on_gpu, [this](){ return parallel_execution_context("nbh_build"); }, "eam_multimat_ell" );

      const size_t nall = grid->number_of_particles();
      const IJK dims = grid->dimension();
      const ssize_t gl = grid->ghost_layers();
      const size_t * offset = grid->cell_particle_offset_data();
      auto cells = grid->kernel_cells( on_gpu );
      using CellsT = decltype(cells);
      if( on_gpu ) grid->check_cells_are_gpu_addressable();
      m_ell_pos.reserve( nall , on_gpu );
      const ParallelExecutionSpace<3> all_cells = { {0,0,0} , {dims.i,dims.j,dims.k} };
      const ParallelExecutionSpace<3> inner_cells = { {gl,gl,gl} , {dims.i-gl,dims.j-gl,dims.k-gl} };
      const double rcut2 = (*rcut) * (*rcut);
      const uint8_t * pair_enabled = eam_scratch->m_pair_enabled.data();

      const auto parms = m_kernel_tables.kernel_parameters( *parameters , on_gpu , [this](){ return parallel_execution_context("eam_tables"); } );
      const uint32_t * nbh = ell.nbh();
      const uint32_t * count = ell.count();
      if( *eam_rho || *eam_force )
      {
        block_parallel_for( all_cells, PRIV_NAMESPACE_NAME::EamEllPackFunctor<CellsT>{ cells, offset, m_ell_pos.data(), dims }, parallel_execution_context("ell_pack") );

        // skin = list distance - longest cutoff
        const double short_dist = nbh_dist_lab.has_value() ? ( *rcut + *nbh_dist_lab - *rcut_max ) : 0.0;
        if( *use_short_list && chunk_neighbors_build_id.has_value() && nbh_dist_lab.has_value() && short_dist >= *rcut && short_dist < 0.95 * (*nbh_dist_lab) )
        {
          const EllShortList & sl = ell.short_list( short_dist, offset, nall, m_ell_pos.data(), xform, on_gpu, [this](){ return parallel_execution_context("ell_short_list"); } );
          nbh = sl.nbh();
          count = sl.count();
        }
      }

      if( *eam_rho )
      {
        onika::parallel::parallel_memset( rho_emb_ptr , nall , 0.0 , parallel_execution_context() );
        using F = PRIV_NAMESPACE_NAME::EamEllRhoFunctor<CellsT,XFormT>;
        block_parallel_for( *eam_ghost ? all_cells : inner_cells,
                            F{ parms, pair_enabled, cells, offset, m_ell_pos.data(), nbh, count, ell.stride(), dims, rcut2, xform, rho_emb_ptr },
                            parallel_execution_context("ell_rho") );
      }

      if( *eam_rho2emb )
      {
        Rho2EmbOp rho2emb_op { *parameters , pair_enabled };
        if( log_energy ) compute_cell_particles( *grid , *eam_ghost , rho2emb_op , make_field_tuple_from_field_set( cp_emb_fields_energy_v , rho_emb_field ) , parallel_execution_context() );
        else             compute_cell_particles( *grid , *eam_ghost , rho2emb_op , make_field_tuple_from_field_set( cp_emb_fields_v , rho_emb_field ) , parallel_execution_context() );
      }

      if( *eam_force )
      {
        // read for each neighbor: from device memory
        if( on_gpu ) c_rho_emb_ptr = ell_copy( m_ell_emb, c_rho_emb_ptr, nall, on_gpu, parallel_execution_context("ell_emb") );
        using VirFieldT = decltype( grid->field_accessor(field::virial) );
        VirFieldT vir_field = {};
        if constexpr ( has_virial_field ) { vir_field = grid->field_accessor(field::virial); }
        auto acc = grid->kernel_cells_accessor( on_gpu );
        using AccT = decltype(acc);
        if( log_energy )
        {
          using F = PRIV_NAMESPACE_NAME::EamEllForceFunctor<CellsT,XFormT,AccT,VirFieldT,true,has_virial_field>;
          block_parallel_for( inner_cells, F{ parms, pair_enabled, cells, offset, m_ell_pos.data(), nbh, count, ell.stride(), dims, rcut2, xform, c_rho_emb_ptr, acc, vir_field }, parallel_execution_context("ell_force") );
        }
        else
        {
          using F = PRIV_NAMESPACE_NAME::EamEllForceFunctor<CellsT,XFormT,AccT,VirFieldT,false,has_virial_field>;
          block_parallel_for( inner_cells, F{ parms, pair_enabled, cells, offset, m_ell_pos.data(), nbh, count, ell.stride(), dims, rcut2, xform, c_rho_emb_ptr, acc, vir_field }, parallel_execution_context("ell_force") );
        }
      }
    }

  };

  namespace PRIV_NAMESPACE_NAME
  {
    template<class GridT> using EamPotentialOperatorName  = ::exaStamp::EamPotentialOperatorName<GridT>;
  }

  // === register factories ===  
  //ONIKA_AUTORUN_INIT(eam_potential_multimat)
  POTENTIAL_REGISTER_INIT()
  {
    OperatorNodeFactory::instance()->register_factory( EamPotentialStr     , make_grid_variant_operator< PRIV_NAMESPACE_NAME::EamPotentialOperatorName > );    
    OperatorNodeFactory::instance()->register_factory( EamParameterInitStr , make_simple_operator< EamParameterInitName > );
  }

}

#endif // only compiled if potential supports multimaterial


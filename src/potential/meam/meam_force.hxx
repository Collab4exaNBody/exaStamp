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

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/ell_neighbors.h>
#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_launch.h>

#include <onika/cpp_utils.h>
#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>

#include "meam_parameters_yaml.h"
#include "meam_parameters_stream.h"
#include "meam_compute_func.h"

#include <type_traits>

#ifdef XSTAMP_MEAM_LJ_MULTIMAT
#include "meam_lj_compute_func.h"
#define MeamPotentialOperatorName meam_lj_force
#else
#define MeamPotentialOperatorName meam_force
#endif

#define MeamPotentialStr USTAMP_STR(MeamPotentialOperatorName)

#define MEAM_REGISTER_INIT() _MEAM_REGISTER_INIT( MEAM_CONSTRUCTOR_FUNC_NAME )
#define MEAM_CONSTRUCTOR_FUNC_NAME USTAMP_CONCAT(MeamPotentialOperatorName,_init)
#define _MEAM_REGISTER_INIT(name) CONSTRUCTOR_ATTRIB void MAKE_UNIQUE_NAME(name,_,__LINE__,ONIKA_CURRENT_PACKAGE_NAME) ()

namespace exaStamp
{
  using namespace exanb;

  template<class GridT, class = AssertGridHasFields< GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type > >
  class MeamPotentialOperatorName : public OperatorNode
  {
    // ========= I/O slots =======================
    ADD_SLOT( MeamParameters            , parameters      , INPUT        , REQUIRED , DocString{"set of MEAM parameters"} );
    ADD_SLOT( double                    , rcut            , INPUT        , REQUIRED , DocString{"base rcut"} );
    ADD_SLOT( double                    , rcut_max        , INPUT_OUTPUT , 0.0      , DocString{"maximum rcut among all potentials"} );
    ADD_SLOT( double                    , ghost_dist_max  , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( bool                      , ghost           , INPUT , true , DocString{"true: ghost atoms compute their energy too, no communication after. false: forces are added to the ghost atoms, to be sent back to their owners (config_update_symmetric_forces.msp): half the ghost layer, faster"} );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( EllNeighborsCache         , ell_neighbors   , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT , REQUIRED , DocString{"particle grid"} );
    ADD_SLOT( Domain                    , domain          , INPUT        , REQUIRED , DocString{"Domain description, including deformation box"} );
    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"the per-atom virial is computed only when true; always computed if absent"} );
#   ifdef XSTAMP_MEAM_LJ_MULTIMAT
    ADD_SLOT( ParticleSpecies           , species         , INPUT        , REQUIRED );
    ADD_SLOT( std::string               , meam_type       , INPUT        , REQUIRED , DocString{"'Sees' only particles of this type for the MEAM part"} );
    ADD_SLOT( UserMeamLJParameters      , lj_parameters   , INPUT        , REQUIRED , DocString{"LJ parameters for non-MEAM types"} );
    ADD_SLOT( onika::memory::CudaMMVector<MeamLJParms> , lj_parms , PRIVATE );
#   endif
    ADD_SLOT( MeamWork                  , meam_work       , INPUT_OUTPUT , MeamWork{} , DocString{"work arrays"} );
    // ===========================================

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
        MEAM (Modified Embedded Atom Model) potential for one element, with exponential screening.
        Each atom computes its energy and adds the gradient of this energy to itself and to its neighbors.
        ghost: true  : ghost layer of 2 rcut, no communication after the forces.
        ghost: false : ghost layer of rcut, forces of the ghost atoms to be sent back to their owners.
        )EOF";
    }

    inline void execute () override final
    {
      const MeamPotential meam( *rcut, *parameters );
      double compute_rcut = meam.p.Rcut;
      *ghost_dist_max = std::max( *ghost_dist_max , meam.p.Rcut * ( *ghost ? 2.0 : 1.0 ) );
#     ifdef XSTAMP_MEAM_LJ_MULTIMAT
      for(const auto & ljp : *lj_parameters)
      {
        compute_rcut = std::max( compute_rcut , ljp.rcut );
        *ghost_dist_max = std::max( *ghost_dist_max , ljp.rcut );
      }
#     endif
      *rcut_max = std::max( compute_rcut , *rcut_max );
      ldbg << MeamPotentialStr << " : rcut="<<meam.p.Rcut<<" , compute_rcut="<<compute_rcut<<", rcut_max="<<(*rcut_max) << std::endl;

      if( grid->number_of_cells() == 0 ) { return ; }
      if( chunk_neighbors->number_of_cells() != grid->number_of_cells() ) fatal_error() << MeamPotentialStr << ": neighbor list / grid mismatch" << std::endl;

      int mtype = -1;                                   // all the atoms
#     ifdef XSTAMP_MEAM_LJ_MULTIMAT
      auto find_type_id = [this](const std::string& name) -> int
        {
          for(size_t i=0;i<species->size();i++) if( species->at(i).name() == name ) return int(i);
          fatal_error() << "MEAM/LJ: type '"<< name << "' not found in species" << std::endl;
          return -1;
        };
      mtype = find_type_id( *meam_type );
      if( lj_parms->empty() )
      {
        lj_parms->assign( unique_pair_count(species->size()) , MeamLJParms{} );
        for(const auto & ljp : *lj_parameters)
        {
          (*lj_parms)[ unique_pair_id( find_type_id(ljp.type_a) , find_type_id(ljp.type_b) ) ] = ljp.lj;
          ldbg << "MEAM/LJ: add LJ pair "<<ljp.type_a<<"/"<<ljp.type_b<<" : rcut="<<ljp.rcut<<", rcut2="<<ljp.lj.rcut2<<", ecut="<<ljp.lj.ecut<< std::endl;
        }
      }
#     endif

      static constexpr bool has_virial_field = GridHasField<GridT,field::_virial>::value;
      if( has_virial_field && ( trigger_thermo_state.has_value() ? *trigger_thermo_state : true ) )
        compute( meam, mtype, std::bool_constant<has_virial_field>{} );
      else
        compute( meam, mtype, std::false_type{} );
    }

  private:
    template<bool HasVirial>
    inline void compute( const MeamPotential& meam, int mtype, std::bool_constant<HasVirial> )
    {
      using CellsT = std::remove_pointer_t< decltype( grid->cells() ) >;
      const reactive::OnikaLauncher< std::remove_reference_t<decltype(*this)> > pec{ this };
      MeamWork& wk = *meam_work;
      const bool gpu = pec.gpu();

      // ---- flat arrays ----
      reactive::build_atom_cell_map( *grid, wk.cell_of, pec );
      const size_t n = grid->number_of_particles();
      const size_t na = std::max( n , size_t(1) );
      const size_t* poff = grid->cell_particle_offset_data();
      reactive::grow_device( wk.x, 4*na ); reactive::grow_device( wk.f, 3*na ); reactive::grow_device( wk.ep, na );
      if constexpr ( HasVirial ) reactive::grow_device( wk.virial, 9*na );
      double* virial = HasVirial ? wk.virial.data() : nullptr;
      pec.flat( n , MeamGatherFunctor<CellsT>{ grid->kernel_cells( gpu, false ), poff, wk.cell_of.data(), domain->xform(), domain->xform_is_identity(),
                                               wk.x.data(), wk.f.data(), wk.ep.data(), virial } , "meam_gather" );

      // ---- neighbors ----
      MeamCandidates cand;
      cand.dims = grid->dimension(); cand.poff = poff; cand.cell_of = wk.cell_of.data();
      if( chunk_neighbors->m_chunk_size == 1 )
      {
        auto & ell = ell_neighbors->state();
        ell.update( *grid, *chunk_neighbors, chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr,
                    chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu, 0, gpu, [this](){ return parallel_execution_context("meam_ell"); }, MeamPotentialStr );
        if( ell.stride() != n ) fatal_error() << MeamPotentialStr << ": ELL list of " << ell.stride() << " atoms for " << n << std::endl;
        cand.nbh = ell.nbh(); cand.count = ell.count(); cand.stride = ell.stride();
      }
      else { cand.streams = chunk_neighbors->data(); cand.chunk_size = chunk_neighbors->m_chunk_size; }

      const MeamOwnedCells owned{ grid->dimension(), ssize_t( grid->ghost_layers() ) };
      wk.neighbors.with_forces = wk.neighbors.with_forces || HasVirial;
      bool complete = false;
      for(int pass=0; pass<2 && !complete; pass++)
      {
        const MeamNeighborsEmit emit = wk.neighbors.make_emit( n, gpu );
        pec.flat( n , MeamNeighborsFunctor{ cand, owned, *ghost, wk.x.data(), meam.Rcut2, mtype, emit } , "meam_neighbors" );
        complete = wk.neighbors.complete();
        if( !complete ) wk.neighbors.cap = wk.neighbors.longest() + wk.neighbors.longest() / 8 + 8;
      }
      if( !complete ) fatal_error() << MeamPotentialStr << ": neighbor rows over capacity after growing them to " << wk.neighbors.cap << std::endl;

      // ---- energies and forces ----
      pec.flat( n , MeamForceComputeFunctor<HasVirial>{ meam, wk.neighbors.view, wk.f.data(), wk.ep.data(), virial } , "meam_force" );
#     ifdef XSTAMP_MEAM_LJ_MULTIMAT
      pec.flat( n , MeamLJPairFunctor<HasVirial>{ cand, owned, wk.x.data(), mtype, lj_parms->data(), wk.f.data(), wk.ep.data(), virial } , "meam_lj_pairs" );
#     endif
      pec.flat( n , MeamScatterFunctor<CellsT,HasVirial>{ grid->kernel_cells( gpu ), poff, wk.cell_of.data(), owned, ! *ghost, wk.f.data(), wk.ep.data(), virial } , "meam_scatter" );
    }
  };

  namespace tplhelper
  {
    template<class GridT> using MeamPotentialOperatorName = ::exaStamp::MeamPotentialOperatorName<GridT>;
  }

  // === register factories ===  
  MEAM_REGISTER_INIT()
  {
    OperatorNodeFactory::instance()->register_factory( MeamPotentialStr , make_grid_variant_operator< tplhelper::MeamPotentialOperatorName > );
  }

}


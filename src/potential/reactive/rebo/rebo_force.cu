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

// rebo_force: REBO energy and forces on the reactive bond list (see include/rebo_kernels.h):
//
//   init_parameters:      [ species, rebo_init: { parameters: { potential_file: CH.rebo } } ]
//   compute_force_prolog: [ zero_force_energy: { ghost: true } ]
//   compute_force:        [ rebo_force ]
//   compute_force_epilog: [ update_force_energy_from_ghost, force_to_accel ]
//
// (update_virial_force_energy_from_ghost with a virial field). rebo_init sets the neighbor list to rcmax and the
// ghost layer to 3 rcmax. Species are mapped onto the REBO elements by name (C, H; FFname if set);
// other species do not interact through REBO.

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/unit_system.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>

#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_atoms.h>
#include <exaStamp/reactive/reactive_launch.h>

#include "rebo_params.h"
#include "rebo_kernels.h"

#include <mpi.h>
#include <iomanip>
#include <type_traits>

namespace exaStamp
{
  using namespace exanb;

  template<class GridT, class = AssertGridHasFields< GridT, field::_type, field::_id, field::_ep, field::_fx, field::_fy, field::_fz > >
  class ReboForce : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi             , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT , REQUIRED );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( ParticleSpecies           , species         , INPUT , REQUIRED );
    ADD_SLOT( ReboParams                , parameters      , INPUT , REQUIRED , DocString{"REBO parameters (rebo_init)"} );
    ADD_SLOT( double                    , ghost_dist_max  , INPUT , 0.0 );
    ADD_SLOT( bool                      , mixed_precision , INPUT , false , DocString{"evaluate the g(cos) splines in float"} );
    ADD_SLOT( bool                      , print_energy    , INPUT , false , DocString{"print the total REBO energy (eV)"} );
    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"the per-atom virial is computed only when true (thermo, dump, restart, ... due at this step); always computed if absent"} );
    ADD_SLOT( rebo::ReboWork            , rebo_work       , INPUT_OUTPUT , rebo::ReboWork{} , DocString{"work arrays (one set for all the instances of the operator)"} );
    ADD_SLOT( bool                      , use_ell         , INPUT , true , DocString{"bond candidates from the shared ELL list (decoded once per neighbor list build) instead of the chunk streams at every call; same bonds. Needs chunk size 1, else the streams are used"} );
    ADD_SLOT( bool                      , bond_sublist    , INPUT , true , DocString{"with the ELL list: candidates within max(rcmax) + rcut_inc, kept from one neighbor list build to the next (same bonds, fewer candidates). Needs rcut_inc and chunk_neighbors_build_id"} );
    ADD_SLOT( double                    , rcut_inc        , INPUT , OPTIONAL , DocString{"neighbor list skin (the bond sub-list radius adds it)"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( EllNeighborsCache         , ell_neighbors   , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );

    // device arrays: grown with a prefetch (managed memory, MI250X: no page faults in the kernels)
    template<class T> static inline void grow(onika::memory::CudaMMVector<T>& v, size_t n) { reactive::grow_device( v, n ); }

  public:
    inline void execute() override final
    {
      if( grid->number_of_cells() == 0 ) return;
      const reactive::OnikaLauncher<ReboForce> pec{ this };
      rebo::ReboWork& wk = *rebo_work;

      // parameters and species -> REBO types (C 0, H 1)
      wk.params.assign( 1, ReboParamsRO{ *parameters } );
      const ReboParamsRO* P = wk.params.data();
      double rcmax_max = 0.0;
      for(int a=0;a<2;a++) for(int b=0;b<2;b++) rcmax_max = std::max( rcmax_max , P->rcmax[a][b] );
      if( *ghost_dist_max < 3.0 * rcmax_max * ( 1.0 - 1.0e-12 ) )
        fatal_error() << "rebo_force: ghost layer " << *ghost_dist_max << " < 3 rcmax = " << 3.0 * rcmax_max << ", set by rebo_init" << std::endl;
      std::vector<int> sp_type( species->size(), -1 );
      for(size_t s=0;s<species->size();s++)
      {
        const std::string ff = species->at(s).FFname();
        const std::string el = ff.empty() ? species->at(s).name() : ff;
        if( el == "C" ) sp_type[s] = 0; else if( el == "H" ) sp_type[s] = 1;
      }

      reactive::BondListOptions opt;
      if( *use_ell && chunk_neighbors->m_chunk_size == 1 )
      {
        opt.ell = & ell_neighbors->state();
        opt.ell_build_id = chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr;
        opt.ell_streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
        if( *bond_sublist && opt.ell_build_id != nullptr && rcut_inc.has_value() && *rcut_inc >= 0.0 )
        {
          opt.sub = &wk.bond_sub;
          opt.sub_radius = rcmax_max + *rcut_inc;
        }
      }
      ldbg << "rebo_force: bond candidates from " << ( opt.ell == nullptr ? "the chunk streams" : ( opt.sub != nullptr ? "an ELL sub-list" : "the ELL list" ) ) << std::endl;
      reactive::build_bond_list( *grid, *chunk_neighbors, *domain, sp_type, rebo::KeepReboBond{ P }, wk.bonds, pec, opt );
      const size_t n = grid->number_of_particles();
      const size_t na = std::max( n , size_t(1) );
      const size_t nb = std::max( size_t(wk.bonds.nbonds) , size_t(1) );
      grow( wk.x, 3*na ); grow( wk.f, 3*na ); grow( wk.tag, na ); grow( wk.local, na ); grow( wk.eatom, na );
      for( auto* a : { &wk.nC, &wk.nH, &wk.conj, &wk.CdN } ) grow( *a, na );
      for( auto* a : { &wk.w, &wk.dw, &wk.r, &wk.SpN, &wk.dSpN, &wk.Cw } ) grow( *a, nb );
      grow( wk.pairs, 2*nb );

      rebo::ReboView v;
      v.n = int( n ); v.P = P;
      v.type = wk.bonds.type.data(); v.first = wk.bonds.offset.data(); v.nbr = wk.bonds.j.data(); v.rev = wk.bonds.rev.data();
      v.x = wk.x.data(); v.tag = wk.tag.data(); v.local = wk.local.data(); v.f = wk.f.data(); v.eatom = wk.eatom.data();
      v.nC = wk.nC.data(); v.nH = wk.nH.data(); v.conj = wk.conj.data(); v.CdN = wk.CdN.data();
      v.w = wk.w.data(); v.dw = wk.dw.data(); v.r = wk.r.data(); v.SpN = wk.SpN.data(); v.dSpN = wk.dSpN.data(); v.Cw = wk.Cw.data();

      reactive::GatherAtomsFunctor<typename GridT::CellParticles> ga;
      ga.cells = grid->kernel_cells( pec.gpu(), false ); ga.poff = grid->cell_particle_offset_data(); ga.dims = grid->dimension(); ga.gl = grid->ghost_layers();
      ga.xform = domain->xform(); ga.identity = domain->xform_is_identity();
      ga.x = wk.x.data(); ga.tag = wk.tag.data(); ga.local = wk.local.data(); ga.f = wk.f.data(); ga.eatom = wk.eatom.data();
      pec.flat( n , reactive::GatherAtomFunctor<typename GridT::CellParticles>{ ga, wk.bonds.cell_of.data() } , "rebo_gather" );

      pec.flat( n , rebo::ReboPrepFunctor{ v } , "rebo_prep" );
      pec.flat( n , rebo::ReboConjFunctor{ v } , "rebo_conj" );
      onika::memory::CudaMMVector<double> etot;
      double* eptr = nullptr;
      if( *print_energy ) { etot.assign( 1, 0.0 ); eptr = etot.data(); }
      if( *mixed_precision ) rebo::rebo_bonds<float>( v, wk, eptr, pec );
      else                   rebo::rebo_bonds<double>( v, wk, eptr, pec );
      pec.flat( n , rebo::ReboBondForceFunctor{ v } , "rebo_bond_force" );

      static constexpr bool has_virial = GridHasField<GridT, field::_virial>::value;
      auto scatter = [&]( auto with_virial )
      {
        reactive::ScatterAtomsFunctor<typename GridT::CellParticles, decltype(with_virial)::value> sc;
        sc.cells = grid->kernel_cells( pec.gpu() ); sc.poff = grid->cell_particle_offset_data(); sc.f = wk.f.data(); sc.eatom = wk.eatom.data(); sc.x = wk.x.data();
        sc.conv = EXASTAMP_CONST_QUANTITY( 1.0 * eV );
        pec.flat( n , reactive::ScatterAtomFunctor<typename GridT::CellParticles, decltype(with_virial)::value>{ sc, wk.bonds.cell_of.data() } , "rebo_scatter" );
      };
      if( trigger_thermo_state.has_value() ? *trigger_thermo_state : true ) scatter( std::bool_constant<has_virial>{} );
      else scatter( std::false_type{} );

      if( *print_energy )
      {
        double e = etot[0], eg = 0.0;
        MPI_Allreduce( &e, &eg, 1, MPI_DOUBLE, MPI_SUM, *mpi );
        lout << std::setprecision(12) << "REBO energy (eV) = " << eg << " , bonds = " << wk.bonds.nbonds << std::endl;
      }
    }
  };

  template<class GridT> using ReboForceTmpl = ReboForce<GridT>;

  ONIKA_AUTORUN_INIT(rebo_force)
  {
    OperatorNodeFactory::instance()->register_factory( "rebo_force", make_grid_variant_operator<ReboForceTmpl> );
  }
}

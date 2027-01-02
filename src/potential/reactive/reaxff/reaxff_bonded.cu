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

// reaxff_bonded: ReaxFF bond-order dependent terms (reaxff_bonded_kernels.h). Writes forces on owned and ghost atoms:
//
//   compute_force_prolog: [ zero_force_energy: { ghost: true } ]
//   compute_force:        [ reaxff_nonbonded, reaxff_bonded ]
//   compute_force_epilog: [ update_force_energy_from_ghost, force_to_accel ]
//
// Ghost layer: max(nonbonded, hbond, bond) cutoffs (set by reaxff_init).

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/unit_system.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>

#include <exaStamp/reactive/reaxff_params.h>
#include <exaStamp/reactive/reaxff_bonded_kernels.h>
#include <exaStamp/reactive/reaxff_torsion_list.h>
#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_launch.h>

#include <mpi.h>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <type_traits>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  template<class GridT, class = AssertGridHasFields< GridT, field::_type, field::_id, field::_ep, field::_fx, field::_fy, field::_fz > >
  class ReaxFFBonded : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi             , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT , REQUIRED );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( reaxff::ReaxFFContext     , reaxff          , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( bool                      , print_energies  , INPUT , false , DocString{"print the energy terms (kcal/mol)"} );
    ADD_SLOT( long                      , timestep        , INPUT , 0 );
    ADD_SLOT( reaxff::ReaxFFWork        , reaxff_work     , INPUT_OUTPUT , reaxff::ReaxFFWork{} , DocString{"bond orders of the last evaluation, read by the bond analysis operators (reaxff_bonds_dump, reaxff_bond_graph)"} );
    ADD_SLOT( bool                      , use_ell         , INPUT , true , DocString{"pair candidates from the shared ELL list (decoded once per neighbor list build) instead of the chunk streams at every call; needs chunk size 1, else the streams are used"} );
    ADD_SLOT( bool                      , bond_sublist    , INPUT , true , DocString{"with the ELL list: bonds and hydrogen bonds from the ELL candidates within max(bond_cut, hbond_cut) + rcut_inc, kept from one neighbor list build to the next (same lists, fewer candidates). Needs rcut_inc and chunk_neighbors_build_id"} );
    ADD_SLOT( double                    , rcut_inc        , INPUT , OPTIONAL , DocString{"neighbor list skin (the bond sub-list radius adds it)"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( EllNeighborsCache         , ell_neighbors   , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );

    ADD_SLOT( std::string               , torsion_mode    , INPUT , std::string("bond") , DocString{"torsion kernel: bond (list of the central bonds, one thread each), quad (list of the quadruples) or atom (no list). Same results to rounding"} );
    ADD_SLOT( bool                      , bond_mask       , INPUT , true , DocString{"with bond_sublist: the bond list fill pass only reads the candidates kept by the count pass (same lists)"} );
    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"the per-atom virial is computed only when true (thermo, dump, restart, ... due at this step); always computed if absent"} );
    ADD_SLOT( reaxff::TorsionWork       , torsion_work    , PRIVATE );
    ADD_SLOT( onika::memory::CudaMMVector<uint64_t> , bond_masks , PRIVATE );

    template<class T> static inline void grow(onika::memory::CudaMMVector<T>& v, size_t n) { reactive::grow_device( v, n ); }

    // REAXFF_TORSION_CHECK=N: the first N calls evaluate the torsions with TorsionFunctor too and print the largest
    // difference of every output (after the word reaxff_check), relative to its largest torsion contribution
    template<class LaunchT>
    inline void torsion( const reaxff::WorkView& w, const reaxff::ReaxFFParamsRO* P, reaxff::ReaxFFWork& wk, const LaunchT& pec )
    {
      const std::string& mode = *torsion_mode;
      if( mode != "quad" && mode != "bond" && mode != "atom" ) fatal_error() << "reaxff_bonded: torsion_mode must be quad, bond or atom, got " << mode << std::endl;
      size_t entries = 0;
      auto run = [&]()
      {
        if( mode == "atom" ) { pec.flat( w.n , reaxff::TorsionFunctor{ w, P } , "reaxff_torsion" ); return; }
        entries = reaxff::torsion_from_list( w, P, mode == "bond", *torsion_work, pec );
        ldbg << pathname() << ": torsion list of " << entries << ( mode == "bond" ? " central bonds" : " quadruples" ) << std::endl;
      };
      static const long ncheck = std::getenv( "REAXFF_TORSION_CHECK" ) != nullptr ? std::atol( std::getenv( "REAXFF_TORSION_CHECK" ) ) : 0;
      static long ncall = 0;
      if( ncall >= ncheck ) { run(); return; }
      ++ ncall;
      auto sync = [&]()
      {
#       ifdef ONIKA_CUDA_VERSION
        if( pec.gpu() ) ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() );
#       endif
      };
      const size_t n = w.n, nb = size_t( wk.bonds.nbonds );
      struct Out { const char* name; double* v; size_t n; std::vector<double> base, ref; };
      std::vector<Out> outs = { { "force", w.f, 3*n, {}, {} }, { "energy", w.eatom, n, {}, {} }, { "CdDelta", w.CdDelta, n, {}, {} },
                                { "Cdbo", w.Cdbo, nb, {}, {} }, { "Cdbopi", w.Cdbopi, nb, {}, {} } };
      // from zero, so that both kernels round the same sums
      sync(); for( auto& o : outs ) { o.base.assign( o.v, o.v + o.n ); std::fill( o.v, o.v + o.n, 0.0 ); }
      pec.flat( n , reaxff::TorsionFunctor{ w, P } , "reaxff_torsion_ref" );
      sync(); for( auto& o : outs ) { o.ref.assign( o.v, o.v + o.n ); std::fill( o.v, o.v + o.n, 0.0 ); }
      double eref[2] = { 0.0, 0.0 };
      if( w.eterms != nullptr ) { eref[0] = w.eterms[reaxff::E_TOR]; eref[1] = w.eterms[reaxff::E_CON]; w.eterms[reaxff::E_TOR] = w.eterms[reaxff::E_CON] = 0.0; }
      run();
      sync();
      for( auto& o : outs )
      {
        double d = 0.0, m = 0.0; bool finite = true;
        for(size_t k=0;k<o.n;k++)
        {
          finite = finite && std::isfinite( o.v[k] );
          d = std::max( d , std::fabs( o.v[k] - o.ref[k] ) ); m = std::max( m , std::fabs( o.ref[k] ) );
          o.v[k] += o.base[k];
        }
        lout << "reaxff_check " << o.name << " difference " << d << " largest " << m << ( finite ? "" : " NOT_FINITE" ) << std::endl;
      }
      lout << "reaxff_torsion_mode " << mode << " , list entries " << entries << " , owned and ghost atoms " << n << std::endl;
      if( w.eterms != nullptr ) lout << "reaxff_check eterms difference " << std::fabs( eref[0] - w.eterms[reaxff::E_TOR] ) + std::fabs( eref[1] - w.eterms[reaxff::E_CON] )
                                     << " largest " << std::fabs( eref[0] ) + std::fabs( eref[1] ) << std::endl;
    }

    // bond list options with the ELL candidates of the shared list when enabled and possible
    inline reactive::BondListOptions bond_list_options( bool reverse, bool owned_rows_only )
    {
      reactive::BondListOptions o; o.reverse = reverse; o.owned_rows_only = owned_rows_only;
      if( *use_ell && chunk_neighbors->m_chunk_size == 1 )
      {
        o.ell = & ell_neighbors->state();
        o.ell_build_id = chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr;
        o.ell_streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
      }
      ldbg << pathname() << ": pair candidates from " << ( o.ell != nullptr ? "the ELL list" : "the chunk streams" ) << " (chunk size "
           << chunk_neighbors->m_chunk_size << ", build id " << ( chunk_neighbors_build_id.has_value() ? "present" : "absent" ) << ")" << std::endl;
      return o;
    }

  public:
    inline void execute() override final
    {
      if( grid->number_of_cells() == 0 ) return;
      reaxff::ReaxFFContext& ctx = *reaxff;
      if( ! ctx.initialized ) fatal_error() << "reaxff_bonded: reaxff_init has not been run" << std::endl;
      const reactive::OnikaLauncher<ReaxFFBonded> pec{ this };
      const reaxff::ReaxFFParamsRO* P = ctx.ro();
      reaxff::ReaxFFWork& wk = *reaxff_work;

      // bonds: r <= bond_cut and BO' >= bo_cut, owned and ghost atoms
      // and hydrogen bonds: both lists from one pass over the ELL candidates (two passes over the streams otherwise)
      const double band_key[3] = { P->bo_cut, P->bond_cut, double( P->tapered ) };
      if( wk.bo_band_for != P || wk.bo_band.size() != 2 * size_t(P->nt) * size_t(P->nt) || ! std::equal( band_key, band_key + 3, wk.bo_band_key ) )
      {
        reaxff::bond_distance_band( P, wk.bo_band );
        wk.bo_band_for = P; std::copy( band_key, band_key + 3, wk.bo_band_key );
        for(int ti=0;ti<P->nt;ti++) for(int tj=0;tj<P->nt;tj++)
          ldbg << "reaxff_bonded: bond band " << ti << "-" << tj << " : r^2 in [" << wk.bo_band[2*(ti*P->nt+tj)] << " , " << wk.bo_band[2*(ti*P->nt+tj)+1] << "]" << std::endl;
      }
      reactive::BondListOptions bonds_opt = bond_list_options( true, false );
      if( *bond_sublist && bonds_opt.ell != nullptr && bonds_opt.ell_build_id != nullptr && rcut_inc.has_value() && *rcut_inc >= 0.0 )
      {
        bonds_opt.sub = &wk.bond_sub;
        bonds_opt.sub_radius = std::max( P->bond_cut, P->hbond_cut ) + *rcut_inc;
        if( *bond_mask ) bonds_opt.mask = & *bond_masks;
        ldbg << pathname() << ": bond candidates within " << bonds_opt.sub_radius << " (sub-list of the ELL list)" << std::endl;
      }
      reactive::build_bond_lists2( *grid, *chunk_neighbors, *domain, ctx.species_type, reaxff::KeepBond{ P, wk.bo_band.data() }, wk.bonds,
                                   reaxff::KeepHBond{ P }, wk.hbonds, pec, bonds_opt );
      const size_t n = grid->number_of_particles();
      const size_t nb = std::max( size_t(wk.bonds.nbonds) , size_t(1) );
      const size_t na = std::max( n , size_t(1) );

      grow( wk.x, 3*na ); grow( wk.tag, na ); grow( wk.local, na ); grow( wk.f, 3*na ); grow( wk.eatom, na );
      for( auto* v : { &wk.total_bo, &wk.Deltap, &wk.Deltap_boc, &wk.Delta, &wk.Delta_boc, &wk.Delta_lp, &wk.dDelta_lp, &wk.Delta_lp_temp, &wk.CdDelta } ) grow( *v, na );
      grow( wk.dDeltap_self, 3*na ); grow( wk.sum_ovun, 3*na );
      for( auto* v : { &wk.BO, &wk.BO_s, &wk.BO_pi, &wk.BO_pi2, &wk.dBOp, &wk.dln_BOp_pi, &wk.dln_BOp_pi2,
                       &wk.C1dbo, &wk.C2dbo, &wk.C3dbo, &wk.C1dbopi, &wk.C2dbopi, &wk.C3dbopi, &wk.C4dbopi,
                       &wk.C1dbopi2, &wk.C2dbopi2, &wk.C3dbopi2, &wk.C4dbopi2, &wk.Cdbo, &wk.Cdbopi, &wk.Cdbopi2 } ) grow( *v, nb );
      wk.eterms.assign( reaxff::N_BONDED_TERMS, 0.0 );

      reaxff::WorkView w;
      w.n = int( n );
      w.type = wk.bonds.type.data(); w.bo_first = wk.bonds.offset.data(); w.bo_list = wk.bonds.j.data(); w.bo_rev = wk.bonds.rev.data();
      w.hb_first = wk.hbonds.offset.data(); w.hb_list = wk.hbonds.j.data();
      w.x = wk.x.data(); w.tag = wk.tag.data(); w.local = wk.local.data(); w.f = wk.f.data(); w.eatom = wk.eatom.data();
      w.total_bo = wk.total_bo.data(); w.Deltap = wk.Deltap.data(); w.Deltap_boc = wk.Deltap_boc.data(); w.Delta = wk.Delta.data();
      w.Delta_boc = wk.Delta_boc.data(); w.Delta_lp = wk.Delta_lp.data(); w.dDelta_lp = wk.dDelta_lp.data();
      w.Delta_lp_temp = wk.Delta_lp_temp.data(); w.CdDelta = wk.CdDelta.data(); w.dDeltap_self = wk.dDeltap_self.data(); w.sum_ovun = wk.sum_ovun.data();
      w.BO = wk.BO.data(); w.BO_s = wk.BO_s.data(); w.BO_pi = wk.BO_pi.data(); w.BO_pi2 = wk.BO_pi2.data(); w.dBOp = wk.dBOp.data();
      w.dln_BOp_pi = wk.dln_BOp_pi.data(); w.dln_BOp_pi2 = wk.dln_BOp_pi2.data();
      w.C1dbo = wk.C1dbo.data(); w.C2dbo = wk.C2dbo.data(); w.C3dbo = wk.C3dbo.data();
      w.C1dbopi = wk.C1dbopi.data(); w.C2dbopi = wk.C2dbopi.data(); w.C3dbopi = wk.C3dbopi.data(); w.C4dbopi = wk.C4dbopi.data();
      w.C1dbopi2 = wk.C1dbopi2.data(); w.C2dbopi2 = wk.C2dbopi2.data(); w.C3dbopi2 = wk.C3dbopi2.data(); w.C4dbopi2 = wk.C4dbopi2.data();
      w.Cdbo = wk.Cdbo.data(); w.Cdbopi = wk.Cdbopi.data(); w.Cdbopi2 = wk.Cdbopi2.data();
      w.eterms = *print_energies ? wk.eterms.data() : nullptr;

      // flat atoms
      reaxff::GatherAtomsFunctor<typename GridT::CellParticles> ga;
      ga.cells = grid->kernel_cells( pec.gpu(), false ); ga.poff = grid->cell_particle_offset_data(); ga.dims = grid->dimension(); ga.gl = grid->ghost_layers();
      ga.xform = domain->xform(); ga.identity = domain->xform_is_identity();
      ga.x = wk.x.data(); ga.tag = wk.tag.data(); ga.local = wk.local.data(); ga.f = wk.f.data(); ga.eatom = wk.eatom.data();
      pec.flat( n , reactive::GatherAtomFunctor<typename GridT::CellParticles>{ ga, wk.bonds.cell_of.data() } , "reaxff_gather" );

      // bond orders (all atoms)
      pec.flat( n , reaxff::UncorrectedBondOrderFunctor{ w, P } , "reaxff_bo_uncorrected" );
      pec.flat( n , reaxff::DeltaPrimeFunctor{ w, P } , "reaxff_delta_prime" );
      pec.flat( n , reaxff::CorrectedBondOrderFunctor{ w, P } , "reaxff_bo_corrected" );
      pec.flat( n , reaxff::CoordinationFunctor{ w, P } , "reaxff_coordination" );

      // energies, dE/dBO, dE/dDelta (owned atoms)
      pec.flat( n , reaxff::BondEnergyFunctor{ w, P } , "reaxff_bond_energy" );
      pec.flat( n , reaxff::OverUnderSumsFunctor{ w, P } , "reaxff_over_under_sums" );
      pec.flat( n , reaxff::CoordinationEnergyFunctor{ w, P } , "reaxff_coordination_energy" );
      pec.flat( n , reaxff::ValenceAngleFunctor{ w, P } , "reaxff_valence_angle" );
      torsion( w, P, wk, pec );
      pec.flat( n , reaxff::HydrogenBondFunctor{ w, P } , "reaxff_hbond" );

      // dE/dBO to forces (all atoms)
      pec.flat( n , reaxff::ReverseBondDerivFunctor{ w } , "reaxff_reverse_bond" );
      pec.flat( n , reaxff::BondOrderForceFunctor{ w } , "reaxff_bond_order_forces" );

      static constexpr bool has_virial = GridHasField<GridT, field::_virial>::value;
      const bool want_virial = has_virial && ( trigger_thermo_state.has_value() ? *trigger_thermo_state : true );
      auto scatter = [&]( auto with_virial )
      {
        reaxff::ScatterAtomsFunctor<typename GridT::CellParticles, decltype(with_virial)::value> sc;
        sc.cells = grid->kernel_cells( pec.gpu() ); sc.poff = grid->cell_particle_offset_data(); sc.f = wk.f.data(); sc.eatom = wk.eatom.data(); sc.x = wk.x.data();
        sc.conv = EXASTAMP_CONST_QUANTITY( 1.0 * kcal / mol );
        pec.flat( n , reactive::ScatterAtomFunctor<typename GridT::CellParticles, decltype(with_virial)::value>{ sc, wk.bonds.cell_of.data() } , "reaxff_scatter" );
      };
      if( want_virial ) scatter( std::bool_constant<has_virial>{} );
      else              scatter( std::false_type{} );
      wk.timestep = *timestep;
      wk.n_atoms = n;

      if( *print_energies )
      {
        double loc[reaxff::N_BONDED_TERMS], glob[reaxff::N_BONDED_TERMS];
        for(int k=0;k<reaxff::N_BONDED_TERMS;k++) loc[k] = wk.eterms[k];
        MPI_Allreduce( loc, glob, reaxff::N_BONDED_TERMS, MPI_DOUBLE, MPI_SUM, *mpi );
        lout << std::setprecision(12) << "ReaxFF bonded (kcal/mol): eb=" << glob[reaxff::E_BOND] << " ea=" << glob[reaxff::E_ATOM]
             << " elp=" << glob[reaxff::E_LP] << " emol=" << glob[reaxff::E_MOL] << " ev=" << glob[reaxff::E_VAL] << " epen=" << glob[reaxff::E_PEN]
             << " ecoa=" << glob[reaxff::E_COA] << " ehb=" << glob[reaxff::E_HB] << " et=" << glob[reaxff::E_TOR]
             << " eco=" << glob[reaxff::E_CON] << std::endl;
      }
    }
  };

  template<class GridT> using ReaxFFBondedTmpl = ReaxFFBonded<GridT>;

  ONIKA_AUTORUN_INIT(reaxff_bonded)
  {
    OperatorNodeFactory::instance()->register_factory( "reaxff_bonded", make_grid_variant_operator<ReaxFFBondedTmpl> );
  }
}

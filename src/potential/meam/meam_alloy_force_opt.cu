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


// meam_alloy_force_opt: meam_alloy_force with kernels made for GPUs (see meam_alloy_opt_func.h). Same potential (meam_alloy_init),
// same slots, same results: replaces meam_alloy_force in compute_force.

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/unit_system.h>

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>

#include <exaStamp/reactive/reactive_atoms.h>
#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_launch.h>

#include "meam_alloy.h"
#include "meam_alloy_opt_func.h"
#include "meam_alloy_work.h"

#include <mpi.h>
#include <iomanip>
#include <type_traits>

namespace exaStamp
{
  using namespace exanb;

  template<class GridT, class = AssertGridHasFields< GridT, field::_type, field::_id, field::_ep, field::_fx, field::_fy, field::_fz > >
  class MeamAlloyForceOpt : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi             , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT , REQUIRED );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( ParticleSpecies           , species         , INPUT , REQUIRED );
    ADD_SLOT( std::vector<std::string>  , meam_alloy_elements , INPUT , REQUIRED , DocString{"from meam_alloy_init"} );
    ADD_SLOT( MeamAlloyWork             , meam_alloy      , INPUT_OUTPUT , REQUIRED , DocString{"from meam_alloy_init"} );
    ADD_SLOT( double                    , ghost_dist_max  , INPUT , 0.0 );
    ADD_SLOT( bool                      , print_energy    , INPUT , false , DocString{"print the total MEAM energy (eV)"} );
    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"the per-atom virial is computed only when true; always computed if absent"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( EllNeighborsCache         , ell_neighbors   , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );

    // work arrays, kept from step to step
    MeamOptNeighbors m_neighbors;
    reactive::BondList m_atoms;                        // types, cells and packed positions of the flat atoms
    onika::memory::CudaMMVector<MeamLimits> m_limits;
    onika::memory::CudaMMVector<double> m_x, m_f, m_ep;
    onika::memory::CudaMMVector<int64_t> m_id;
    onika::memory::CudaMMVector<char> m_owned;

    bool m_species_checked = false;   // the warning about species without MEAM interaction is printed once

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
        Same energy and forces as meam_alloy_force, faster on GPUs: the screened neighbors are removed in single precision (within its
        error bound, the results are those of double precision), the rest is computed for the remaining ones only.
        Forces are also added to the ghost atoms: needs zero_force_energy: { ghost: true } before, and
        update_virial_force_energy_from_ghost (or update_force_energy_from_ghost) after.
        )EOF";
    }

    inline void execute() override final
    {
      // names of the species in the potential
      std::vector<int> element( species->size(), -1 );
      for(size_t s=0;s<species->size();s++)
      {
        const std::string ff = species->at(s).FFname();
        const std::string name = ff.empty() ? species->at(s).name() : ff;
        for(size_t a=0;a<meam_alloy_elements->size();a++) if( element[s] < 0 && meam_alloy_elements->at(a) == name ) element[s] = int(a);
        // on purpose with several potentials, else a wrong name in the input
        if( element[s] < 0 && ! m_species_checked ) lout << "Warning: meam_alloy_force_opt: species " << name << " is not in the elements of the MEAM potential, it has no MEAM interaction" << std::endl;
      }
      if( ! species->empty() ) m_species_checked = true;

      if( grid->number_of_cells() == 0 ) return;
      using CellsT = typename GridT::CellParticles;
      const reactive::OnikaLauncher<MeamAlloyForceOpt> pec{ this };
      const MeamAlloyWork& wk = *meam_alloy;
      if( wk.pot.empty() ) fatal_error() << "meam_alloy_force_opt: meam_alloy_init is needed in init_parameters" << std::endl;
      if( *ghost_dist_max < wk.pot[0].Rcut * ( 1.0 - 1.0e-12 ) )
        fatal_error() << "meam_alloy_force_opt: ghost layer " << *ghost_dist_max << " < " << wk.pot[0].Rcut << ", set by meam_alloy_init" << std::endl;

      reactive::BondListOptions opt;
      opt.reverse = false;
      opt.owned_rows_only = true;
      opt.ell = & ell_neighbors->state();
      opt.ell_build_id = chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr;
      opt.ell_streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
      reactive::build_column_list( *grid, *chunk_neighbors, *domain, element, reactive::KeepWithinCutoff{ wk.pot[0].Rcut * wk.pot[0].Rcut }, m_atoms, pec, opt, m_neighbors );

      const size_t n = grid->number_of_particles();
      const size_t na = std::max( n , size_t(1) );
      reactive::grow_device( m_x, 3*na ); reactive::grow_device( m_f, 3*na ); reactive::grow_device( m_ep, na );
      reactive::grow_device( m_id, na ); reactive::grow_device( m_owned, na );

      reactive::GatherAtomsFunctor<CellsT> ga;
      ga.cells = grid->kernel_cells( pec.gpu(), false ); ga.poff = grid->cell_particle_offset_data(); ga.dims = grid->dimension(); ga.gl = grid->ghost_layers();
      ga.xform = domain->xform(); ga.identity = domain->xform_is_identity();
      ga.x = m_x.data(); ga.tag = m_id.data(); ga.local = m_owned.data(); ga.f = m_f.data(); ga.eatom = m_ep.data();
      pec.flat( n , reactive::GatherAtomFunctor<CellsT>{ ga, m_atoms.cell_of.data() } , "meam_gather" );

      // screening limits in single precision, set at the first call
      const int nel = wk.pot[0].nelements;
      if( m_limits.size() != size_t( nel*nel*nel ) )
      {
        m_limits.resize( size_t( nel*nel*nel ) );
        for(int a=0;a<nel;a++) for(int b=0;b<nel;b++) for(int c=0;c<nel;c++)
          m_limits[ size_t( (a*nel+b)*nel+c ) ] = MeamLimits{ float( wk.pot[0].Cmin[a][b][c] ), float( wk.pot[0].Cmax[a][b][c] ) };
      }

      for(int pass=0;;pass++)
      {
        m_neighbors.reset_flags( pec.gpu() );
        pec.flat( n , MeamScreenFunctor{ m_neighbors.view, m_limits.data(), m_atoms.type.data(), nel, float( wk.pot[0].rc2 ), m_neighbors.flags.data() } , "meam_opt_screen" );
        if( m_neighbors.complete() ) break;
        if( pass > 0 ) fatal_error() << "meam_alloy_force_opt: rows of triples over capacity after growing it to " << m_neighbors.tcap << std::endl;
        m_neighbors.tcap = m_neighbors.longest() + m_neighbors.longest() / 4 + 8;
        m_neighbors.reserve_triples( n, pec.gpu() );
      }
      const MeamDistance dist{ m_atoms.pos4.data(), domain->xform(), domain->xform_is_identity() };
      pec.flat( n , MeamPairFunctor{ wk.pot.data(), m_neighbors.view, dist, m_atoms.type.data(), m_f.data(), m_ep.data() } , "meam_opt_pairs" );
      pec.flat( n , MeamTripleFunctor{ wk.pot.data(), m_neighbors.view, dist, m_atoms.type.data(), m_f.data() } , "meam_opt_triples" );

      static constexpr bool has_virial = GridHasField<GridT, field::_virial>::value;
      auto scatter = [&]( auto with_virial )
      {
        reactive::ScatterAtomsFunctor<CellsT, decltype(with_virial)::value> sc;
        sc.cells = grid->kernel_cells( pec.gpu() ); sc.poff = grid->cell_particle_offset_data(); sc.f = m_f.data(); sc.eatom = m_ep.data(); sc.x = m_x.data();
        sc.conv = EXASTAMP_CONST_QUANTITY( 1.0 * eV );
        pec.flat( n , reactive::ScatterAtomFunctor<CellsT, decltype(with_virial)::value>{ sc, m_atoms.cell_of.data() } , "meam_scatter" );
      };
      if( trigger_thermo_state.has_value() ? *trigger_thermo_state : true ) scatter( std::bool_constant<has_virial>{} );
      else scatter( std::false_type{} );

      if( *print_energy )
      {
        double e = 0.0, total = 0.0;
        for(size_t i=0;i<n;i++) e += m_ep[i];
        MPI_Allreduce( &e, &total, 1, MPI_DOUBLE, MPI_SUM, *mpi );
        lout << std::setprecision(15) << "MEAM energy (eV) = " << total << std::endl;
      }
    }
  };

  template<class GridT> using MeamAlloyForceOptTmpl = MeamAlloyForceOpt<GridT>;

  ONIKA_AUTORUN_INIT(meam_alloy_force_opt)
  {
    OperatorNodeFactory::instance()->register_factory( "meam_alloy_force_opt", make_grid_variant_operator<MeamAlloyForceOptTmpl> );
  }
}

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


// meam_alloy_init, meam_alloy_force: MEAM for several elements, first or second nearest neighbors, from MEAM library and
// parameter files (see meam_alloy.h):
//
//   init_parameters:      [ species, meam_alloy_init: { parameters: { library: library.meam, parameters: SiC.meam, elements: [ Si, C ] } } ]
//   compute_force_prolog: [ zero_force_energy: { ghost: true } ]
//   compute_force:        [ meam_alloy_force ]
//   compute_force_epilog: [ update_virial_force_energy_from_ghost, force_to_accel ]
//
// Species are matched to the elements by name (FFname if set); other species do not interact through MEAM.

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/unit_system.h>
#include <exaStamp/yaml_check_keys.h>

#include <onika/file_utils.h>
#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>

#include <exaStamp/reactive/reactive_atoms.h>
#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_launch.h>

#include "meam_alloy.h"
#include "meam_alloy_compute_func.h"

#include <mpi.h>
#include <iomanip>
#include <type_traits>

namespace YAML
{
  template<> struct convert<exaStamp::MeamAlloyParameters>
  {
    static bool decode(const Node& node, exaStamp::MeamAlloyParameters& v)
    {
      if( !node.IsMap() || !node["library"] || !node["elements"] ) return false;
      exaStamp::check_yaml_keys( node , { "library", "parameters", "elements" } , "meam_alloy parameters" );
      v = exaStamp::MeamAlloyParameters{};
      v.library_file = node["library"].as<std::string>();
      if( node["parameters"] ) v.parameter_file = node["parameters"].as<std::string>();
      v.element_names = node["elements"].as< std::vector<std::string> >();
      return true;
    }
  };
}

namespace exaStamp
{
  using namespace exanb;

  // potential and work arrays
  struct MeamAlloyWork
  {
    onika::memory::CudaMMVector<MeamAlloyPotential> pot;
    onika::memory::CudaMMVector<double> phi_table;
    MeamNeighbors neighbors;
    reactive::BondList atoms;                          // types, cells and packed positions of the flat atoms
    onika::memory::CudaMMVector<double> x, f, ep;
    onika::memory::CudaMMVector<int64_t> id;
    onika::memory::CudaMMVector<char> owned;
  };

  class MeamAlloyInit : public OperatorNode
  {
    ADD_SLOT( MeamAlloyParameters , parameters     , INPUT , REQUIRED , DocString{"MEAM files: library, parameters (optional), and elements (names in the library, in the order of the indices of the parameter file)"} );
    ADD_SLOT( MeamAlloyWork       , meam_alloy     , INPUT_OUTPUT , MeamAlloyWork{} , DocString{"potential, for meam_alloy_force"} );
    ADD_SLOT( std::vector<std::string> , meam_alloy_elements , OUTPUT );
    ADD_SLOT( double              , rcut_max       , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( double              , ghost_dist_max , INPUT_OUTPUT , 0.0 );
  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
        Reads MEAM library and parameter files and builds the potential of meam_alloy_force. Neighbor lists and ghost layer: the
        cutoff distance rc times Cmax/(2 sqrt(Cmax-1)), the distance within which an atom can screen a pair.
        )EOF";
    }
    inline void execute() override final
    {
      MeamAlloyParameters p = *parameters;
      p.library_file = onika::data_file_path( p.library_file );
      if( ! p.parameter_file.empty() ) p.parameter_file = onika::data_file_path( p.parameter_file );
      p.load();
      *meam_alloy_elements = p.element_names;
      meam_alloy->pot.resize( 1 );
      meam_alloy_setup( p, meam_alloy->pot[0], meam_alloy->phi_table );
      const MeamAlloyPotential& m = meam_alloy->pot[0];
      *rcut_max = std::max( *rcut_max , m.Rcut );       // Angstrom: length unit of the kernels and of exaStamp
      *ghost_dist_max = std::max( *ghost_dist_max , m.Rcut );
      lout << "MEAM elements :";
      for(int a=0;a<p.n();a++) lout << " " << p.elements[a].name << " (" << meam_lattice_name( p.elements[a].lattice ) << ( p.pair(a,a).second_neighbors ? ", 2nd neighbors" : "" ) << ")";
      lout << " , rc = " << p.rc << " ang , neighbors within " << m.Rcut << " ang" << std::endl;
    }
  };

  template<class GridT, class = AssertGridHasFields< GridT, field::_type, field::_id, field::_ep, field::_fx, field::_fy, field::_fz > >
  class MeamAlloyForce : public OperatorNode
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

    bool m_species_checked = false;   // the warning about species without MEAM interaction is printed once

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
        MEAM energy and forces for several elements, with angular screening and first or second nearest neighbor reference states.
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
        if( element[s] < 0 && ! m_species_checked ) lout << "Warning: meam_alloy_force: species " << name << " is not in the elements of the MEAM potential, it has no MEAM interaction" << std::endl;
      }
      if( ! species->empty() ) m_species_checked = true;

      if( grid->number_of_cells() == 0 ) return;
      using CellsT = typename GridT::CellParticles;
      const reactive::OnikaLauncher<MeamAlloyForce> pec{ this };
      MeamAlloyWork& wk = *meam_alloy;
      if( wk.pot.empty() ) fatal_error() << "meam_alloy_force: meam_alloy_init is needed in init_parameters" << std::endl;
      if( *ghost_dist_max < wk.pot[0].Rcut * ( 1.0 - 1.0e-12 ) )
        fatal_error() << "meam_alloy_force: ghost layer " << *ghost_dist_max << " < " << wk.pot[0].Rcut << ", set by meam_alloy_init" << std::endl;

      reactive::BondListOptions opt;
      opt.reverse = false;
      opt.owned_rows_only = true;
      opt.ell = & ell_neighbors->state();
      opt.ell_build_id = chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr;
      opt.ell_streams_on_gpu = chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu;
      reactive::build_column_list( *grid, *chunk_neighbors, *domain, element, reactive::KeepWithinCutoff{ wk.pot[0].Rcut * wk.pot[0].Rcut }, wk.atoms, pec, opt, wk.neighbors );

      const size_t n = grid->number_of_particles();
      const size_t na = std::max( n , size_t(1) );
      reactive::grow_device( wk.x, 3*na ); reactive::grow_device( wk.f, 3*na ); reactive::grow_device( wk.ep, na );
      reactive::grow_device( wk.id, na ); reactive::grow_device( wk.owned, na );

      reactive::GatherAtomsFunctor<CellsT> ga;
      ga.cells = grid->cells(); ga.poff = grid->cell_particle_offset_data(); ga.dims = grid->dimension(); ga.gl = grid->ghost_layers();
      ga.xform = domain->xform(); ga.identity = domain->xform_is_identity();
      ga.x = wk.x.data(); ga.tag = wk.id.data(); ga.local = wk.owned.data(); ga.f = wk.f.data(); ga.eatom = wk.ep.data();
      pec.flat( n , reactive::GatherAtomFunctor<CellsT>{ ga, wk.atoms.cell_of.data() } , "meam_gather" );

      pec.flat( n , MeamAlloyForceComputeFunctor{ wk.pot.data(), wk.neighbors.view, wk.atoms.type.data(), wk.f.data(), wk.ep.data() } , "meam_alloy_force" );

      static constexpr bool has_virial = GridHasField<GridT, field::_virial>::value;
      auto scatter = [&]( auto with_virial )
      {
        reactive::ScatterAtomsFunctor<CellsT, decltype(with_virial)::value> sc;
        sc.cells = grid->cells(); sc.poff = grid->cell_particle_offset_data(); sc.f = wk.f.data(); sc.eatom = wk.ep.data(); sc.x = wk.x.data();
        sc.conv = EXASTAMP_CONST_QUANTITY( 1.0 * eV );
        pec.flat( n , reactive::ScatterAtomFunctor<CellsT, decltype(with_virial)::value>{ sc, wk.atoms.cell_of.data() } , "meam_scatter" );
      };
      if( trigger_thermo_state.has_value() ? *trigger_thermo_state : true ) scatter( std::bool_constant<has_virial>{} );
      else scatter( std::false_type{} );

      if( *print_energy )
      {
        double e = 0.0, total = 0.0;
        for(size_t i=0;i<n;i++) e += wk.ep[i];
        MPI_Allreduce( &e, &total, 1, MPI_DOUBLE, MPI_SUM, *mpi );
        lout << std::setprecision(15) << "MEAM energy (eV) = " << total << std::endl;
      }
    }
  };

  template<class GridT> using MeamAlloyForceTmpl = MeamAlloyForce<GridT>;

  ONIKA_AUTORUN_INIT(meam_alloy_force)
  {
    OperatorNodeFactory::instance()->register_factory( "meam_alloy_init", make_simple_operator<MeamAlloyInit> );
    OperatorNodeFactory::instance()->register_factory( "meam_alloy_force", make_grid_variant_operator<MeamAlloyForceTmpl> );
  }
}

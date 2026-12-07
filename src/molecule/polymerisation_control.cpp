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

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>

#include <exaStamp/molecule/polymer_links.h>
#include <exaStamp/molecule/polymer_state.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>

#include <limits>
#include <fstream>
#include <iomanip>
#include <string>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_polystate > >
  class PolymerisationInit : public OperatorNode
  {
    ADD_SLOT( MPI_Comm , mpi                , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT    , grid               , INPUT , REQUIRED );
    ADD_SLOT( double , time_freq            , INPUT , REQUIRED , DocString{"Time between two polymerisation steps (Polymerisation_TimeFreq)"} );
    ADD_SLOT( double , time_start           , INPUT , 0.0 , DocString{"No polymerisation step before this time"} );
    ADD_SLOT( double , time_end             , INPUT , std::numeric_limits<double>::max() , DocString{"No polymerisation step after this time"} );
    ADD_SLOT( double , gamma                , INPUT , REQUIRED , DocString{"Langevin damping time (1 / friction), as in langevin_thermostat"} );
    ADD_SLOT( double , coeff_langevin       , INPUT , 1.0 , DocString{"Friction factor of the thermalisation phase (Polymerisation_CoeffLangevin)"} );
    ADD_SLOT( double , max_bond_length      , INPUT , REQUIRED , DocString{"Longest new or old link at the end of the approach phase (Polymerisation_MaxLongueurLiaison)"} );
    ADD_SLOT( long   , tmax_approach        , INPUT , 10000 , DocString{"Approach steps before long links may be destroyed (Polymerisation_tmaxRapprochement)"} );
    ADD_SLOT( double , frac_long_bonds      , INPUT , 0.0 , DocString{"Largest fraction of long links that may be destroyed (Polymerisation_FracGrandesLiaisons)"} );
    ADD_SLOT( double , fmax                 , INPUT , REQUIRED , DocString{"Cap of the repulsion force pushing away the monomers of destroyed links (Polymerisation_Fmax)"} );
    ADD_SLOT( double , lim_force            , INPUT , REQUIRED , DocString{"Minimisation convergence : largest force component (Polymerisation_LimForce)"} );
    ADD_SLOT( double , conv_force_max       , INPUT , std::numeric_limits<double>::max() , DocString{"Force components are clipped to this value in the minimisation (ConvForceMAX)"} );
    ADD_SLOT( double , destroy_search_radius, INPUT , REQUIRED , DocString{"Free monomers closer than this to a long old link have their link destroyed (Stamp4 : rVerlet / 2)"} );

    ADD_SLOT( std::string , state_file , INPUT , OPTIONAL , DocString{"Polymerisation state written with a restart (write_polymerisation_state), to restart a polymerisation"} );

    ADD_SLOT( PolymerisationParameters , polymerisation_parameters , OUTPUT );
    ADD_SLOT( PolymerisationState      , polymerisation_state      , INPUT_OUTPUT , PolymerisationState{} );
    ADD_SLOT( PolymerLinks             , polymer_links             , INPUT_OUTPUT , PolymerLinks{} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Polymerisation protocol parameters (Stamp4 Polymerisation_* keywords). Every time_freq, each seed (chain end) bonds
to its nearest free acceptor (polymerisation_bond_create), then the system goes through the phases of
polymerisation_phase : approach of rigid monomers, thermalisation of angles and torsions, minimisation, high friction
Langevin, Langevin. Initializes the polymerisation clock so that the first polymerisation step happens at the first
time step after time_start.
A new polymerisation (no state_file) stops with an error if no atom is reactive : the polymerisation state must come
from the FAtomes Reactivite section (read_fatomes_mol with read_reactivity: true, not read by default) or from a
molecule dump written with polymer: true.
)EOF";
    }

    inline void execute () override final
    {
      auto& p = *polymerisation_parameters;
      p.m_time_freq = *time_freq;
      p.m_time_start = *time_start;
      p.m_time_end = *time_end;
      p.m_gamma = *gamma;
      p.m_coeff_langevin = *coeff_langevin;
      p.m_max_bond_length = *max_bond_length;
      p.m_tmax_approach = *tmax_approach;
      p.m_frac_long_bonds = *frac_long_bonds;
      p.m_fmax = *fmax;
      p.m_lim_force = *lim_force;
      p.m_conv_force_max = *conv_force_max;
      p.m_destroy_search_radius = *destroy_search_radius;
      if( state_file.has_value() )
      {
        read_state( *state_file );
      }
      else if( ! polymerisation_state->m_initialized )
      {
        check_reactive_atoms();
        *polymerisation_state = PolymerisationState{};
        polymerisation_state->m_clock = p.m_time_freq;
        polymerisation_state->m_initialized = true;
      }
      lout << "polymerisation : time_freq = "<<p.m_time_freq<<" , phase = "<<polymerisation_state->m_phase<<" , clock = "<<polymerisation_state->m_clock<<std::endl;
    }

  private:
    // a new polymerisation needs reactive atoms : without them it would silently run as plain molecular dynamics
    inline void check_reactive_atoms()
    {
      auto cells = grid->cells_accessor();
      const auto ps_field = grid->field_accessor( field::polystate );
      const size_t n_cells = grid->number_of_cells();
      unsigned long n_reactive = 0;
      for(size_t c=0;c<n_cells;c++) if( ! grid->is_ghost_cell(c) )
      {
        const size_t n = cells[c].size();
        for(size_t p=0;p<n;p++) if( polymer_reactivity( cells[c][ps_field][p] ) != POLY_INERT ) ++ n_reactive;
      }
      MPI_Allreduce( MPI_IN_PLACE, &n_reactive, 1, MPI_UNSIGNED_LONG, MPI_SUM, *mpi );
      if( n_reactive == 0 )
      {
        fatal_error() << "polymerisation_init : no reactive atom (all atoms are inert). Read the FAtomes Reactivite section with"
                      << " read_fatomes_mol: { ..., read_reactivity: true }, or start from a molecule dump written with polymer: true" << std::endl;
      }
      lout << "polymerisation : "<<n_reactive<<" reactive atoms" << std::endl;
    }

    inline void read_state( const std::string& fname )
    {
      std::ifstream in( fname );
      if( ! in ) { fatal_error() << "polymerisation_init : cannot read "<<fname<<std::endl; }
      auto& s = *polymerisation_state;
      s = PolymerisationState{};
      int minimize=0;
      size_t nd=0, nl=0;
      in >> s.m_phase >> s.m_clock >> s.m_steps >> s.m_end_approach >> s.m_min_done >> s.m_end >> s.m_dt_min >> s.m_fmax_old >> minimize >> s.m_friction_factor;
      s.m_minimize = minimize;
      in >> nd; s.m_destroy.resize(nd); for(auto& d : s.m_destroy) in >> d;
      in >> polymer_links->m_step >> nl; polymer_links->m_links.resize(nl);
      for(auto& l : polymer_links->m_links) in >> l.m_seed_id >> l.m_seed_mol >> l.m_acc_id >> l.m_acc_mol >> l.m_dist >> l.m_seed_mono >> l.m_acc_mono;
      if( ! in ) { fatal_error() << "polymerisation_init : bad state file "<<fname<<std::endl; }
      s.m_initialized = true;
      s.m_rebuild = true; // connectivity terms of the current phase
    }
  };

  template<class GridT> using PolymerisationInitTmpl = PolymerisationInit<GridT>;

  // Writes the polymerisation state next to a restart file (<filename>.poly)
  class WritePolymerisationState : public OperatorNode
  {
    ADD_SLOT( MPI_Comm            , mpi                  , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( std::string         , filename             , INPUT , REQUIRED , DocString{"Restart file name : the state is written to <filename>.poly"} );
    ADD_SLOT( PolymerisationState , polymerisation_state , INPUT , REQUIRED );
    ADD_SLOT( PolymerLinks        , polymer_links        , INPUT , REQUIRED );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Writes the polymerisation state (phase, clock, links of the current polymerisation step) to <filename>.poly, next to a
restart file. Restart with read_dump_molecule (polymer: true) and polymerisation_init (state_file: <filename>.poly).
)EOF";
    }

    inline void execute () override final
    {
      int rank = 0; MPI_Comm_rank( *mpi , &rank );
      if( rank != 0 ) return;
      const auto& s = *polymerisation_state;
      std::ofstream out( *filename + ".poly" );
      out << std::setprecision(17);
      out << s.m_phase <<" "<< s.m_clock <<" "<< s.m_steps <<" "<< s.m_end_approach <<" "<< s.m_min_done <<" "<< s.m_end <<" "<< s.m_dt_min <<" "<< s.m_fmax_old <<" "<< int(s.m_minimize) <<" "<< s.m_friction_factor << "\n";
      out << s.m_destroy.size(); for(const auto d : s.m_destroy) out << " " << d; out << "\n";
      out << polymer_links->m_step << " " << polymer_links->m_links.size() << "\n";
      for(const auto& l : polymer_links->m_links) out << l.m_seed_id <<" "<< l.m_seed_mol <<" "<< l.m_acc_id <<" "<< l.m_acc_mol <<" "<< l.m_dist <<" "<< l.m_seed_mono <<" "<< l.m_acc_mono << "\n";
    }
  };

  // Start of a time step : polymerisation clock, and start of a polymerisation step (Stamp4 Polymerisation())
  class PolymerisationStepBegin : public OperatorNode
  {
    ADD_SLOT( PolymerisationParameters , polymerisation_parameters , INPUT , REQUIRED );
    ADD_SLOT( PolymerisationState      , polymerisation_state      , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( double , dt            , INPUT , REQUIRED );
    ADD_SLOT( double , physical_time , INPUT , REQUIRED );
    ADD_SLOT( bool   , polymer_create_bonds , OUTPUT , DocString{"A polymerisation step starts : create bonds"} );
    ADD_SLOT( bool   , polymer_md_step      , OUTPUT , DocString{"Velocity Verlet step (false during the minimisation)"} );
    ADD_SLOT( bool   , polymer_min_step     , OUTPUT , DocString{"Steepest descent step (minimisation phase)"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Polymerisation clock, at the start of each time step. A polymerisation step starts when the clock reaches time_freq :
polymer_create_bonds is then true, and the phase is set to 0. polymer_md_step / polymer_min_step select the position
update of the step (steepest descent during the minimisation phase).
)EOF";
    }

    inline void execute () override final
    {
      const auto& p = *polymerisation_parameters;
      auto& s = *polymerisation_state;
      const double h = *dt;
      bool create = false;
      if( s.m_end != 1 && *physical_time >= p.m_time_start - 0.5*h && *physical_time <= p.m_time_end )
      {
        s.m_clock += h;
        ++ s.m_steps;
        if( s.m_clock >= p.m_time_freq - 0.5*h )
        {
          s.m_clock = h;
          s.m_phase = 0;
          s.m_steps = 0;
          create = true;
        }
      }
      *polymer_create_bonds = create;
      *polymer_min_step = s.m_minimize;
      *polymer_md_step = ! s.m_minimize;
    }
  };

  ONIKA_AUTORUN_INIT(polymerisation_control)
  {
    OperatorNodeFactory::instance()->register_factory( "polymerisation_init", make_grid_variant_operator< PolymerisationInitTmpl > );
    OperatorNodeFactory::instance()->register_factory( "polymerisation_step_begin", make_simple_operator< PolymerisationStepBegin > );
    OperatorNodeFactory::instance()->register_factory( "write_polymerisation_state", make_simple_operator< WritePolymerisationState > );
  }

}

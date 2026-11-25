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
#include <exanb/core/make_grid_variant_operator.h>
#include <onika/log.h>

#include <exaStamp/molecule/polymer_links.h>
#include <exaStamp/molecule/polymerisation_utils.h>

#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_polystate, field::_idmol, field::_cmol, field::_id > >
  class PolymerisationPhase : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                 , mpi                       , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                    , grid                      , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( Domain                   , domain                    , INPUT , REQUIRED );
    ADD_SLOT( IdMap                    , id_map                    , INPUT , REQUIRED );
    ADD_SLOT( IdMapGhosts              , id_map_ghosts             , INPUT , REQUIRED );
    ADD_SLOT( PolymerisationParameters , polymerisation_parameters , INPUT , REQUIRED );
    ADD_SLOT( PolymerisationState      , polymerisation_state      , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( PolymerLinks             , polymer_links             , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( double , dt               , INPUT , REQUIRED );
    ADD_SLOT( double , physical_time    , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( bool   , polymer_langevin , OUTPUT , DocString{"Apply Langevin forces at this step"} );
    ADD_SLOT( double , polymer_gamma    , OUTPUT , DocString{"Langevin damping time of this step"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Polymerisation phases (after the force computation, before Langevin forces and force_to_accel). The clock thresholds
are fractions of time_freq :
- 1 approach (clock and physical time frozen) : rigid monomers, monomers holding the new seed bonds frozen. Ends when
  all new and old links are shorter than max_bond_length, or after tmax_approach steps if at most frac_long_bonds of
  the links are too long (these links are then destroyed).
- 2 (until time_freq/80) : repulsion of the free monomers of the links to destroy.
- 3 (until time_freq/40) : links destroyed, angle and torsion terms of the new bonds switched on, rigid monomers.
- 4 minimisation (clock and physical time frozen) until all force components are below lim_force, new seeds frozen.
- 5 (until time_freq/4) : Langevin with friction times coeff_langevin, new seeds frozen.
- -1 : Langevin until the next polymerisation step.
)EOF";
    }

    inline void execute () override final
    {
      const auto& p = *polymerisation_parameters;
      auto& s = *polymerisation_state;
      const double h = *dt;
      const double f = p.m_time_freq;

      if( s.m_phase >= 0 )
      {
        // link lengths, during the creation step and the approach (Stamp4 : intramolecular force computation)
        if( s.m_phase == 0 || s.m_phase == 1 )
        {
          const auto long_links = count_long_links( p.m_max_bond_length , nullptr );
          const double n_links = polymer_links->m_links.size();
          if( long_links == 0 && s.m_end_approach == 0 ) s.m_end_approach = 1;
          else if( long_links <= p.m_frac_long_bonds * n_links && s.m_steps > p.m_tmax_approach && s.m_end_approach == 0 ) s.m_end_approach = 2;
        }

        if( s.m_clock < f / 80. )
        {
          if( s.m_phase == 0 )
          {
            s.m_phase = 1;
            s.m_end_approach = 0;
            s.m_friction_factor = 1.0;
            lout << "polymerisation : approach of rigid monomers" << std::endl;
          }
          if( s.m_end_approach == 0 )
          {
            s.m_clock -= h;
            *physical_time -= h;
          }
          else if( s.m_end_approach == 1 )
          {
            if( s.m_phase == 1 )
            {
              s.m_clock += f / 80.;
              *physical_time += f / 80.;
              s.m_phase = 2;
              lout << "polymerisation : end of the approach, no link to destroy (step "<<s.m_steps<<")" << std::endl;
            }
          }
          else
          {
            if( s.m_phase == 1 )
            {
              select_links_to_destroy( p );
              s.m_phase = 2;
              lout << "polymerisation : end of the approach, "<<s.m_destroy.size()<<" links to destroy (step "<<s.m_steps<<")" << std::endl;
            }
          }
        }
        else if( s.m_clock < f / 40. )
        {
          if( s.m_phase == 2 )
          {
            if( s.m_end_approach == 2 ) destroy_links();
            s.m_phase = 3;
            s.m_rebuild = true; // angle and torsion terms of the new bonds
            lout << "polymerisation : thermalisation of angles and torsions" << std::endl;
          }
        }
        else if( s.m_clock < f / 4. )
        {
          if( s.m_phase == 3 )
          {
            s.m_minimize = true;
            s.m_min_done = 0;
            s.m_phase = 4;
            if( s.m_dt_min == 0.0 ) s.m_dt_min = h;
            lout << "polymerisation : minimisation" << std::endl;
          }
          if( s.m_min_done == 0 )
          {
            s.m_clock -= h;
            *physical_time -= h;
          }
          else if( s.m_phase == 4 )
          {
            s.m_minimize = false;
            s.m_friction_factor = p.m_coeff_langevin;
            s.m_phase = 5;
            lout << "polymerisation : thermalisation, friction x "<<p.m_coeff_langevin << std::endl;
          }
        }
        else
        {
          s.m_friction_factor = 1.0;
          s.m_minimize = false;
          s.m_phase = POLY_PHASE_EQUIL;
          s.m_destroy.clear();
          if( s.m_end == 2 )
          {
            const unsigned long long n_acc = count_free_acceptors();
            if( n_acc > 0 ) s.m_end = 0;
            else { s.m_end = 1; lout << "polymerisation : no acceptor left, polymerisation over" << std::endl; }
          }
          lout << "polymerisation : end of polymerisation step "<<polymer_links->m_step << std::endl;
        }
      }

      *polymer_langevin = ! s.m_minimize;
      *polymer_gamma = p.m_gamma / s.m_friction_factor;
    }

  private:
    // number of new (seed bonded at this step) and old links longer than lmax, summed over processes. Optionally
    // returns the seed ids of long new links and the bond centers of long old links found on this process.
    struct LongLinks { std::vector<uint64_t> new_seeds; std::vector<Vec3d> old_centers; };
    inline unsigned long long count_long_links( double lmax , LongLinks* out )
    {
      auto cells = grid->cells();
      const size_t n_cells = grid->number_of_cells();
      const Mat3d xform = domain->xform();
      const bool identity = domain->xform_is_identity();
      unsigned long long n = 0;
      for(size_t c=0;c<n_cells;c++)
      {
        if( grid->is_ghost_cell(c) ) continue;
        const size_t np = cells[c].size();
        for(size_t pi=0;pi<np;pi++)
        {
          const int r = polymer_reactivity( cells[c][field::polystate][pi] );
          const bool new_side = polymer_is_old_seed(r);
          const bool old_side = polymer_is_old_donor(r);
          if( !new_side && !old_side ) continue;
          const Vec3d ri = polymer_position( cells, c, pi, xform, identity );
          const AtomBondConnectivity cm = cells[c][field::cmol][pi];
          for(const auto k : cm)
          {
            if( k == POLY_NO_BOND ) continue;
            size_t ck=0, pk=0; Vec3d rk;
            if( ! polymer_closest_image( k, ri, *id_map, *id_map_ghosts, cells, xform, identity, ck, pk, rk ) ) continue;
            const int rr = polymer_reactivity( cells[ck][field::polystate][pk] );
            const bool link = ( new_side && polymer_is_old_free_acceptor(rr) ) || ( old_side && polymer_is_old_acceptor(rr) );
            if( ! link ) continue;
            const Vec3d d = rk - ri;
            if( norm(d) > lmax )
            {
              ++ n;
              if( out != nullptr )
              {
                if( new_side ) out->new_seeds.push_back( cells[c][field::id][pi] );
                else out->old_centers.push_back( 0.5 * ( ri + rk ) );
              }
            }
          }
        }
      }
      MPI_Allreduce( MPI_IN_PLACE, &n, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );
      return n;
    }

    inline unsigned long long count_free_acceptors()
    {
      auto cells = grid->cells();
      const size_t n_cells = grid->number_of_cells();
      unsigned long long n = 0;
      for(size_t c=0;c<n_cells;c++)
      {
        if( grid->is_ghost_cell(c) ) continue;
        const size_t np = cells[c].size();
        for(size_t pi=0;pi<np;pi++) if( polymer_is_free_acceptor( polymer_reactivity( cells[c][field::polystate][pi] ) ) ) ++ n;
      }
      MPI_Allreduce( MPI_IN_PLACE, &n, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );
      return n;
    }

    // Stamp4 IdentificationDesLiaisonsAdetruire : long new links, and new links of free monomers close to long old links
    inline void select_links_to_destroy( const PolymerisationParameters& p )
    {
      auto& s = *polymerisation_state;
      LongLinks ll;
      count_long_links( p.m_max_bond_length , &ll );
      std::vector<uint64_t> seeds = ll.new_seeds;
      if( ! ll.old_centers.empty() )
      {
        std::unordered_map<uint64_t,uint64_t> acc_to_seed;
        for(const auto& l : polymer_links->m_links) acc_to_seed[ l.m_acc_id ] = l.m_seed_id;
        auto cells = grid->cells();
        const size_t n_cells = grid->number_of_cells();
        const Mat3d xform = domain->xform();
        const bool identity = domain->xform_is_identity();
        const double r2max = p.m_destroy_search_radius * p.m_destroy_search_radius;
        for(const auto& center : ll.old_centers)
        {
          std::unordered_set<uint64_t> monomers;
          for(size_t c=0;c<n_cells;c++)
          {
            const size_t np = cells[c].size();
            for(size_t pi=0;pi<np;pi++)
            {
              const Vec3d d = polymer_position( cells, c, pi, xform, identity ) - center;
              if( dot(d,d) < r2max ) monomers.insert( polymer_monomer( cells[c][field::polystate][pi] ) );
            }
          }
          bool found = false;
          for(size_t c=0;c<n_cells;c++)
          {
            const size_t np = cells[c].size();
            for(size_t pi=0;pi<np;pi++)
            {
              const uint64_t ps = cells[c][field::polystate][pi];
              if( polymer_is_old_free_acceptor( polymer_reactivity(ps) ) && monomers.count( polymer_monomer(ps) ) )
              {
                auto it = acc_to_seed.find( cells[c][field::id][pi] );
                if( it != acc_to_seed.end() ) { seeds.push_back( it->second ); found = true; }
              }
            }
          }
          if( ! found ) lout << "polymerisation : warning, no free acceptor near a long old link" << std::endl;
        }
      }
      // gather on all processes
      int np = 1; MPI_Comm_size( *mpi , &np );
      int n = seeds.size();
      std::vector<int> sizes(np), displ(np,0);
      MPI_Allgather( &n, 1, MPI_INT, sizes.data(), 1, MPI_INT, *mpi );
      for(int i=1;i<np;i++) displ[i] = displ[i-1] + sizes[i-1];
      std::vector<uint64_t> all( displ[np-1] + sizes[np-1] );
      MPI_Allgatherv( seeds.data(), n, MPI_UINT64_T, all.data(), sizes.data(), displ.data(), MPI_UINT64_T, *mpi );
      std::sort( all.begin(), all.end() );
      all.erase( std::unique( all.begin(), all.end() ), all.end() );
      s.m_destroy = all;
    }

    // Stamp4 DestructionDeLaLiaison : bond removed, seed and acceptor restored, acceptor monomer back to its molecule
    inline void destroy_links()
    {
      auto& s = *polymerisation_state;
      if( s.m_destroy.empty() ) return;
      std::unordered_set<uint64_t> destroy( s.m_destroy.begin(), s.m_destroy.end() );
      std::unordered_map<uint64_t,uint64_t> seed_to_acc, acc_to_seed;
      std::unordered_map<uint64_t,uint64_t> mono_to_mol;
      std::vector<PolymerLink> kept;
      for(const auto& l : polymer_links->m_links)
      {
        if( destroy.count( l.m_seed_id ) )
        {
          seed_to_acc[l.m_seed_id] = l.m_acc_id; acc_to_seed[l.m_acc_id] = l.m_seed_id; mono_to_mol[l.m_acc_mono] = l.m_acc_mol;
        }
        else kept.push_back( l );
      }
      auto remove_bond = []( AtomBondConnectivity& cm , uint64_t other )
      {
        for(auto& k : cm) if( k == other ) { k = POLY_NO_BOND; return; }
      };
      auto cells = grid->cells();
      const size_t n_cells = grid->number_of_cells();
      for(size_t c=0;c<n_cells;c++)
      {
        const size_t np = cells[c].size();
        for(size_t pi=0;pi<np;pi++)
        {
          uint64_t& ps = cells[c][field::polystate][pi];
          const uint64_t id = cells[c][field::id][pi];
          const int r = polymer_reactivity( ps );
          auto its = seed_to_acc.find( id );
          if( its != seed_to_acc.end() ) { remove_bond( cells[c][field::cmol][pi] , its->second ); ps = polymer_set_reactivity( ps , polymer_code( polymer_class(r) , POLY_SEED ) ); }
          auto ita = acc_to_seed.find( id );
          if( ita != acc_to_seed.end() ) { remove_bond( cells[c][field::cmol][pi] , ita->second ); ps = polymer_set_reactivity( ps , polymer_code( polymer_class(r) , POLY_ACCEPTOR ) ); }
          auto itm = mono_to_mol.find( polymer_monomer(ps) );
          if( itm != mono_to_mol.end() )
          {
            if( polymer_is_seed( polymer_reactivity(ps) ) ) ps = polymer_set_reactivity( ps , polymer_code( polymer_class(r) , POLY_DONOR ) );
            cells[c][field::idmol][pi] = itm->second;
          }
        }
      }
      lout << "polymerisation : "<<seed_to_acc.size()<<" links destroyed" << std::endl;
      polymer_links->m_links = kept;
      s.m_rebuild = true;
    }
  };

  template<class GridT> using PolymerisationPhaseTmpl = PolymerisationPhase<GridT>;

  ONIKA_AUTORUN_INIT(polymerisation_phase)
  {
    OperatorNodeFactory::instance()->register_factory( "polymerisation_phase", make_grid_variant_operator< PolymerisationPhaseTmpl > );
  }

}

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
#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/particle_id_codec.h>
#include <onika/log.h>
#include <onika/math/basic_types_operators.h>

#include <exaStamp/molecule/polymer_state.h>
#include <exaStamp/molecule/polymer_links.h>
#include <exaStamp/molecule/id_map.h>

#include <algorithm>
#include <fstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <limits>
#include <cmath>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_polystate, field::_idmol, field::_cmol, field::_id > >
  class PolymerisationBondCreate : public OperatorNode
  {
    ADD_SLOT( MPI_Comm     , mpi                      , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT        , grid                     , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( Domain       , domain                   , INPUT , REQUIRED );
    ADD_SLOT( IdMap        , id_map                   , INPUT , REQUIRED , DocString{"Owned atom ids to grid locations"} );
    ADD_SLOT( IdMapGhosts  , id_map_ghosts            , INPUT , REQUIRED , DocString{"Ghost atom ids to grid locations"} );
    ADD_SLOT( bool         , polymer_create_bonds     , INPUT , true , DocString{"Create bonds at this call"} );
    ADD_SLOT( double       , polymer_max_distance     , INPUT , std::numeric_limits<double>::max() , DocString{"Largest seed-acceptor distance of a new bond (default : any acceptor in the ghost layer)"} );
    ADD_SLOT( PolymerLinks , polymer_links            , INPUT_OUTPUT , PolymerLinks{} , DocString{"Bonds created at the last polymerisation step"} );
    ADD_SLOT( bool         , polymer_topology_changed , INPUT_OUTPUT , false , DocString{"True when bonds were created : the connectivity must be rebuilt"} );
    ADD_SLOT( PolymerisationState , polymerisation_state , INPUT_OUTPUT , OPTIONAL , DocString{"Polymerisation phase and clock (rebuild requests of the phases)"} );
    ADD_SLOT( std::string  , polymer_links_file       , INPUT , OPTIONAL , DocString{"If set, every link found is appended to this file (step, seed id, acceptor id, distance, kept)"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Polymerisation bond creation. Each seed atom (chain end, reactivity GRAINE) bonds to the nearest free acceptor of the
same reactivity class in another molecule, among owned and ghost atoms (a ghost acceptor is accepted only if its first
and second bond neighbors are present). Links are gathered on all processes and sorted by seed id; a link whose
acceptor atom or acceptor molecule is already used by a link of lower seed id is dropped. For each link, the bond is
added to the connectivity, the seed becomes ANCIENNEGRAINE, the acceptor ANCIENALIBRE, the acceptor molecule takes the
seed molecule id and its donor becomes the new seed. States of the previous step become ANCIEND and ANCIENA.
polymer_topology_changed is set when bonds were created : the connectivity must then be rebuilt (full particle update).
)EOF";
    }

    inline void execute () override final
    {
      // connectivity rebuild requested by the polymerisation phases (destroyed links, terms switched on again)
      bool rebuild = false;
      if( polymerisation_state.has_value() ) { rebuild = polymerisation_state->m_rebuild; polymerisation_state->m_rebuild = false; }
      *polymer_topology_changed = rebuild;
      if( ! *polymer_create_bonds ) return;

      static constexpr uint64_t NO_BOND = std::numeric_limits<uint64_t>::max();
      const size_t n_cells = grid->number_of_cells();
      auto cells = grid->cells();
      const Mat3d xform = domain->xform();
      const bool identity = domain->xform_is_identity();

      // states of the previous polymerisation step
      for(size_t c=0;c<n_cells;c++)
      {
        uint64_t* __restrict__ ps = cells[c][field::polystate];
        const size_t n = cells[c].size();
        for(size_t p=0;p<n;p++)
        {
          const int r = polymer_reactivity( ps[p] );
          if( polymer_is_old_seed(r) )            ps[p] = polymer_set_reactivity( ps[p] , polymer_code( polymer_class(r) , POLY_OLD_DONOR ) );
          if( polymer_is_old_free_acceptor(r) )   ps[p] = polymer_set_reactivity( ps[p] , polymer_code( polymer_class(r) , POLY_OLD_ACCEPTOR ) );
        }
      }

      // an atom is complete when it and its bond neighbors (first and second) are present on this process
      auto bond_neighbors = [&]( uint64_t id , AtomBondConnectivity& cm ) -> bool
      {
        const uint64_t loc = atom_from_idmap_if_found( id , *id_map , *id_map_ghosts );
        if( loc == std::numeric_limits<uint64_t>::max() ) return false;
        size_t c=0, p=0; decode_cell_particle( loc, c, p );
        cm = cells[c][field::cmol][p];
        return true;
      };
      auto complete = [&]( const AtomBondConnectivity& cm ) -> bool
      {
        for(const auto k : cm)
        {
          if( k == NO_BOND ) continue;
          AtomBondConnectivity ck;
          if( ! bond_neighbors( k , ck ) ) return false;
          for(const auto l : ck)
          {
            if( l == NO_BOND ) continue;
            AtomBondConnectivity cl;
            if( ! bond_neighbors( l , cl ) ) return false;
          }
        }
        return true;
      };

      // candidate acceptors (owned and ghost)
      struct Candidate { Vec3d r; uint64_t id; uint64_t mol; int cls; uint64_t mono; };
      std::vector<Candidate> acceptors;
      std::vector<Candidate> seeds;
      unsigned long long n_free_acc = 0;
      for(size_t c=0;c<n_cells;c++)
      {
        const bool ghost = grid->is_ghost_cell(c);
        const size_t n = cells[c].size();
        const uint64_t* __restrict__ ps = cells[c][field::polystate];
        for(size_t p=0;p<n;p++)
        {
          const int r = polymer_reactivity( ps[p] );
          const bool acc = polymer_is_free_acceptor(r);
          const bool seed = polymer_is_seed(r) && !ghost;
          if( acc && !ghost ) ++ n_free_acc;
          if( !acc && !seed ) continue;
          if( acc && ghost && ! complete( cells[c][field::cmol][p] ) ) continue;
          const Candidate cd = { Vec3d{ cells[c][field::rx][p] , cells[c][field::ry][p] , cells[c][field::rz][p] } , cells[c][field::id][p] , cells[c][field::idmol][p] , polymer_class(r) , polymer_monomer(ps[p]) };
          if( acc ) acceptors.push_back( cd ); else seeds.push_back( cd );
        }
      }

      // nearest acceptor of each owned seed
      const double max_d2 = ( *polymer_max_distance >= std::sqrt( std::numeric_limits<double>::max() ) ) ? std::numeric_limits<double>::max() : (*polymer_max_distance) * (*polymer_max_distance);
      std::vector<PolymerLink> local_links;
      for(const auto& s : seeds)
      {
        double best = std::numeric_limits<double>::max();
        const Candidate* best_acc = nullptr;
        for(const auto& a : acceptors)
        {
          if( a.cls != s.cls || a.mol == s.mol ) continue;
          Vec3d dr = s.r - a.r;
          if( ! identity ) dr = xform * dr;
          const double d2 = dot(dr,dr);
          if( d2 > max_d2 ) continue;
          if( d2 < best || ( d2 == best && best_acc != nullptr && a.id < best_acc->id ) ) { best = d2; best_acc = &a; }
        }
        if( best_acc != nullptr ) local_links.push_back( PolymerLink{ s.id , s.mol , best_acc->id , best_acc->mol , std::sqrt(best) , s.mono , best_acc->mono } );
        else ldbg << "polymerisation : seed "<<s.id<<" found no acceptor" << std::endl;
      }

      // gather links on all processes, sort by seed id, drop redundant ones
      int np = 1; MPI_Comm_size( *mpi , &np );
      int nl = local_links.size() * sizeof(PolymerLink);
      std::vector<int> sizes(np), displ(np,0);
      MPI_Allgather( &nl, 1, MPI_INT, sizes.data(), 1, MPI_INT, *mpi );
      for(int i=1;i<np;i++) displ[i] = displ[i-1] + sizes[i-1];
      std::vector<PolymerLink> links( ( displ[np-1] + sizes[np-1] ) / sizeof(PolymerLink) );
      MPI_Allgatherv( local_links.data(), nl, MPI_BYTE, links.data(), sizes.data(), displ.data(), MPI_BYTE, *mpi );
      std::sort( links.begin(), links.end(), [](const PolymerLink& a, const PolymerLink& b){ return a.m_seed_id < b.m_seed_id; } );
      const size_t n_found = links.size();
      std::vector<PolymerLink> kept;
      for(const auto& l : links)
      {
        bool redundant = false;
        for(const auto& k : kept) if( k.m_acc_id == l.m_acc_id || k.m_acc_mol == l.m_acc_mol ) { redundant = true; break; }
        if( ! redundant ) kept.push_back( l );
      }

      unsigned long long n_seeds = seeds.size();
      MPI_Allreduce( MPI_IN_PLACE, &n_seeds, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );
      MPI_Allreduce( MPI_IN_PLACE, &n_free_acc, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );

      // apply : connectivity, states and molecule ids of owned and ghost atoms
      std::unordered_map<uint64_t,uint64_t> seed_to_acc, acc_to_seed, mol_merge;
      for(const auto& l : kept) { seed_to_acc[l.m_seed_id] = l.m_acc_id; acc_to_seed[l.m_acc_id] = l.m_seed_id; mol_merge[l.m_acc_mol] = l.m_seed_mol; }
      auto add_bond = [&]( AtomBondConnectivity& cm , uint64_t id , uint64_t other )
      {
        for(auto& k : cm) if( k == NO_BOND ) { k = other; return; }
        fatal_error() << "polymerisation : atom "<<id<<" has no free bond slot" << std::endl;
      };
      unsigned long long n_new_seeds = 0; // owned donors of the absorbed monomers, one per created link
      for(size_t c=0;c<n_cells;c++)
      {
        const bool ghost = grid->is_ghost_cell(c);
        const size_t n = cells[c].size();
        uint64_t* __restrict__ ps = cells[c][field::polystate];
        uint64_t* __restrict__ im = cells[c][field::idmol];
        const uint64_t* __restrict__ ids = cells[c][field::id];
        for(size_t p=0;p<n;p++)
        {
          const int r = polymer_reactivity( ps[p] );
          auto its = seed_to_acc.find( ids[p] );
          if( its != seed_to_acc.end() )
          {
            add_bond( cells[c][field::cmol][p] , ids[p] , its->second );
            ps[p] = polymer_set_reactivity( ps[p] , polymer_code( polymer_class(r) , POLY_OLD_SEED ) );
          }
          auto ita = acc_to_seed.find( ids[p] );
          if( ita != acc_to_seed.end() )
          {
            add_bond( cells[c][field::cmol][p] , ids[p] , ita->second );
            ps[p] = polymer_set_reactivity( ps[p] , polymer_code( polymer_class(r) , POLY_OLD_FREE_ACC ) );
          }
          auto itm = mol_merge.find( im[p] );
          if( itm != mol_merge.end() )
          {
            im[p] = itm->second;
            if( polymer_is_donor(r) )
            {
              ps[p] = polymer_set_reactivity( ps[p] , polymer_code( polymer_class(r) , POLY_SEED ) );
              if( ! ghost ) ++ n_new_seeds;
            }
          }
        }
      }
      MPI_Allreduce( MPI_IN_PLACE, &n_new_seeds, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );
      if( n_new_seeds != kept.size() )
      {
        fatal_error() << "polymerisation : "<<kept.size()<<" links created but "<<n_new_seeds<<" new seeds : inconsistent molecule ids"
                      << " of the absorbed monomers (owned and ghost atoms must have the same idmol)" << std::endl;
      }

      if( polymer_links_file.has_value() )
      {
        int rank = 0; MPI_Comm_rank( *mpi , &rank );
        if( rank == 0 )
        {
          std::ofstream out( *polymer_links_file , std::ios::app );
          for(const auto& l : links)
          {
            bool is_kept = false;
            for(const auto& k : kept) if( k.m_seed_id == l.m_seed_id ) { is_kept = true; break; }
            out << polymer_links->m_step+1 << " " << l.m_seed_id << " " << l.m_acc_id << " " << l.m_dist << " " << is_kept << "\n";
          }
        }
      }

      polymer_links->m_links = kept;
      ++ polymer_links->m_step;
      *polymer_topology_changed = rebuild || ! kept.empty();
      if( polymerisation_state.has_value() && n_free_acc == kept.size() ) polymerisation_state->m_end = 2;

      lout << "polymerisation step "<<polymer_links->m_step<<" : "<<n_seeds<<" seeds , "<<n_found<<" links found , "
           << (n_found-kept.size())<<" redundant , "<<kept.size()<<" created , "
           << (n_free_acc-kept.size())<<" free acceptors left" << std::endl;
    }
  };

  template<class GridT> using PolymerisationBondCreateTmpl = PolymerisationBondCreate<GridT>;

  ONIKA_AUTORUN_INIT(polymerisation_bond_create)
  {
    OperatorNodeFactory::instance()->register_factory( "polymerisation_bond_create", make_grid_variant_operator< PolymerisationBondCreateTmpl > );
  }

}

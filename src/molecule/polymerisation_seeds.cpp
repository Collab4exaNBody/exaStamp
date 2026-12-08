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

#include <exaStamp/molecule/polymer_state.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>

#include <algorithm>
#include <cstdint>
#include <random>
#include <unordered_set>
#include <vector>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_polystate, field::_id > >
  class PolymerisationSeeds : public OperatorNode
  {
    ADD_SLOT( MPI_Comm , mpi         , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT    , grid        , INPUT_OUTPUT );
    ADD_SLOT( long     , count       , INPUT , REQUIRED , DocString{"Number of seeds wanted (Stamp4 Polymerisation_Ngraines), seeds already present included"} );
    ADD_SLOT( uint64_t , random_seed , INPUT , uint64_t(2311061115) , DocString{"Seed of the random draw (Stamp4 RandSeed, without its sign)"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Draws the polymerisation seeds (chain ends) among the free donors, as Stamp4 does at the start of a polymerisation
with Polymerisation_Ngraines > 0 : a FAtomes file whose Reactivite section only declares free acceptors and donors
(ACCEPTEUR / DONNEUR or LIBRE_A1 / LIBRE_D1) becomes a system with count seeds.
- the candidates are the free donors of the lowest reactivity class found among free donors;
- count - (number of seeds already present) of them are drawn uniformly, without replacement;
- a drawn donor becomes a seed (GRAINE); the other reactive atoms of its monomer are terminated : acceptors become
  ANCIENA (Stamp4 2026 TERMINE_A), donors ANCIEND (TERMINE_D). The monomer cannot be bonded to by another chain.
The draw only depends on random_seed and on the atom ids (candidates sorted by id), not on the number of MPI
processes or threads. It is not the draw of Stamp4 (different generator) : seeds are statistically equivalent.
Atoms need monomer ids (lattice_molecule, or a molecule dump written with polymer: true). Run it in setup_system
after the system is built, for a new polymerisation only (not on restart).
Example :
  setup_system:
    - read_fatomes_mol: { filename: FAtomes.in, stampinput: DONNEES.in, force_field_only: true }
    - lattice_molecule: { ..., templates: [ { name: PB, file: FAtomes.in } ] }
    - polymerisation_seeds: { count: 72, random_seed: 2311061115 }
)EOF";
    }

    inline void execute () override final
    {
      auto cells = grid->cells_accessor();
      const auto ps_field = grid->field_accessor( field::polystate );
      const auto id_field = grid->field_accessor( field::id );
      const size_t n_cells = grid->number_of_cells();

      // lowest class of the free donors, existing seeds
      int class_min = POLY_MAX_CLASS + 1;
      long n_seeds_old = 0;
      for(size_t c=0;c<n_cells;c++) if( ! grid->is_ghost_cell(c) )
      {
        const size_t n = cells[c].size();
        for(size_t p=0;p<n;p++)
        {
          const int r = polymer_reactivity( cells[c][ps_field][p] );
          if( polymer_is_donor(r) ) class_min = std::min( class_min , polymer_class(r) );
          if( polymer_is_seed(r) ) ++ n_seeds_old;
        }
      }
      MPI_Allreduce( MPI_IN_PLACE, &class_min, 1, MPI_INT, MPI_MIN, *mpi );
      MPI_Allreduce( MPI_IN_PLACE, &n_seeds_old, 1, MPI_LONG, MPI_SUM, *mpi );
      if( class_min > POLY_MAX_CLASS )
      {
        fatal_error() << "polymerisation_seeds : no free donor (all reactivities inert, or Reactivite section not read)" << std::endl;
      }

      // candidates : free donors of class_min, (id, monomer), gathered on all processes and sorted by id
      std::vector<uint64_t> local;
      for(size_t c=0;c<n_cells;c++) if( ! grid->is_ghost_cell(c) )
      {
        const size_t n = cells[c].size();
        for(size_t p=0;p<n;p++)
        {
          const uint64_t s = cells[c][ps_field][p];
          const int r = polymer_reactivity( s );
          if( polymer_is_donor(r) && polymer_class(r) == class_min )
          {
            if( polymer_monomer(s) == POLY_NO_MONOMER )
            {
              fatal_error() << "polymerisation_seeds : donor atom "<<cells[c][id_field][p]<<" has no monomer id (build the system"
                            << " with lattice_molecule, or read a molecule dump written with polymer: true)" << std::endl;
            }
            local.push_back( cells[c][id_field][p] );
            local.push_back( polymer_monomer(s) );
          }
        }
      }
      int nproc = 1;
      MPI_Comm_size( *mpi, &nproc );
      std::vector<int> counts( nproc ), displs( nproc , 0 );
      int nlocal = local.size();
      MPI_Allgather( &nlocal, 1, MPI_INT, counts.data(), 1, MPI_INT, *mpi );
      for(int i=1;i<nproc;i++) displs[i] = displs[i-1] + counts[i-1];
      std::vector<uint64_t> all( displs[nproc-1] + counts[nproc-1] );
      MPI_Allgatherv( local.data(), nlocal, MPI_UINT64_T, all.data(), counts.data(), displs.data(), MPI_UINT64_T, *mpi );
      const size_t n_cand = all.size() / 2;
      std::vector< std::pair<uint64_t,uint64_t> > cand( n_cand );
      for(size_t i=0;i<n_cand;i++) cand[i] = { all[2*i] , all[2*i+1] };
      std::sort( cand.begin(), cand.end() );

      const long n_new = std::max( 0L , *count - n_seeds_old );
      if( size_t(n_new) > n_cand )
      {
        fatal_error() << "polymerisation_seeds : "<<n_new<<" seeds to draw ("<<*count<<" wanted, "<<n_seeds_old<<" present) but only "
                      << n_cand<<" free donors of class "<<class_min << std::endl;
      }
      if( *count < n_seeds_old )
      {
        lout << "polymerisation_seeds : warning, "<<n_seeds_old<<" seeds already present, more than count = "<<*count<<" : none added" << std::endl;
      }

      // partial Fisher-Yates : the first n_new entries are the draw (64 bit generator, modulo bias < n_cand / 2^64)
      std::mt19937_64 rng( *random_seed );
      for(size_t i=0;i<size_t(n_new);i++)
      {
        const size_t j = i + size_t( rng() % uint64_t(n_cand-i) );
        std::swap( cand[i] , cand[j] );
      }
      std::unordered_set<uint64_t> seed_ids, seed_monomers;
      for(size_t i=0;i<size_t(n_new);i++) { seed_ids.insert( cand[i].first ); seed_monomers.insert( cand[i].second ); }
      if( seed_monomers.size() != seed_ids.size() )
      {
        lout << "polymerisation_seeds : warning, "<<seed_ids.size()<<" seeds drawn in "<<seed_monomers.size()<<" monomers" << std::endl;
      }

      // new seeds, other reactive atoms of their monomers terminated
      long n_set[2] = { 0 , 0 }; // seeds , terminated atoms
      for(size_t c=0;c<n_cells;c++) if( ! grid->is_ghost_cell(c) )
      {
        const size_t n = cells[c].size();
        for(size_t p=0;p<n;p++)
        {
          uint64_t& s = cells[c][ps_field][p];
          const int r = polymer_reactivity( s );
          if( r == POLY_INERT || seed_monomers.count( polymer_monomer(s) ) == 0 ) continue;
          const int cls = polymer_class( r );
          if( seed_ids.count( cells[c][id_field][p] ) ) { s = polymer_set_reactivity( s , polymer_code(cls,POLY_SEED) ); ++ n_set[0]; }
          else if( polymer_is_old_acceptor(r) || polymer_is_old_donor(r) ) {}
          else if( polymer_is_free_acceptor(r) || polymer_is_old_free_acceptor(r) ) { s = polymer_set_reactivity( s , polymer_code(cls,POLY_OLD_ACCEPTOR) ); ++ n_set[1]; }
          else { s = polymer_set_reactivity( s , polymer_code(cls,POLY_OLD_DONOR) ); ++ n_set[1]; }
        }
      }
      MPI_Allreduce( MPI_IN_PLACE, n_set, 2, MPI_LONG, MPI_SUM, *mpi );
      lout << "polymerisation_seeds : "<<n_set[0]<<" seeds drawn among "<<n_cand<<" free donors of class "<<class_min
           << " ("<<n_seeds_old<<" seeds already present, "<<n_set[1]<<" atoms of their monomers terminated)" << std::endl;
    }
  };

  template<class GridT> using PolymerisationSeedsTmpl = PolymerisationSeeds<GridT>;

  ONIKA_AUTORUN_INIT(polymerisation_seeds)
  {
    OperatorNodeFactory::instance()->register_factory( "polymerisation_seeds", make_grid_variant_operator< PolymerisationSeedsTmpl > );
  }

}

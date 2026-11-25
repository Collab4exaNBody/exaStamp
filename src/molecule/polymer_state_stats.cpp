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
#include <onika/log.h>

#include <exaStamp/molecule/polymer_state.h>
#include <exaStamp/molecule/mol_connectivity.h>
#include <exaStamp/molecule/polymerisation_utils.h>

#include <algorithm>
#include <map>
#include <vector>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_polystate, field::_idmol > >
  class PolymerStateStats : public OperatorNode
  {
    ADD_SLOT( MPI_Comm        , mpi            , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT           , grid           , INPUT , REQUIRED );
    ADD_SLOT( ChemicalBonds   , chemical_bonds , INPUT , OPTIONAL , DocString{"Bonds, counted if given"} );
    ADD_SLOT( bool            , link_lengths   , INPUT , false , DocString{"Also print the lengths of the bonds created by polymerisation (min, median, max)"} );
    ADD_SLOT( Domain          , domain         , INPUT , OPTIONAL );
    ADD_SLOT( IdMap           , id_map         , INPUT , OPTIONAL );
    ADD_SLOT( IdMapGhosts     , id_map_ghosts  , INPUT , OPTIONAL );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Prints the number of atoms in each polymerisation state (reactivity) and the number of monomers and molecules,
summed over MPI processes.
)EOF";
    }

    inline void execute () override final
    {
      static constexpr int NCODES = 1200; // codes from POLY_INERT to 4 * 100 + 99
      std::vector<unsigned long long> count( NCODES , 0 );
      std::vector<uint64_t> monomers, molecules;
      const size_t n_cells = grid->number_of_cells();
      auto cells = grid->cells();
      for(size_t c=0;c<n_cells;c++)
      {
        if( grid->is_ghost_cell(c) ) continue;
        const size_t n = cells[c].size();
        const uint64_t* __restrict__ ps = cells[c][field::polystate];
        const uint64_t* __restrict__ im = cells[c][field::idmol];
        for(size_t p=0;p<n;p++)
        {
          const int r = polymer_reactivity( ps[p] );
          const int i = r - POLY_INERT;
          if( i >= 0 && i < NCODES ) ++ count[i];
          if( polymer_monomer(ps[p]) != POLY_NO_MONOMER ) monomers.push_back( polymer_monomer(ps[p]) );
          molecules.push_back( im[p] );
        }
      }
      MPI_Allreduce( MPI_IN_PLACE, count.data(), NCODES, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );

      // distinct ids over all processes : gather the sorted unique local lists on every process
      auto count_distinct = [this]( std::vector<uint64_t>& v ) -> unsigned long long
      {
        std::sort( v.begin(), v.end() );
        v.erase( std::unique( v.begin(), v.end() ), v.end() );
        int np = 1; MPI_Comm_size( *mpi, &np );
        int n = v.size();
        std::vector<int> sizes(np), displ(np,0);
        MPI_Allgather( &n, 1, MPI_INT, sizes.data(), 1, MPI_INT, *mpi );
        for(int i=1;i<np;i++) displ[i] = displ[i-1] + sizes[i-1];
        std::vector<uint64_t> all( displ[np-1] + sizes[np-1] );
        MPI_Allgatherv( v.data(), n, MPI_UINT64_T, all.data(), sizes.data(), displ.data(), MPI_UINT64_T, *mpi );
        std::sort( all.begin(), all.end() );
        return std::unique( all.begin(), all.end() ) - all.begin();
      };
      const unsigned long long n_monomers = count_distinct( monomers );
      const unsigned long long n_molecules = count_distinct( molecules );

      lout << "polymer state : monomers = "<< n_monomers << " , molecules = " << n_molecules;
      if( chemical_bonds.has_value() )
      {
        unsigned long long nb = chemical_bonds->size();
        MPI_Allreduce( MPI_IN_PLACE, &nb, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );
        lout << " , bonds (all processes, with duplicates of shared bonds) = " << nb;
      }
      lout << std::endl;
      for(int i=0;i<NCODES;i++)
      {
        if( count[i] > 0 ) lout << "  " << polymer_reactivity_name( i + POLY_INERT ) << " : " << count[i] << std::endl;
      }
      if( *link_lengths && domain.has_value() && id_map.has_value() && id_map_ghosts.has_value() ) print_link_lengths();
    }

  private:
    // bonds between a seed side (ANCIENNEGRAINE, ANCIEND) and an acceptor side (ANCIENALIBRE, ANCIENA) atom
    inline void print_link_lengths()
    {
      auto cells = grid->cells();
      const size_t n_cells = grid->number_of_cells();
      const Mat3d xform = domain->xform();
      const bool identity = domain->xform_is_identity();
      std::vector<double> len;
      for(size_t c=0;c<n_cells;c++)
      {
        if( grid->is_ghost_cell(c) ) continue;
        const size_t np = cells[c].size();
        for(size_t pi=0;pi<np;pi++)
        {
          const int r = polymer_reactivity( cells[c][field::polystate][pi] );
          if( ! polymer_is_old_seed(r) && ! polymer_is_old_donor(r) ) continue;
          const Vec3d ri = polymer_position( cells, c, pi, xform, identity );
          for(const auto k : cells[c][field::cmol][pi])
          {
            if( k == POLY_NO_BOND ) continue;
            size_t ck=0, pk=0; Vec3d rk;
            if( ! polymer_closest_image( k, ri, *id_map, *id_map_ghosts, cells, xform, identity, ck, pk, rk ) ) continue;
            const int rr = polymer_reactivity( cells[ck][field::polystate][pk] );
            if( polymer_is_old_free_acceptor(rr) || polymer_is_old_acceptor(rr) ) len.push_back( norm( rk - ri ) );
          }
        }
      }
      int np = 1; MPI_Comm_size( *mpi , &np );
      int n = len.size();
      std::vector<int> sizes(np), displ(np,0);
      MPI_Allgather( &n, 1, MPI_INT, sizes.data(), 1, MPI_INT, *mpi );
      for(int i=1;i<np;i++) displ[i] = displ[i-1] + sizes[i-1];
      std::vector<double> all( displ[np-1] + sizes[np-1] );
      MPI_Allgatherv( len.data(), n, MPI_DOUBLE, all.data(), sizes.data(), displ.data(), MPI_DOUBLE, *mpi );
      std::sort( all.begin(), all.end() );
      if( all.empty() ) { lout << "  polymerisation links : none" << std::endl; return; }
      lout << "  polymerisation links : " << all.size() << " , length min / median / max = " << all.front() << " / " << all[all.size()/2] << " / " << all.back() << std::endl;
    }
  };

  template<class GridT> using PolymerStateStatsTmpl = PolymerStateStats<GridT>;

  ONIKA_AUTORUN_INIT(polymer_state_stats)
  {
    OperatorNodeFactory::instance()->register_factory( "polymer_state_stats", make_grid_variant_operator< PolymerStateStatsTmpl > );
  }

}

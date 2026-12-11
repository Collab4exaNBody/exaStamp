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

// Test operator of the reactive bond list: builds it with a distance cutoff and checks, for the owned atoms, that
// every bond has its reverse (opposite r_ij), and optionally (brute_force) that the bonds are exactly the atoms
// within the cutoff among all the flat atoms (O(N^2), small systems only). Fails the run on any mismatch.

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/particle_species/particle_specie.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>

#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_launch.h>

#include <mpi.h>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  template<class GridT, class = AssertGridHasFields< GridT, field::_type > >
  class ReactiveBondListCheck : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi             , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT , REQUIRED );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( ParticleSpecies           , species         , INPUT , REQUIRED );
    ADD_SLOT( double                    , rcut            , INPUT , REQUIRED , DocString{"bond cutoff"} );
    ADD_SLOT( bool                      , brute_force     , INPUT , false , DocString{"also compare with an O(N^2) search (small systems)"} );
    ADD_SLOT( reactive::BondList        , reactive_check_bonds , PRIVATE );

  public:
    inline void execute() override final
    {
      if( grid->number_of_cells() == 0 ) return;
      const reactive::OnikaLauncher<ReactiveBondListCheck> pec{ this };

      std::vector<int> sp_type( species->size() );
      for(size_t s=0;s<sp_type.size();s++) sp_type[s] = int(s);
      const double rc = *rcut;
      reactive::BondList& bl = *reactive_check_bonds;
      reactive::build_bond_list( *grid, *chunk_neighbors, *domain, sp_type, reactive::KeepWithinCutoff{ rc * rc }, bl, pec );

      // flat atoms owned (not in a ghost cell)
      const size_t ncells = grid->number_of_cells();
      const size_t* poff = grid->cell_particle_offset_data();
      const size_t n = grid->number_of_particles();
      std::vector<char> owned( n , 0 );
      for(size_t c=0;c<ncells;c++) if( ! grid->is_ghost_cell(c) ) for(size_t p=0;p<grid->cell_number_of_particles(c);p++) owned[poff[c]+p] = 1;

      bool consistent = true;
      const int64_t missing_all = reactive::check_bond_list( bl, consistent );
      int64_t owned_bonds = 0, owned_missing = 0, bf_mismatch = 0;
      for(size_t i=0;i<n;i++)
      {
        if( !owned[i] ) continue;
        owned_bonds += bl.offset[i+1] - bl.offset[i];
        for(int64_t q=bl.offset[i];q<bl.offset[i+1];q++) if( bl.rev[q] < 0 ) ++ owned_missing;
      }

      if( *brute_force )
      {
        std::vector<Vec3d> r( n );
        auto* cells = grid->cells();
        for(size_t c=0;c<ncells;c++) for(size_t p=0;p<cells[c].size();p++)
          r[poff[c]+p] = Vec3d{ cells[c][field::rx][p], cells[c][field::ry][p], cells[c][field::rz][p] };
        const Mat3d xf = domain->xform();
        for(size_t i=0;i<n;i++)
        {
          if( !owned[i] ) continue;
          int64_t cnt = 0;
          for(size_t k=0;k<n;k++) if( k != i && norm2( xf * ( r[k] - r[i] ) ) < rc*rc ) ++ cnt;
          if( cnt != bl.offset[i+1] - bl.offset[i] ) ++ bf_mismatch;
        }
      }

      long long loc[5] = { owned_bonds, owned_missing, missing_all, bf_mismatch, consistent ? 0 : 1 }, glob[5];
      MPI_Allreduce( loc, glob, 5, MPI_LONG_LONG, MPI_SUM, *mpi );
      lout << "reactive bond list: rcut=" << rc << " owned bonds=" << glob[0] << " owned without reverse=" << glob[1]
           << " ghost-edge without reverse=" << ( glob[2] - glob[1] ) << " brute-force mismatches=" << glob[3]
           << " inconsistent=" << glob[4] << std::endl;
      if( glob[1] != 0 || glob[3] != 0 || glob[4] != 0 ) fatal_error() << "reactive bond list check FAILED" << std::endl;
      lout << "reactive bond list check OK" << std::endl;
    }
  };

  template<class GridT> using ReactiveBondListCheckTmpl = ReactiveBondListCheck<GridT>;

  ONIKA_AUTORUN_INIT(reactive_bond_list_check)
  {
    OperatorNodeFactory::instance()->register_factory( "reactive_bond_list_check", make_grid_variant_operator<ReactiveBondListCheckTmpl> );
  }
}

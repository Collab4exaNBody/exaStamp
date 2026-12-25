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

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/math/basic_types.h>
#include <onika/memory/allocator.h>
#include <onika/cuda/cuda.h>

#include <exanb/core/grid.h>
#include <exanb/core/grid_algorithm.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/unit_system.h>
#include <exaStamp/reactive/reactive_bond_list.h>
#include <exaStamp/reactive/reactive_launch.h>
#include <exaStamp/analysis_particle/shortest_path_rings.h>
#include <exaStamp/analysis_particle/stats_file.h>

#include <mpi.h>
#include <algorithm>
#include <sstream>
#include <string>
#include <vector>

// Local atomic environment of carbon atoms, classes of Table I of Phys. Rev. Applied 10, 064040 (2018)
namespace exaStamp
{
  using namespace exanb;

  enum CarbonLAEClass : int
  {
    CARBON_LAE_UNKNOWN = 0,
    CARBON_LAE_C1      = 1,
    CARBON_LAE_C2      = 2,
    CARBON_LAE_C3ALPHA = 3,
    CARBON_LAE_C3BETA  = 4,
    CARBON_LAE_C3GAMMA = 5,
    CARBON_LAE_C3DELTA = 6,
    CARBON_LAE_C4      = 7,
    CARBON_LAE_COUNT   = 8
  };

  // one thread per atom
  struct CarbonLAEFunctor
  {
    reactive::BondListView g;
    const uint32_t* cell_of = nullptr;
    IJK dims;
    ssize_t gl = 0;
    int max_ring = 0;
    bool legacy = false;
    bool all_rings = false;             // search the rings of every atom
    double* lae = nullptr;
    double* coord = nullptr;            // optional
    int* ring_count = nullptr;          // optional, max_ring+1 per atom
    int* overflow = nullptr;

    ONIKA_HOST_DEVICE_FUNC inline int coordination(int i) const { return int( g.offset[i+1] - g.offset[i] ); }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t idx ) const
    {
      if( g.type[idx] < 0 ) return;
      const IJK loc = grid_index_to_ijk( dims , size_t( cell_of[idx] ) );
      if( loc.i < gl || loc.i >= dims.i-gl || loc.j < gl || loc.j >= dims.j-gl || loc.k < gl || loc.k >= dims.k-gl ) return;

      const int i = int( idx );
      const int c = coordination( i );
      bool under = false, has4 = false, all3 = true;
      for(int64_t q=g.offset[i];q<g.offset[i+1];q++)
      {
        const int cn = coordination( g.j[q] );
        under = under || cn <= 2;
        has4 = has4 || cn == 4;
        all3 = all3 && cn == 3;
      }

      int cls = CARBON_LAE_UNKNOWN;
      bool need_rings = false;
      if( c == 1 ) cls = CARBON_LAE_C1;
      else if( c == 2 ) cls = CARBON_LAE_C2;
      else if( c == 4 ) cls = CARBON_LAE_C4;
      else if( legacy )
      {
        if( c == 3 && under ) cls = CARBON_LAE_C3DELTA;
        else need_rings = ( c == 3 ) || ( c > 4 && has4 );
      }
      else if( c == 3 )
      {
        if( has4 ) cls = CARBON_LAE_C3GAMMA;
        else if( under ) cls = CARBON_LAE_C3DELTA;
        else need_rings = all3;
      }

      if( need_rings || all_rings )
      {
        int count[ rings::kMaxRingSize + 1 ];
        if( ! rings::count_rings( g, i, max_ring, ! legacy, count ) ) { ONIKA_CU_ATOMIC_STORE( *overflow , 1 ); return; }
        int total = 0;
        for(int L=3;L<=max_ring;L++) total += count[L];
        const int n6 = count[6];
        const int other = total - n6;
        if( need_rings && legacy )
        {
          if( n6 == 3 && has4 ) cls = CARBON_LAE_C3GAMMA;
          else if( n6 == 3 && c == 3 ) cls = CARBON_LAE_C3ALPHA;
          else if( c == 3 && total == 3 && other > 0 ) cls = CARBON_LAE_C3BETA;
        }
        else if( need_rings )
        {
          if( n6 >= 3 ) cls = CARBON_LAE_C3ALPHA;
          else if( other > 0 ) cls = CARBON_LAE_C3BETA;
        }
        if( ring_count != nullptr ) for(int L=0;L<=max_ring;L++) ring_count[ idx * (max_ring+1) + L ] = count[L];
      }

      lae[idx] = cls;
      if( coord != nullptr ) coord[idx] = c;
    }
  };

  // number of rings of one size -> flat grid field
  struct CarbonLAERingColumnFunctor
  {
    const int* ring_count = nullptr;
    size_t stride = 0;
    size_t column = 0;
    double* out = nullptr;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const { out[i] = ring_count[ i * stride + column ]; }
  };

  template<class GridT, class = AssertGridHasFields< GridT, field::_type > >
  class ComputeCarbonLAE : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi               , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid              , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain            , INPUT , Domain{} );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors   , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( ParticleSpecies           , species           , INPUT , ParticleSpecies{} );
    ADD_SLOT( double                    , rcut_bond         , INPUT , EXASTAMP_CONST_QUANTITY( 1.85 * ang ) , DocString{"Bond cutoff"} );
    ADD_SLOT( long                      , max_ring_size     , INPUT , 8 , DocString{"Largest ring searched, 6 to 16. The ghost layer must be at least max(2, max_ring_size/2) * rcut_bond"} );
    ADD_SLOT( std::string               , carbon_type       , INPUT , std::string("") , DocString{"Name of the carbon species, atoms of the other species are ignored (no bonds, class 0). Empty: all species"} );
    ADD_SLOT( bool                      , legacy_rules      , INPUT , false , DocString{"Alternative classification rules, see the documentation"} );
    ADD_SLOT( bool                      , ring_stats        , INPUT , false , DocString{"Search the rings of all atoms and print the number of rings of each size"} );
    ADD_SLOT( std::string               , lae_field         , INPUT , std::string("carbon_lae") , DocString{"Name of the resulting per-particle class field"} );
    ADD_SLOT( std::string               , coordination_field, INPUT , std::string("") , DocString{"If not empty, also store the coordination in this field"} );
    ADD_SLOT( std::string               , ring_field_prefix , INPUT , std::string("") , DocString{"If not empty, search the rings of all atoms and store the number of rings of size L through each atom in the field prefix + L"} );
    ADD_SLOT( long                      , timestep          , INPUT , 0 );
    ADD_SLOT( double                    , physical_time     , INPUT , 0.0 );
    ADD_SLOT( std::string               , stats_file        , INPUT , std::string("") , DocString{"If not empty, CSV file receiving one line of statistics per call"} );
    ADD_SLOT( bool                      , stats_append      , INPUT , false , DocString{"Continue an existing stats_file (restart) instead of starting a new one"} );
    ADD_SLOT( double                    , rcut_max          , INPUT_OUTPUT , 0.0 , DocString{"Updated max rcut"} );
    ADD_SLOT( double                    , ghost_dist_max    , INPUT_OUTPUT , 0.0 , DocString{"Updated ghost layer thickness"} );
    ADD_SLOT( reactive::BondList        , carbon_bonds      , PRIVATE );

    static inline void check_field_name( const std::string& name )
    {
      if( name.empty() || name.size() > 15 ) fatal_error() << "compute_carbon_lae: field name '" << name << "' must have 1 to 15 characters" << std::endl;
    }

    inline double* zero_field( const std::string& name )
    {
      double * a = grid->flat_array_data( field::mk_generic_real( name ) );
      std::fill( a , a + grid->number_of_particles() , 0.0 );
      return a;
    }

  public:
    // runs for its log even if its fields are not used
    inline bool is_sink() const override final { return true; }

    inline void execute () override final
    {
      const int max_ring = static_cast<int>( *max_ring_size );
      if( max_ring < 6 || max_ring > rings::kMaxRingSize ) fatal_error() << "compute_carbon_lae: max_ring_size must be in [6;" << rings::kMaxRingSize << "]" << std::endl;
      check_field_name( *lae_field );
      if( ! coordination_field->empty() ) check_field_name( *coordination_field );
      std::vector<std::string> ring_fields; // by ring size
      if( ! ring_field_prefix->empty() )
      {
        for(int L=0;L<=max_ring;L++) ring_fields.push_back( *ring_field_prefix + std::to_string(L) );
        check_field_name( ring_fields.back() );
      }

      const double rc = *rcut_bond;
      const double ghost_needed = std::max( 2 , max_ring / 2 ) * rc;
      if( grid->number_of_cells() == 0 ) // initialization: set the neighbor and ghost distances
      {
        *rcut_max = std::max( *rcut_max , rc );
        *ghost_dist_max = std::max( *ghost_dist_max , ghost_needed );
        return;
      }
      const double tol = 1.0 - 1.0e-12;
      if( *rcut_max < rc * tol || std::max( *ghost_dist_max , *rcut_max ) < ghost_needed * tol )
      {
        fatal_error() << "compute_carbon_lae: needs rcut_max >= " << rc << " ang and ghost_dist_max >= " << ghost_needed << " ang, got "
                      << *rcut_max << " and " << *ghost_dist_max << ". Add compute_carbon_lae to init_parameters, or set them in global" << std::endl;
      }

      std::vector<int> sp_type( species->size() , 0 );
      if( ! carbon_type->empty() )
      {
        bool found = false;
        for(size_t s=0;s<species->size();s++)
        {
          const bool is_c = species->at(s).name() == *carbon_type;
          sp_type[s] = is_c ? 0 : -1;
          found = found || is_c;
        }
        if( ! found ) fatal_error() << "compute_carbon_lae: no species named '" << *carbon_type << "'" << std::endl;
      }

      const reactive::OnikaLauncher<ComputeCarbonLAE> pec{ this };
      reactive::BondList& bl = *carbon_bonds;
      reactive::build_bond_list( *grid, *chunk_neighbors, *domain, sp_type, reactive::KeepWithinCutoff{ rc * rc }, bl, pec );

      const size_t n = grid->number_of_particles();
      const size_t stride = max_ring + 1;
      const bool store_rings = *ring_stats || ! ring_fields.empty();
      onika::memory::CudaMMVector<int> ring_count;
      if( store_rings ) ring_count.assign( std::max( n , size_t(1) ) * stride , 0 );
      onika::memory::CudaMMVector<int> overflow;
      overflow.assign( 1 , 0 );

      // ghost particles are not computed and stay zero
      CarbonLAEFunctor func;
      func.g = bl.view();
      func.cell_of = bl.cell_of.data();
      func.dims = grid->dimension();
      func.gl = grid->ghost_layers();
      func.max_ring = max_ring;
      func.legacy = *legacy_rules;
      func.all_rings = store_rings;
      func.lae = zero_field( *lae_field );
      if( ! coordination_field->empty() ) func.coord = zero_field( *coordination_field );
      if( store_rings ) func.ring_count = ring_count.data();
      func.overflow = overflow.data();
      pec.flat( n , func , "carbon_lae" );
      if( overflow[0] != 0 )
      {
        fatal_error() << "compute_carbon_lae: more than " << rings::kMaxNodes << " atoms within " << max_ring/2 << " bonds of an atom (reduce max_ring_size or rcut_bond)" << std::endl;
      }

      if( ! ring_fields.empty() )
      {
        for(int L=3;L<=max_ring;L++)
        {
          double* out = zero_field( ring_fields[L] );
          pec.flat( n , CarbonLAERingColumnFunctor{ ring_count.data(), stride, size_t(L), out } , "carbon_lae_rings" );
        }
      }

      // log: totals over all ranks
      std::vector<long long> total( CARBON_LAE_COUNT + stride , 0 );
      const size_t * poff = grid->cell_particle_offset_data();
      for(size_t c=0;c<grid->number_of_cells();c++)
      {
        if( grid->is_ghost_cell(c) ) continue;
        for(size_t p=poff[c];p<poff[c+1];p++)
        {
          if( bl.type[p] < 0 ) continue;
          ++ total[ static_cast<int>( func.lae[p] ) ];
          if( store_rings ) for(size_t L=3;L<stride;L++) total[ CARBON_LAE_COUNT + L ] += ring_count[ p*stride + L ];
        }
      }
      MPI_Allreduce( MPI_IN_PLACE , total.data() , int(total.size()) , MPI_LONG_LONG , MPI_SUM , *mpi );
      static const char* names[CARBON_LAE_COUNT] = { "unknown", "C1", "C2", "C3alpha", "C3beta", "C3gamma", "C3delta", "C4" };
      lout << "compute_carbon_lae:";
      for(int c=0;c<CARBON_LAE_COUNT;c++) lout << " " << names[c] << "=" << total[c];
      lout << std::endl;
      if( *ring_stats )
      {
        lout << "compute_carbon_lae: rings";
        for(size_t L=3;L<stride;L++) lout << " " << L << ":" << total[ CARBON_LAE_COUNT + L ] / static_cast<long long>(L); // each ring is seen by its L atoms
        lout << std::endl;
      }

      int rank = 0;
      MPI_Comm_rank( *mpi , &rank );
      if( rank == 0 && ! stats_file->empty() )
      {
        std::ostringstream columns, values;
        long long natoms = 0;
        for(int c=0;c<CARBON_LAE_COUNT;c++) natoms += total[c];
        columns << "atoms"; values << natoms;
        for(int c=0;c<CARBON_LAE_COUNT;c++) { columns << "," << names[c]; values << "," << total[c]; }
        if( *ring_stats ) for(size_t L=3;L<stride;L++) { columns << ",ring" << L; values << "," << total[ CARBON_LAE_COUNT + L ] / static_cast<long long>(L); }
        write_stats_line( "compute_carbon_lae" , *stats_file , *stats_append , *timestep , *physical_time , columns.str() , values.str() );
      }
    }

    inline std::string documentation() const override final
    {
      return R"EOF(

Local atomic environment of carbon atoms, stored in a per-particle grid field (default carbon_lae):
  0 unknown
  1 C1      1 bond
  2 C2      2 bonds
  3 C3alpha 3 bonds, in 3 hexagonal rings
  4 C3beta  3 bonds, all neighbors with 3 bonds, not C3alpha, in at least one non hexagonal ring
  5 C3gamma 3 bonds, at least one neighbor with 4 bonds
  6 C3delta 3 bonds, at least one neighbor with 1 or 2 bonds and none with 4
  7 C4      4 bonds
(Table I of Vukovic et al., Phys. Rev. Applied 10, 064040 (2018), plus C1). Rings are the shortest-path
rings of 3 to max_ring_size atoms made only of atoms with 3 bonds; 8 (octagons) is the largest size of the
paper. Unknown: 0 or more than 4 bonds, or 3 bonds next to a large hole or to an atom with more than 4 bonds.

legacy_rules: true selects older rules: rings of any atoms, C3beta needs exactly 3 rings, C3gamma needs
3 hexagons, C3delta has priority over C3gamma. The ring counts (ring_stats, ring_field_prefix) follow
the same choice of rings.
Owned particles only (run ghost_update_opt on the field if ghosts need it). GPU compatible.

stats_file: one CSV line per call with the timestep, the time and the number of atoms of each class, and of rings
of each size with ring_stats. A run starts a new file, unless stats_append is true: an existing file is then
continued, without its lines at or after the current timestep.

The ghost layer must be at least max_ring_size/2 * rcut_bond (7.4 ang by default). Running the operator
in init_parameters, when the grid is still empty, sets it. Give rcut_bond and max_ring_size in global,
so that both calls use the same values.

YAML example:

global:
  rcut_bond: 1.85 ang
  max_ring_size: 8
  simulation_analysis_frequency: 100

init_parameters:
  - compute_carbon_lae

# time evolution, every simulation_analysis_frequency steps
perform_analysis:
  - compute_carbon_lae: { ring_stats: true, stats_file: "carbon_lae.csv" }

simulation_epilog:
  - compute_carbon_lae: { coordination_field: coord }
  - timestep_file: "carbon_lae.xyz"
  - write_xyz: { fields: [ id, carbon_lae, coord ] }

)EOF";
    }
  };

  template<class GridT> using ComputeCarbonLAETmpl = ComputeCarbonLAE<GridT>;

  ONIKA_AUTORUN_INIT(compute_carbon_lae)
  {
    OperatorNodeFactory::instance()->register_factory( "compute_carbon_lae", make_grid_variant_operator< ComputeCarbonLAETmpl > );
  }

}

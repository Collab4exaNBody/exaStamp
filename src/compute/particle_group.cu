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
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/grid_algorithm.h>
#include <exanb/grid_cell_particles/particle_region.h>
#include <exaStamp/fields.h>
#include <exaStamp/atom_bond_connectivity.h>
#include <exaStamp/particle_group.h>
#include <exaStamp/restart_extra_state.h>

#include <mpi.h>
#include <vector>
#include <algorithm>
#include <unordered_map>
#include <limits>

namespace exaStamp
{
  using namespace exanb;

  static inline const std::string particle_groups_restart_entry_name = "particle_groups";
  static constexpr uint32_t particle_groups_restart_version = 1;

  // gathers the values of all processes, sorted and unique
  static inline std::vector<uint64_t> allgather_sorted_unique( MPI_Comm comm , const std::vector<uint64_t>& local )
  {
    int np = 1;
    MPI_Comm_size( comm , &np );
    int n = static_cast<int>( local.size() );
    std::vector<int> counts( np , 0 ) , displs( np , 0 );
    MPI_Allgather( &n , 1 , MPI_INT , counts.data() , 1 , MPI_INT , comm );
    size_t total = 0;
    for(int p=0;p<np;p++) { displs[p] = static_cast<int>( total ); total += counts[p]; }
    std::vector<uint64_t> all( total );
    MPI_Allgatherv( local.data() , n , MPI_UINT64_T , all.data() , counts.data() , displs.data() , MPI_UINT64_T , comm );
    std::sort( all.begin() , all.end() );
    all.erase( std::unique( all.begin() , all.end() ) , all.end() );
    return all;
  }

  // gathers (key,value) pairs of all processes, in rank order
  static inline std::vector< std::pair<uint64_t,uint64_t> > allgather_pairs( MPI_Comm comm , const std::vector< std::pair<uint64_t,uint64_t> >& local )
  {
    std::vector<uint64_t> flat; flat.reserve( 2*local.size() );
    for(const auto& [k,v] : local) { flat.push_back(k); flat.push_back(v); }
    int np = 1;
    MPI_Comm_size( comm , &np );
    int n = static_cast<int>( flat.size() );
    std::vector<int> counts( np , 0 ) , displs( np , 0 );
    MPI_Allgather( &n , 1 , MPI_INT , counts.data() , 1 , MPI_INT , comm );
    size_t total = 0;
    for(int p=0;p<np;p++) { displs[p] = static_cast<int>( total ); total += counts[p]; }
    std::vector<uint64_t> all( total );
    MPI_Allgatherv( flat.data() , n , MPI_UINT64_T , all.data() , counts.data() , displs.data() , MPI_UINT64_T , comm );
    std::vector< std::pair<uint64_t,uint64_t> > pairs( total / 2 );
    for(size_t i=0;i<pairs.size();i++) pairs[i] = { all[2*i] , all[2*i+1] };
    return pairs;
  }

  template< class GridT , class = AssertGridHasFields< GridT, field::_id > >
  class ParticleGroupNode : public OperatorNode
  {
    using has_cmol_t = typename GridT::CellParticles::template HasField < field::_cmol > ;
    static constexpr bool has_cmol = has_cmol_t::value;

    ADD_SLOT( MPI_Comm          , mpi                 , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT             , grid                , INPUT );
    ADD_SLOT( ParticleRegions   , particle_regions    , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG , region              , INPUT , OPTIONAL , DocString{"particles selected (all if not set). evaluated once, when the group is defined"} );
    ADD_SLOT( std::string       , name                , INPUT , REQUIRED , DocString{"group name"} );
    ADD_SLOT( std::string       , molecules           , INPUT , OPTIONAL , DocString{"any: whole molecules with at least one atom selected, all: molecules with all their atoms selected, none: atom-wise. molecules are the connected components of the bonds (field cmol). default: any if the grid has bonds, none otherwise"} );
    ADD_SLOT( RestartExtraState , restart_extra_state , INPUT , OPTIONAL , DocString{"state read from a restart file. a group saved there is restored instead of being selected again"} );
    ADD_SLOT( ParticleGroups    , particle_groups     , INPUT_OUTPUT , ParticleGroups{} );

  public:
    inline void execute () override final
    {
      if( restore_from_restart() ) return;

      std::string mode = molecules.has_value() ? *molecules : ( has_cmol ? "any" : "none" );
      if( mode != "any" && mode != "all" && mode != "none" )
      {
        fatal_error() << "particle_group: molecules must be any, all or none (got '"<<mode<<"')" << std::endl;
      }
      if( mode != "none" && ! has_cmol )
      {
        fatal_error() << "particle_group: molecules: "<<mode<<" needs a grid with molecule bonds (field cmol)" << std::endl;
      }

      ParticleRegionCSGShallowCopy prcsg;
      std::string expr = "all";
      if( region.has_value() )
      {
        if( ! particle_regions.has_value() ) fatal_error() << "particle_group: region is defined, but particle_regions has no value" << std::endl;
        if( region->m_nb_operands == 0 ) region->build_from_expression_string( particle_regions->data() , particle_regions->size() );
        prcsg = *region;
        expr = region->m_user_expr;
      }

      const IJK dims = grid->dimension();
      const ssize_t gl = grid->ghost_layers();
      auto cells = grid->cells();

      // atom-wise selection (inner particles only: each particle is seen by exactly one process)
      std::vector<uint64_t> local_ids;
      GRID_FOR_BEGIN( dims-2*gl , _ , loc )
      {
        const size_t i = grid_ijk_to_index( dims , loc + gl );
        const size_t n = cells[i].size();
        for(size_t j=0;j<n;j++)
        {
          const uint64_t id = cells[i][field::id][j];
          const Vec3d r = { cells[i][field::rx][j] , cells[i][field::ry][j] , cells[i][field::rz][j] };
          if( prcsg.contains( r , id ) ) local_ids.push_back( id );
        }
      }
      GRID_FOR_END
      std::vector<uint64_t> ids = allgather_sorted_unique( *mpi , local_ids );

      if constexpr ( has_cmol )
      {
        if( mode != "none" ) ids = select_molecules( ids , mode == "all" );
      }

      ParticleGroup& g = (*particle_groups)[ *name ];
      g.m_ids.assign( ids.begin() , ids.end() );
      g.m_region = expr;
      g.m_molecules = mode;
      lout << "Particle group " << *name << " : " << ids.size() << " particles (region: " << expr << ", molecules: " << mode << ")" << std::endl;
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Defines a named particle group: the particles of a region at the time this operator runs. Membership is then fixed
for the rest of the run, whatever the particles' positions (a geometric region, in contrast, is evaluated again on
every use). Particle ids are not modified, so molecule connectivity stays valid; do not use track_region_particles
on molecular systems, it renumbers ids without updating the molecule bonds (field cmol).

With molecules (grids with bonds, field cmol), 'molecules' selects whole molecules, i.e. connected components of
the bond graph (molecule ids, field idmol, are not used: readers do not always set them):
  any  : molecules with at least one atom in the region (default)
  all  : molecules with all their atoms in the region
  none : atom-wise selection
Groups are saved in restart files and restored by this operator when the restart file holds a group of that name.

example (molecular piston):
===========================
particle_regions:
  - PISTON_BOX:
      bounds: [ [ 0 ang, 0 ang, 0 ang ], [ 20 ang, 200 ang, 200 ang ] ]
+setup_system:
  - particle_group: { name: PISTON, region: PISTON_BOX, molecules: any }
+particle_constraints:
  - freeze_particles: { group: PISTON, velocity: [ 1000 m/s, 0 m/s, 0 m/s ] }
)EOF";
    }

  private:
    // Whole molecules touched by the selected atoms. Molecules are the connected components of the bond graph:
    // each component is labelled with the smallest selected id it contains, by propagating labels along the bonds.
    // Each process expands the bonds of its own particles; proposals are gathered on all processes, which apply them in
    // the same order, so every process holds the same labels. Iterations: about the largest molecule diameter.
    // A bond i-j is followed only if both i and j list it: cmol entries that were never set (0 on grids built without
    // molecules, e.g. lattice) would otherwise bond every atom to atom 0.
    inline std::vector<uint64_t> select_molecules( const std::vector<uint64_t>& selected , bool all_inside )
    {
      static constexpr uint64_t no_bond = std::numeric_limits<uint64_t>::max();
      const IJK dims = grid->dimension();
      const ssize_t gl = grid->ghost_layers();
      auto cells = grid->cells();

      // bonds of the inner particles of this process
      std::unordered_map< uint64_t , AtomBondConnectivity > local_bonds;
      GRID_FOR_BEGIN( dims-2*gl , _ , loc )
      {
        const size_t i = grid_ijk_to_index( dims , loc + gl );
        const size_t n = cells[i].size();
        for(size_t j=0;j<n;j++) local_bonds[ cells[i][field::id][j] ] = cells[i][field::cmol][j];
      }
      GRID_FOR_END

      std::unordered_map< uint64_t , uint64_t > label; // particle id -> molecule label, same on all processes
      std::vector< std::pair<uint64_t,uint64_t> > frontier;
      for(uint64_t id : selected) { label[id] = id; frontier.push_back( { id , id } ); }

      auto lists_bond = [&local_bonds]( uint64_t a , uint64_t b ) -> bool // a is an inner particle of this process
      {
        const auto& c = local_bonds.at( a );
        for(size_t k=0;k<c.size();k++) { if( c[k] == no_bond ) break; if( c[k] == b ) return true; }
        return false;
      };

      size_t iterations = 0;
      size_t one_sided = 0;
      while( ! frontier.empty() )
      {
        ++ iterations;
        // bonds of the frontier particles owned by this process, as (from,to) pairs
        std::vector< std::pair<uint64_t,uint64_t> > bonds;
        for(const auto& [id,lab] : frontier)
        {
          auto it = local_bonds.find( id );
          if( it == local_bonds.end() ) continue;
          for(size_t k=0;k<it->second.size();k++)
          {
            const uint64_t nb = it->second[k];
            if( nb == no_bond ) break;
            if( nb != id ) bonds.push_back( { id , nb } );
          }
        }
        // the owner of 'to' checks that the bond is mutual
        const auto all_bonds = allgather_pairs( *mpi , bonds );
        std::unordered_map< uint64_t , uint64_t > frontier_label( frontier.begin() , frontier.end() );
        std::vector< std::pair<uint64_t,uint64_t> > proposals;
        size_t rejected = 0;
        for(const auto& [from,to] : all_bonds)
        {
          if( local_bonds.find( to ) == local_bonds.end() ) continue;
          if( lists_bond( to , from ) ) proposals.push_back( { to , frontier_label.at(from) } );
          else ++ rejected;
        }
        MPI_Allreduce( MPI_IN_PLACE , &rejected , 1 , MPI_UNSIGNED_LONG , MPI_SUM , *mpi );
        one_sided += rejected;
        const auto all_proposals = allgather_pairs( *mpi , proposals );
        std::unordered_map< uint64_t , uint64_t > next;
        for(const auto& [nb,lab] : all_proposals)
        {
          auto it = label.find( nb );
          if( it == label.end() || lab < it->second )
          {
            label[nb] = lab;
            auto jt = next.find( nb );
            if( jt == next.end() || lab < jt->second ) next[nb] = lab;
          }
        }
        frontier.assign( next.begin() , next.end() );
        std::sort( frontier.begin() , frontier.end() ); // deterministic order, identical on all processes
      }

      // molecules (labels) with an atom outside the selection are rejected in 'all' mode
      std::unordered_map< uint64_t , bool > keep;
      size_t partial = 0;
      for(const auto& [id,lab] : label)
      {
        const bool inside = std::binary_search( selected.begin() , selected.end() , id );
        auto it = keep.find( lab );
        if( it == keep.end() ) keep[lab] = inside;
        else it->second = it->second && inside;
      }
      std::vector<uint64_t> result;
      for(const auto& [lab,k] : keep) if( ! k ) ++ partial;
      for(const auto& [id,lab] : label) if( ! all_inside || keep[lab] ) result.push_back( id );
      std::sort( result.begin() , result.end() );
      ldbg << "particle_group "<< *name <<": "<<keep.size()<<" molecules touched, "<<partial<<" partially inside, "
           << iterations << " propagation steps" << std::endl;
      lout << "Particle group " << *name << " : " << keep.size() << " molecules touched by the region, " << partial << " of them partially inside" << std::endl;
      if( one_sided > 0 ) lout << "Particle group " << *name << " : WARNING: " << one_sided << " one-sided bonds ignored (field cmol not set by the reader ?)" << std::endl;
      return result;
    }

    inline bool restore_from_restart()
    {
      if( ! restart_extra_state.has_value() ) return false;
      const RestartExtraState::Entry* entry = restart_extra_state->find( particle_groups_restart_entry_name );
      if( entry == nullptr ) return false;
      RestartExtraState::Unpacker u { entry->m_data };
      const auto version = u.get<uint32_t>();
      const auto ngroups = u.get<uint64_t>();
      if( version != particle_groups_restart_version ) { lerr << "WARNING: particle groups of the restart file not used (unsupported version)" << std::endl; return false; }
      for(uint64_t k=0;k<ngroups && u.m_ok;k++)
      {
        const std::string gname = u.get_string();
        const std::string gregion = u.get_string();
        const std::string gmols = u.get_string();
        const std::vector<uint64_t> ids = u.get_vector<uint64_t>();
        if( gname == *name )
        {
          ParticleGroup& g = (*particle_groups)[ gname ];
          g.m_ids.assign( ids.begin() , ids.end() );
          g.m_region = gregion;
          g.m_molecules = gmols;
          lout << "Particle group " << gname << " : " << ids.size() << " particles, restored from restart file" << std::endl;
          return true;
        }
      }
      if( ! u.m_ok ) lerr << "WARNING: particle groups of the restart file not used (corrupted data)" << std::endl;
      return false;
    }
  };

  // saves all particle groups in the restart file (called from save_restart_extra_state)
  struct SaveParticleGroupsRestartState : public OperatorNode
  {
    ADD_SLOT( ParticleGroups    , particle_groups     , INPUT , OPTIONAL );
    ADD_SLOT( long              , timestep            , INPUT , REQUIRED );
    ADD_SLOT( RestartExtraState , restart_extra_state , INPUT_OUTPUT , RestartExtraState{} );

    inline void execute () override final
    {
      if( ! particle_groups.has_value() || particle_groups->empty() ) return;
      RestartExtraState::Packer p;
      p.put( particle_groups_restart_version );
      p.put( uint64_t( particle_groups->size() ) );
      for(const auto& [gname,g] : *particle_groups)
      {
        p.put_string( gname );
        p.put_string( g.m_region );
        p.put_string( g.m_molecules );
        p.put_vector( std::vector<uint64_t>( g.m_ids.begin() , g.m_ids.end() ) );
      }
      restart_extra_state->set( particle_groups_restart_entry_name , *timestep , std::move(p.m_data) );
    }
  };

  template<class GridT> using ParticleGroupNodeTmpl = ParticleGroupNode<GridT>;

  ONIKA_AUTORUN_INIT(particle_group)
  {
    OperatorNodeFactory::instance()->register_factory( "particle_group", make_grid_variant_operator< ParticleGroupNodeTmpl > );
    OperatorNodeFactory::instance()->register_factory( "save_particle_groups_restart_state", make_compatible_operator< SaveParticleGroupsRestartState > );
  }

}

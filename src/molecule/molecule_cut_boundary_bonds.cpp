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
#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/particle_id_codec.h>
#include <exaStamp/molecule/id_map.h>
#include <exaStamp/molecule/intramolecular_image.h>

#include <mpi.h>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  template<typename GridT
    , class = AssertGridHasFields< GridT, field::_id, field::_cmol >
    >
  class MoleculeCutBoundaryBonds : public OperatorNode
  {
    ADD_SLOT( MPI_Comm    , mpi           , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( Domain      , domain        , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( GridT       , grid          , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( IdMap       , id_map        , INPUT , REQUIRED );
    ADD_SLOT( IdMapGhosts , id_map_ghosts , INPUT , REQUIRED );
    ADD_SLOT( std::string , direction     , INPUT , std::string("x") , DocString{"axis whose periodic boundary is cut : x, y or z"} );
    ADD_SLOT( bool        , expandable    , INPUT , true , DocString{"domain expandable after the cut (extend_domain grows it when atoms leave it along a non-periodic axis)"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Opens a periodic boundary of a molecular system : the bonds crossing the boundary normal to direction (x, y or z) are
cut, then the domain is made non-periodic along that direction, and expandable (expandable: true, default) so that
extend_domain grows it when atoms leave it. Use it to prepare a free surface, for instance for a shock along x, from
a periodic sample whose molecules (e.g. polymer chains) cross the boundary.
A bond crossing the boundary is :
- cut if both atoms have at least 2 bonds (e.g. a C-C backbone bond) : both atoms lose the bond;
- kept if one atom is terminal (a single bond, e.g. a hydrogen) : the terminal atom is moved to the periodic image
  next to its bonded atom, so that it stays with it (it may be up to one bond length outside the box : the domain
  must be expandable, it is extended at the next particle update; with expandable: false, an error stops the run).
Afterwards, no bond crosses the boundary. Molecules must be renumbered (cut chains become separate molecules) : use
molecule_cut_boundary in config_molecule.msp, which also redistributes particles and updates ghosts. Requires an
orthorhombic domain periodic along direction, id_map and up to date ghost particles (cmol and positions).
)EOF";
    }

    inline void execute () override final
    {
      static constexpr uint64_t no_bond = std::numeric_limits<uint64_t>::max();
      static constexpr uint64_t null_loc = std::numeric_limits<uint64_t>::max();

      int axis = -1;
      if( *direction == "x" || *direction == "X" ) axis = 0;
      else if( *direction == "y" || *direction == "Y" ) axis = 1;
      else if( *direction == "z" || *direction == "Z" ) axis = 2;
      else fatal_error() << "molecule_cut_boundary_bonds: direction must be x, y or z, got '"<<*direction<<"'" << std::endl;

      const bool periodic[3] = { domain->periodic_boundary_x() , domain->periodic_boundary_y() , domain->periodic_boundary_z() };
      if( ! periodic[axis] ) fatal_error() << "molecule_cut_boundary_bonds: the domain is not periodic along "<<*direction<<", nothing to cut" << std::endl;
      if( ! domain->xform_is_identity() ) fatal_error() << "molecule_cut_boundary_bonds: only orthorhombic domains are supported" << std::endl;

      const Vec3d o = domain->origin(), e = domain->extent();
      const double x0 = axis == 0 ? o.x : ( axis == 1 ? o.y : o.z );
      const double L = ( axis == 0 ? e.x : ( axis == 1 ? e.y : e.z ) ) - x0;
      auto fold = [x0,L]( double x ) { return x - L * std::floor( (x - x0) / L ); };

      auto cells = grid->cells_accessor();
      const size_t n_cells = grid->number_of_cells();
      const auto cmol_field = grid->field_accessor( field::cmol );
      const auto ids_field = grid->field_accessor( field::id );
      const auto rx_field = grid->field_accessor( field::rx );
      const auto ry_field = grid->field_accessor( field::ry );
      const auto rz_field = grid->field_accessor( field::rz );
      auto coord = [&]( size_t c , size_t p ) -> double
      {
        return axis == 0 ? cells[c][rx_field][p] : ( axis == 1 ? cells[c][ry_field][p] : cells[c][rz_field][p] );
      };
      auto degree = [&]( size_t c , size_t p ) -> int
      {
        const auto& cm = cells[c][cmol_field][p];
        int d = 0;
        for(size_t k=0;k<cm.size();k++) if( cm[k] != no_bond ) ++ d;
        return d;
      };

      // first pass, read only : decisions are taken on the unmodified bonds (both atoms of a bond decide the same way)
      struct Cut { size_t cell; size_t pos; size_t slot; };
      struct Shift { size_t cell; size_t pos; double x; };
      std::vector<Cut> cuts;
      std::vector<Shift> shifts;
      unsigned long n_cut = 0, n_shift = 0, n_missing = 0, n_double_shift = 0;
      for(size_t c=0;c<n_cells;c++) if( ! grid->is_ghost_cell(c) )
      {
        const size_t n = cells[c].size();
        for(size_t p=0;p<n;p++)
        {
          const uint64_t id = cells[c][ids_field][p];
          const auto& cm = cells[c][cmol_field][p];
          const int deg = degree(c,p);
          const double xi = fold( coord(c,p) );
          bool shifted = false;
          for(size_t k=0;k<cm.size();k++)
          {
            if( cm[k] == no_bond ) continue;
            const uint64_t loc = atom_from_idmap_if_found( cm[k] , *id_map , *id_map_ghosts , null_loc );
            if( loc == null_loc ) { ++ n_missing; continue; }
            size_t cj = 0, pj = 0;
            decode_cell_particle( loc , cj , pj );
            const double xj = fold( coord(cj,pj) );
            if( std::abs( xj - xi ) <= 0.5 * L ) continue; // bond inside the box
            const int deg_j = degree(cj,pj);
            if( deg > 1 && deg_j > 1 )
            {
              cuts.push_back( Cut{c,p,k} );
              if( id < cm[k] ) ++ n_cut;
            }
            else if( deg == 1 && ( deg_j > 1 || id > cm[k] ) )
            {
              // terminal atom : moved next to its bonded atom
              if( shifted ) { ++ n_double_shift; continue; }
              shifts.push_back( Shift{ c , p , xi + L * std::round( (xj - xi) / L ) } );
              shifted = true;
              ++ n_shift;
            }
          }
        }
      }

      unsigned long counts[4] = { n_cut , n_shift , n_missing , n_double_shift };
      MPI_Allreduce( MPI_IN_PLACE, counts, 4, MPI_UNSIGNED_LONG, MPI_SUM, *mpi );
      if( counts[2] > 0 ) fatal_error() << "molecule_cut_boundary_bonds: "<<counts[2]<<" bonded atoms not found (owned or ghost) : ghost layer too thin ?" << std::endl;
      if( counts[3] > 0 ) fatal_error() << "molecule_cut_boundary_bonds: internal error, "<<counts[3]<<" terminal atoms with several bonds" << std::endl;

      // second pass : apply
      // bond slots must stay packed (empty slots last) : the connectivity extraction stops at the first empty slot
      for(const auto& cut : cuts) cells[cut.cell][cmol_field][cut.pos][cut.slot] = no_bond;
      for(const auto& cut : cuts)
      {
        auto& cm = cells[cut.cell][cmol_field][cut.pos];
        size_t m = 0;
        for(size_t k=0;k<cm.size();k++) if( cm[k] != no_bond ) cm[m++] = cm[k];
        for(;m<cm.size();m++) cm[m] = no_bond;
      }
      for(const auto& s : shifts)
      {
        if( axis == 0 ) cells[s.cell][rx_field][s.pos] = s.x;
        else if( axis == 1 ) cells[s.cell][ry_field][s.pos] = s.x;
        else cells[s.cell][rz_field][s.pos] = s.x;
      }

      // the boundary is open from now on : a periodic domain would fold the moved terminal atoms back
      if( axis == 0 ) domain->set_periodic_boundary_x( false );
      if( axis == 1 ) domain->set_periodic_boundary_y( false );
      if( axis == 2 ) domain->set_periodic_boundary_z( false );
      if( ! *expandable && counts[1] > 0 )
      {
        fatal_error() << "molecule_cut_boundary_bonds: "<<counts[1]<<" terminal atoms are moved outside the box, the domain must be expandable (expandable: true)" << std::endl;
      }
      domain->set_expandable( *expandable );

      lout << "molecule_cut_boundary_bonds: "<<*direction<<" boundary opened, "<<counts[0]<<" bonds cut, "
           <<counts[1]<<" terminal atoms moved next to their bonded atom, domain expandable: "<<std::boolalpha<<*expandable << std::endl;
    }
  };


  template<typename GridT
    , class = AssertGridHasFields< GridT, field::_id, field::_cmol >
    >
  class MoleculeCheckBonds : public OperatorNode
  {
    ADD_SLOT( MPI_Comm    , mpi           , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( Domain      , domain        , INPUT , REQUIRED );
    ADD_SLOT( GridT       , grid          , INPUT , REQUIRED );
    ADD_SLOT( IdMap       , id_map        , INPUT , REQUIRED );
    ADD_SLOT( IdMapGhosts , id_map_ghosts , INPUT , REQUIRED );
    ADD_SLOT( double      , max_length    , INPUT , 3.0 , DocString{"largest bond length allowed (closest periodic image)"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Checks the bonds (cmol field) and stops with an error if : a bonded atom is neither owned nor a ghost, a bond is
one-sided (the bonded atom does not list the atom back), a bond is longer than max_length (closest periodic image,
default 3 A), or an atom has an empty bond slot before a bond (slots must be packed : the connectivity extraction
stops at the first empty slot). Requires id_map and up to date ghost particles (cmol and positions).
)EOF";
    }

    inline void execute () override final
    {
      static constexpr uint64_t no_bond = std::numeric_limits<uint64_t>::max();
      static constexpr uint64_t null_loc = std::numeric_limits<uint64_t>::max();
      const IntramolecularImageBuilder image_builder( *domain );
      auto cells = grid->cells_accessor();
      const size_t n_cells = grid->number_of_cells();
      const auto cmol_field = grid->field_accessor( field::cmol );
      const auto ids_field = grid->field_accessor( field::id );
      auto pos = [&]( size_t c , size_t p ) { return Vec3d{ cells[c][field::rx][p] , cells[c][field::ry][p] , cells[c][field::rz][p] }; };
      unsigned long n_bonds = 0, n_missing = 0, n_one_sided = 0, n_long = 0, n_holes = 0;
      double lmax = 0.0;
      for(size_t c=0;c<n_cells;c++) if( ! grid->is_ghost_cell(c) )
      {
        const size_t n = cells[c].size();
        for(size_t p=0;p<n;p++)
        {
          const uint64_t id = cells[c][ids_field][p];
          const auto& cm = cells[c][cmol_field][p];
          for(size_t k=1;k<cm.size();k++) if( cm[k-1] == no_bond && cm[k] != no_bond )
          {
            if( n_holes < 10 ) lout << "molecule_check_bonds: atom "<<id<<" : empty bond slot before a bond (slots must be packed)" << std::endl;
            ++ n_holes; break;
          }
          for(size_t k=0;k<cm.size();k++)
          {
            if( cm[k] == no_bond ) continue;
            ++ n_bonds;
            const uint64_t loc = atom_from_idmap_if_found( cm[k] , *id_map , *id_map_ghosts , null_loc );
            if( loc == null_loc )
            {
              if( n_missing < 10 ) lout << "molecule_check_bonds: atom "<<id<<" at "<<pos(c,p)<<" : bonded atom "<<cm[k]<<" not found" << std::endl;
              ++ n_missing; continue;
            }
            size_t cj = 0, pj = 0;
            decode_cell_particle( loc , cj , pj );
            const auto& cmj = cells[cj][cmol_field][pj];
            bool back = false;
            for(size_t l=0;l<cmj.size();l++) if( cmj[l] == id ) back = true;
            if( ! back )
            {
              if( n_one_sided < 10 ) lout << "molecule_check_bonds: bond "<<id<<" -> "<<cm[k]<<" is one-sided" << std::endl;
              ++ n_one_sided;
            }
            const double len = image_builder.physical_norm( image_builder.closest_delta( pos(cj,pj) - pos(c,p) ) );
            lmax = std::max( lmax , len );
            if( len > *max_length )
            {
              if( n_long < 10 ) lout << "molecule_check_bonds: bond "<<id<<" -> "<<cm[k]<<" length "<<len<<" at "<<pos(c,p) << std::endl;
              ++ n_long;
            }
          }
        }
      }
      unsigned long counts[5] = { n_bonds , n_missing , n_one_sided , n_long , n_holes };
      MPI_Allreduce( MPI_IN_PLACE, counts, 5, MPI_UNSIGNED_LONG, MPI_SUM, *mpi );
      MPI_Allreduce( MPI_IN_PLACE, &lmax, 1, MPI_DOUBLE, MPI_MAX, *mpi );
      lout << "molecule_check_bonds: "<<counts[0]/2<<" bonds, longest "<<lmax<<", "<<counts[1]<<" missing, "
           <<counts[2]<<" one-sided, "<<counts[3]<<" longer than "<<*max_length<<", "<<counts[4]<<" atoms with unpacked bond slots" << std::endl;
      if( counts[1] + counts[2] + counts[3] + counts[4] > 0 ) fatal_error() << "molecule_check_bonds: wrong bonds" << std::endl;
      lout << "molecule_check_bonds: OK" << std::endl;
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(molecule_cut_boundary_bonds)
  {
    OperatorNodeFactory::instance()->register_factory( "molecule_cut_boundary_bonds", make_grid_variant_operator< MoleculeCutBoundaryBonds > );
    OperatorNodeFactory::instance()->register_factory( "molecule_check_bonds", make_grid_variant_operator< MoleculeCheckBonds > );
  }

}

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

#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/check_particles_inside_cell.h>
#include <onika/math/basic_types_stream.h>
#include <onika/math/basic_types_operators.h>
#include <onika/math/basic_types_yaml.h>
#include <onika/math/basic_types_accessors.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/file_utils.h>
#include <onika/log.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/molecule/molecule_species.h>
#include <exaStamp/molecule/polymer_state.h>
#include <exaStamp/molecule/lattice_molecule.h>
#include <exaStamp/lattice/lattice_orientation.h>
#include <exaStamp/lattice/lattice_options.h>
#include <exaStamp/molecule/molecule_builder.h>
#include <exanb/grid_cell_particles/particle_region.h>

#include <vector>
#include <string>
#include <limits>
#include <numeric>
#include <set>
#include <algorithm>
#include <sstream>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  template<typename GridT>
  class LatticeMolecule : public OperatorNode
  {
    using StringVector = std::vector<std::string>;

    ADD_SLOT( MPI_Comm              , mpi                 , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( Domain                , domain              , INPUT_OUTPUT );
    ADD_SLOT( GridT                 , grid                , INPUT_OUTPUT );
    ADD_SLOT( ParticleSpecies       , species             , INPUT , REQUIRED , DocString{"Declared species"} );
    ADD_SLOT( MoleculeSpeciesVector , molecules           , INPUT_OUTPUT , MoleculeSpeciesVector{} , DocString{"Molecule descriptions"} );

    ADD_SLOT( CrystalCell   , cell                , INPUT , OPTIONAL , DocString{"Crystal cell : a, b, c (ang by default) and alpha, beta, gamma (degree by default, 90 if omitted). a is along x, b in the xy plane"} );
    ADD_SLOT( std::string           , space_group         , INPUT , OPTIONAL , DocString{"Space group name (Hermann-Mauguin, standard setting), e.g. P-1, P21/c, P21/n, Pbca"} );
    ADD_SLOT( StringVector          , symmetry_operations , INPUT , OPTIONAL , DocString{"Symmetry operations as in CIF files, e.g. [ \"x,y,z\", \"-x+1/2,y+1/2,-z+1/2\" ]. Exclusive with space_group"} );
    ADD_SLOT( IJK                   , repeat              , INPUT , IJK{1,1,1} , DocString{"Number of (super)cells along the three cell vectors"} );
    ADD_SLOT( LatticeMoleculeTemplateInputs , templates   , INPUT , OPTIONAL , DocString{"Molecule templates : name, atoms (inline) or file (.mol, .mol2), bonds, ... (see the documentation)"} );
    ADD_SLOT( LatticeMoleculeCifInput , cif               , INPUT , OPTIONAL , DocString{"Crystal from a CIF file, instead of cell, symmetry and templates : { file, name, block, species_key, species_map, bond_tolerance }"} );
    ADD_SLOT( double                , symmetry_tolerance  , INPUT , 0.1 , DocString{"Distance (ang) under which two atoms of symmetry images coincide : an image equal to an existing molecule is dropped (molecule on a special position)"} );

    ADD_SLOT( LatticeOrientation , orientation    , INPUT , OPTIONAL , DocString{"Oriented supercell : { plane: [h,k,l], x_direction: [u,v,w], max_index: 6 }. The plane (hkl) is normal to z, x_direction (a lattice direction of the plane, default the shortest) is along x"} );
    ADD_SLOT( LatticeSupercell , supercell        , INPUT , OPTIONAL , DocString{"Explicit supercell : three integer vectors in the basis (a, b, c), [ [n11,n12,n13], [n21,n22,n23], [n31,n32,n33] ]. The first is along x, the second in the xy plane. Exclusive with orientation"} );
    ADD_SLOT( Vec3d                 , size                , INPUT , OPTIONAL , DocString{"Target lengths along the three (super)cell vectors (ang) : the repeat is the nearest number of cells, instead of repeat"} );
    ADD_SLOT( std::string           , termination         , INPUT , std::string("none") , DocString{"Position of the faces normal to the third cell vector : none, auto (the plane that crosses the fewest molecules, then the farthest from any atom) or a fraction of the third cell vector"} );
    ADD_SLOT( double                , extension           , INPUT , 0.0 , DocString{"Length (ang) added to the box along the third cell vector, left empty above the crystal (e.g. to insert another phase with lattice_molecule append or insert_molecules)"} );
    ADD_SLOT( bool                  , append              , INPUT , false , DocString{"Keep the domain and the existing particles : the crystal is tiled over the domain (inside region), new molecules get the next atom ids and molecule ids"} );
    ADD_SLOT( double                , min_distance        , INPUT , 0.0 , DocString{"append : a molecule with an atom closer than this distance (ang) to an atom that existed before is not created (0 : no test). The molecules of the crystal are not tested against each other"} );
    ADD_SLOT( LatticeBicrystal , bicrystal        , INPUT , OPTIONAL , DocString{"In-plane supercell chosen for a second crystal : { cell, plane, x_direction, max_index, max_strain: 0.02, min_length: 25 ang, max_length: 60 ang, parallel: { first, second }, misorientation, objective, candidates: 5, directions }. B1, B2 are lattice vectors of this crystal (unstrained) that the plane of the second crystal fits within max_strain. Replaces repeat along A1, A2; use match in the append of the second crystal"} );
    ADD_SLOT( LatticeMatch  , match               , INPUT , OPTIONAL , DocString{"append : match the plane of the crystal to the first two domain vectors (true or { max_strain: 0.02, max_index: 12, twist: free | angle, directions: [ [u,v,w], [u,v,w] ] }) : the crystal becomes periodic in the domain, its molecule centres take a small in-plane strain, molecules are rotated rigidly"} );
    ADD_SLOT( long                  , layers              , INPUT , OPTIONAL , DocString{"append : number of whole layers (cells along A3) of the crystal, from its lower face : a clean upper face, no region needed. With gap and without layers, as many layers as fit below the next existing atoms, gap included"} );
    ADD_SLOT( double                , gap                 , INPUT , OPTIONAL , DocString{"append : distance (ang, along z) from the highest existing atom (the top of the slab below the largest empty space) to the lowest atom of the crystal; replaces origin.z. The gap at the upper face, through the periodic boundary, is printed with the extension change that would make it equal"} );
    ADD_SLOT( Vec3d                 , origin              , INPUT , OPTIONAL , DocString{"append : origin of the crystal lattice (ang, physical frame, default the domain origin). With termination, the crystal face is the plane z = origin.z"} );
    ADD_SLOT( ParticleRegions       , particle_regions    , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG     , region              , INPUT , OPTIONAL , DocString{"Only the molecules whose centre is in this region (or boolean expression of regions) are created"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Builds a molecular crystal : the unit cell content is generated from molecule templates and the symmetry operations of
a space group, then the unit cell is repeated. The domain (triclinic cell, grid) is computed from the cell parameters
and repeat; the cell_size of the domain operator is used. Every copy of a template is a molecule (dense idmol), bonds
(cmol) come from the template. Symmetry images that coincide with an existing molecule are dropped, so a molecule on a
special position (e.g. on an inversion centre) is given whole and appears once. Each template atom gives a species name
(or a key mapped to one), positions are cartesian (ang, in the frame of the cell : a along x, b in the xy plane) or
fractional. The force field is given separately, with molecule_force_field.

Template keys :
  name        molecule name
  atoms       inline atoms : [ species, x, y, z ] or [ species, x, y, z, charge ]
  file        .mol (MDL V2000), .mol2 (Tripos) or Stamp FAtomes file, instead of atoms
  format      mol, sdf, mol2 or fatomes (default : from the extension, fatomes for names starting with FAtomes)
  molecule    FAtomes : index of the molecule of the file (molecules numbered from the bonds by smallest atom id),
              needed if the file holds several molecules. Atom types (nom) are the species, the Zmatrice neighbour
              order is kept, charges default to the atom charges of the file, Reactivite sets the reactivity
  species_key mol2 column mapped to species : type (default), name or element. In .mol files, the element symbol
  species_map map from file key to species name, e.g. { C.ar: Cno2 }
  species     list of species names, one per atom, overrides the file keys
  coordinates cartesian (default) or fractional
  bonds       list of 1-based atom index pairs [ [1,2], ... ], or auto (distance between covalent radii, species
              need z), default : bonds of the file, auto for inline atoms without bonds or connectivity
  connectivity  instead of bonds : ordered list of the 1-based neighbours of each atom, [ [6,2,7], [3,1,16], ... ].
              The neighbour order sets the atom order of improper torsions; with bonds, neighbours are in the order
              of the bond list
  bond_tolerance  auto bonds : d < bond_tolerance * (r_cov_i + r_cov_j), default 1.15
  charges     species (default) or template (charges of the atoms list or of the mol2 file)
  reactivity  polymerisation reactivity of each atom (ACCEPTEUR, DONNEUR, GRAINE, INERTE, ...), sets polystate

CIF file (cif slot, instead of cell, space_group / symmetry_operations and templates) : the cell, the symmetry
operations (or the space group name) and the atoms of the asymmetric unit are read from the file. The sites are
expanded by symmetry (images closer than symmetry_tolerance are one atom), atoms are bonded by covalent radii across
periodic boundaries and each group of bonded atoms is a molecule. Disordered sites (occupancy < 1, disorder group) and
polymeric or framework crystals are not supported, hydrogen atoms must be in the file. Keys :
  file        CIF file
  name        molecule name of all the molecules
  block       data block name (default : the first block)
  species_key site column mapped to species : label (default, e.g. C1, N2) or symbol (type symbol, e.g. C, N)
  species_map map from site label (or symbol) to species name, e.g. { C1: Cno2, C2: Cnh2, O1: O }
  bond_tolerance  d < bond_tolerance * (r_cov_i + r_cov_j), default 1.15
Neighbours of an atom are ordered as the atoms of the molecule : by site (order of the CIF file), then by symmetry
operation.

Orientation. A periodic box holds a crystal only if its vectors are lattice vectors, so an orientation is a supercell
whose vectors A1, A2, A3 are integer combinations of a, b, c; A1 is put along x and A2 in the xy plane (the crystal
is rotated, not strained, and the box is triclinic in general) :
  orientation   { plane: [h,k,l], x_direction: [u,v,w], max_index: 6 } : the plane (hkl) is normal to z. A1 and A2
                are the shortest, most orthogonal lattice vectors of the plane (A1 = x_direction if given, it must
                satisfy h u + k v + l w = 0), A3 is the vector to the next lattice plane with the smallest tilt from
                the normal (generalized crystal-cutting method, Kroonblawd et al. 2016). The supercell has the volume
                of the cell.
  supercell     [ [n11,n12,n13], [n21,n22,n23], [n31,n32,n33] ] : the vectors A1, A2, A3 in the basis (a, b, c)
                (right-handed). Its volume is |det| cells.
  size          target lengths along A1, A2, A3 : repeat = the nearest number of supercells (at least 1).
  termination   auto : the crystal is shifted along A3 so that the faces z = 0 and z = top cross the fewest molecules,
                as far as possible from any atom (whole molecules are never cut). A number s : the plane at the
                fraction s of A3 becomes the face.
  extension     empty length added along A3 above the crystal (the box is taller, the crystal keeps its lattice) :
                with periodic boundaries the crystal then has two faces (hkl), with the second phase in between.

Regions and append. With region (and particle_regions), only the molecules whose centre is inside are created; atom
ids and molecule ids stay dense. With append: true, the domain and the particles already created are kept : the
(super)cell is tiled over the whole domain from its origin, the molecules whose centre is in the domain and in the
region are created, after the existing ones (atom ids, idmol and molecule types continue). min_distance skips the
molecules that would overlap an atom that existed before. The molecules of the new crystal are not tested against
each other (their contacts, e.g. hydrogen bonds, are those of the crystal), except through the domain boundaries when
the domain vectors are not lattice vectors of the crystal : there, the molecules met through a periodic boundary are
tested too, in the order of the tiling.

Bicrystals (match, with append). For two crystals to share a periodic box, the box vectors of the interface plane, B1
and B2 (the first two domain vectors, in the xy plane : the box of a lattice_molecule crystal), must be lattice
vectors of both. With match, integer vectors p, q of the plane lattice of the new crystal (A1, A2 after orientation)
are searched with |indices| <= max_index such that the map G : p -> B1, q -> B2 is a twist about z (free, or the given
angle within 0.5 degree) times the smallest strain (largest principal strain <= max_strain). The molecule centres are
mapped by G (in the xy plane, z unchanged) and the molecules are rotated by the twist only : their geometry is
unchanged, the crystal is periodic in x and y. The vectors, the twist and the strains are printed. To reduce the
strain, change the repeat (or size) of the first crystal or raise max_index. origin sets the lattice origin of the
new crystal : with termination auto, its lower face is at z = origin.z, between two molecular layers.
On the first crystal, bicrystal: { cell, plane, x_direction, max_index, max_strain, min_length, max_length } chooses
its in-plane supercell for the second crystal : B1 = i A1 + j A2, B2 = k A1 + l A2 (lattice vectors of the first
crystal, unstrained, lengths in [min_length, max_length], reduced) such that the plane (hkl) of the second crystal
(cell) fits within max_strain; the smallest such box is taken (lower max_strain for a better fit in a larger box).
repeat (or size) then only sets the number of supercells along A3. The append of the second crystal, with match,
finds the same fit. All the in-plane (transverse) directions are searched; bicrystal keys :
  cell, plane, x_direction   the second crystal : cell, interface plane, its reference direction A1' (default the
                             shortest vector of the plane)
  min_length, max_length     lengths of B1 and B2 (ang)
  max_strain                 largest principal strain of the second crystal (default 0.02)
  parallel                   { first: [u,v,w], second: [u,v,w] } : crystal directions along B1 (x), of the first
                             and / or of the second crystal
  misorientation             free (default) or an angle : rotation about the normal from A1 of the first crystal
                             (orientation x_direction, or the shortest vector) to A1' of the second, within
                             misorientation_tolerance (default 0.5 degree)
  objective                  smallest_box (default), smallest_strain or smallest_misorientation, among the fits
                             within max_strain
  candidates                 number of fits printed (default 5), best first, each with its directions and the
                             keys that select it : bicrystal: { directions } and match: { directions }
  directions                 [ [u,v,w], [u,v,w] ] : B1 and B2 as directions of the first crystal (a candidate
                             printed before) : no search of the box
match keys : max_strain, max_index (default 12), twist (free, or the rotation of the crystal frame onto the box frame),
directions [ [u,v,w], [u,v,w] ] : the directions of the crystal mapped onto B1 and B2 (printed by bicrystal).
Spacing of the grains (append) : gap puts the lowest atom of the new crystal that far (along z) above the highest atom
of the existing slab (the atoms below the largest empty space), and layers sets its thickness in whole layers (cells
along A3, from its lower face), so its upper face is clean too. With gap alone, as many layers as fit with a second gap
of at least gap. The gap at the upper face (through the periodic boundary) is printed, with the change of the first
crystal's extension that makes both gaps equal. On the first crystal, bicrystal: { layers: n, gap: g, termination: auto }
computes that extension (for the same crystal as second grain, built as its append will build it : same plane,
x_direction, max_index, termination) : n layers between two gaps g. Append the second crystal with the same gap and
layers. The log of match gives the plane cell of the new crystal in the box : in-plane shifts of origin modulo these
vectors give all the relative positions of the grains (tools/scan_interface.py of exaStamp_GUI scans them). If the domain vectors are not lattice vectors of the crystal, the
crystal is not periodic across the domain boundaries : keep the region away from them.
)EOF";
    }

    inline void execute() override final
    {
      int rank=0, np=1;
      MPI_Comm_rank(*mpi, &rank);
      MPI_Comm_size(*mpi, &np);

      lout << "======== lattice_molecule ========" << std::endl;
      m_supercell = { LatticeIVec3{1,0,0} , LatticeIVec3{0,1,0} , LatticeIVec3{0,0,1} };

      const double tol = *symmetry_tolerance;
      Mat3d H;
      std::vector<SymmetryOperation> ops;
      std::string symmetry_origin;
      std::vector<LatticeMoleculeResolved> tpls;
      std::vector<LatticeMoleculeInstance> ucell;
      std::vector<std::string> moltype_names;

      if( cif.has_value() )
      {
        if( cell.has_value() || space_group.has_value() || symmetry_operations.has_value() || templates.has_value() )
        {
          fatal_error() << "lattice_molecule: with cif, the cell, symmetry and molecules come from the CIF file : remove cell, space_group, symmetry_operations and templates" << std::endl;
        }
        build_from_cif( cif->m_node, tol, H, ops, symmetry_origin, tpls, ucell, moltype_names );
      }
      else
      {
        if( ! cell.has_value() || ! templates.has_value() ) fatal_error() << "lattice_molecule: give cell and templates, or cif" << std::endl;

        // 1. cell and symmetry operations
        H = cell->matrix();
        const Mat3d inv_H = inverse(H);
        if( space_group.has_value() == symmetry_operations.has_value() )
        {
          fatal_error() << "lattice_molecule: give either space_group or symmetry_operations" << std::endl;
        }
        if( space_group.has_value() ) { ops = space_group_operations( *space_group ); symmetry_origin = "space group " + *space_group; }
        else { for(const auto& s : *symmetry_operations) ops.push_back( parse_symmetry_operation(s) ); symmetry_origin = "symmetry_operations"; }
        check_symmetry_group( ops );

        // 2. templates
        for(const auto& in : *templates)
        {
          tpls.push_back( resolve_molecule_template( in.m_node , inv_H , *species , "lattice_molecule" ) );
          tpls.back().m_moltype = moltype_names.size();
          moltype_names.push_back( tpls.back().m_name );
        }

        // 3. unit cell content : images of each template, whole, centre wrapped in the cell, duplicates dropped
        for(size_t t=0;t<tpls.size();t++)
        {
          const auto& tp = tpls[t];
          const size_t na = tp.m_frac.size();
          for(const auto& op : ops)
          {
            LatticeMoleculeInstance mi;
            mi.m_template = t;
            mi.m_operation = op.text;
            mi.m_frac.resize( na );
            Vec3d centre = {0.,0.,0.};
            for(size_t a=0;a<na;a++) { mi.m_frac[a] = op.apply( tp.m_frac[a] ); centre = centre + mi.m_frac[a]; }
            centre = centre / double(na);
            const Vec3d shift = { std::floor(centre.x+1.e-9) , std::floor(centre.y+1.e-9) , std::floor(centre.z+1.e-9) };
            for(auto& f : mi.m_frac) f = f - shift;

            bool duplicate = false;
            for(const auto& other : ucell)
            {
              const int m = count_coincident_atoms( H, mi, tpls[t], other, tpls[other.m_template], tol );
              if( m == 0 ) continue;
              if( other.m_template == int(t) && size_t(m) == na ) { duplicate = true; break; }
              fatal_error() << "lattice_molecule: the image of "<<tp.m_name<<" by '"<<op.text<<"' overlaps the molecule "
                            << tpls[other.m_template].m_name<<" ('"<<other.m_operation<<"') with "<<m<<" atoms closer than "
                            << tol<<" ang : check the template position, the symmetry and symmetry_tolerance" << std::endl;
            }
            if( ! duplicate ) ucell.push_back( std::move(mi) );
          }
        }
      }
      check_close_contacts( H, ucell, tpls );
      const size_t mols_per_ucell = ucell.size();

      // 4. orientation : supercell, written in the frame A1 along x, A2 in the xy plane
      std::string orientation_report, bicrystal_report;
      if( orientation.has_value() && supercell.has_value() ) fatal_error() << "lattice_molecule: give orientation or supercell, not both" << std::endl;
      if( orientation.has_value() || supercell.has_value() || bicrystal.has_value() )
      {
        LatticeIMat3 N = { LatticeIVec3{1,0,0} , LatticeIVec3{0,1,0} , LatticeIVec3{0,0,1} };
        if( orientation.has_value() )
        {
          const auto res = lattice_oriented_supercell( H, orientation->m_plane, orientation->m_x_direction, orientation->m_max_index );
          N = res.m_supercell;
          orientation_report = res.m_report;
        }
        else if( supercell.has_value() )
        {
          N = supercell->m_vectors;
          std::ostringstream s;
          s << "supercell A1 = "<<lattice_ivec_str(N[0])<<" , A2 = "<<lattice_ivec_str(N[1])<<" , A3 = "<<lattice_ivec_str(N[2]);
          orientation_report = s.str();
        }
        if( bicrystal.has_value() )
        {
          const auto& bc = *bicrystal;
          if( ! bc.m_has_cell ) fatal_error() << "lattice_molecule: bicrystal needs the cell of the second crystal" << std::endl;
          LatticeBicrystal bp = bc;
          bp.m_rectangular = orientation.has_value() && orientation->m_orthogonal;
          const auto bs = lattice_bicrystal_search( H, N, bp, bc.m_cell.matrix() );
          bicrystal_report = bs.m_report;
          LatticeIMat3 N2 = bs.m_N2;
          if( bc.m_orthogonal )
          {
            LatticeIMat3 No; std::string rep;
            if( ! lattice_orthogonal_supercell( bc.m_cell.matrix(), N2, std::max( 12L , bc.m_max_index ), false, No, rep ) ) fatal_error() << "lattice_molecule: bicrystal orthogonal : no lattice vector of the second crystal along the normal" << std::endl;
            N2 = No;
          }
          if( bc.m_layers > 0 )
          {
            // the second crystal is the same crystal (cell, symmetry, molecules) : its oriented, terminated cell gives
            // the z extent of its layers, as the append of the second crystal will build them
            const Mat3d dH = bc.m_cell.matrix() - H;
            double dmax = 0.0;
            for(const double v : { dH.m11,dH.m12,dH.m13,dH.m21,dH.m22,dH.m23,dH.m31,dH.m32,dH.m33 }) dmax = std::max( dmax , std::fabs(v) );
            if( dmax > 1.e-4 ) fatal_error() << "lattice_molecule: bicrystal layers needs the second crystal to be the same crystal (same cell) : for another crystal, give extension instead" << std::endl;
            if( bc.m_gap < 0.0 ) fatal_error() << "lattice_molecule: bicrystal gap must be positive" << std::endl;
            Mat3d H2c = H;
            std::vector<LatticeMoleculeInstance> u2 = ucell;
            apply_supercell( N2, H2c, u2, tpls );
            apply_termination( bc.m_termination, H2c, u2 );
            double lo2 = std::numeric_limits<double>::max(), hi2 = std::numeric_limits<double>::lowest();
            for(const auto& mi : u2) for(const auto& f : mi.m_frac) { const double z = ( H2c * f ).z; lo2 = std::min(lo2,z); hi2 = std::max(hi2,z); }
            m_second_thickness = hi2 - lo2 + ( bc.m_layers - 1 ) * H2c.m33;
          }
        }
        if( orientation.has_value() && orientation->m_orthogonal )
        {
          LatticeIMat3 No; std::string rep;
          if( ! lattice_orthogonal_supercell( H, N, std::max( 12L , orientation->m_max_index ), ! bicrystal.has_value() && ! match.has_value(), No, rep ) )
            fatal_error() << "lattice_molecule: orientation orthogonal : no lattice vector along the normal (or normal to A1 in the plane) with components up to "<<std::max(12L,orientation->m_max_index) << std::endl;
          N = No;
          orientation_report += std::string("\n                   ") + rep;
        }
        m_supercell = N;
        apply_supercell( N, H, ucell, tpls );
      }

      // 5. termination along the third cell vector
      const std::string termination_report = apply_termination( *termination, H, ucell );

      std::vector<uint64_t> atom_offset( ucell.size()+1 , 0 );
      for(size_t m=0;m<ucell.size();m++) atom_offset[m+1] = atom_offset[m] + ucell[m].m_frac.size();
      const uint64_t atoms_per_cell = atom_offset.back();
      const uint64_t mols_per_cell = ucell.size();

      // regions
      ParticleRegionCSGShallowCopy reg_copy;
      const ParticleRegionCSGShallowCopy* reg = nullptr;
      if( region.has_value() )
      {
        if( ! particle_regions.has_value() ) fatal_error() << "lattice_molecule: region is given, but particle_regions has no value" << std::endl;
        if( region->m_nb_operands == 0 ) region->build_from_expression_string( particle_regions->data() , particle_regions->size() );
        reg_copy = *region;
        reg = &reg_copy;
      }

      if( *append )
      {
        execute_append( H, ucell, tpls, reg );
      }
      else
      {
        // 6. domain
        IJK rep = *repeat;
        if( size.has_value() )
        {
          const Vec3d L = { norm(column1(H)) , norm(column2(H)) , norm(column3(H)) };
          rep = IJK{ std::max(1L,std::lround(size->x/L.x)) , std::max(1L,std::lround(size->y/L.y)) , std::max(1L,std::lround(size->z/L.z)) };
        }
        if( bicrystal.has_value() ) { rep.i = 1; rep.j = 1; } // the in-plane supercell is the box
        if( rep.i<1 || rep.j<1 || rep.k<1 ) fatal_error() << "lattice_molecule: repeat must be positive" << std::endl;
        if( ! domain->periodic_boundary_x() || ! domain->periodic_boundary_y() || ! domain->periodic_boundary_z() )
        {
          fatal_error() << "lattice_molecule: the domain must be periodic in the 3 directions (domain: periodic: [true,true,true])" << std::endl;
        }
        if( *extension < 0.0 ) fatal_error() << "lattice_molecule: extension must be positive" << std::endl;
        Mat3d S = H * Mat3d{ double(rep.i),0.,0., 0.,double(rep.j),0., 0.,0.,double(rep.k) };
        const double L3 = norm( column3(S) );
        double ext = *extension;
        std::string layers_report;
        if( bicrystal.has_value() && bicrystal->m_layers > 0 )
        {
          // box height for the second crystal (its layers) between two gaps : atoms of this crystal from lo1 to hi1
          if( *extension != 0.0 ) fatal_error() << "lattice_molecule: with bicrystal layers, the extension is computed : remove extension" << std::endl;
          double lo1 = std::numeric_limits<double>::max(), hi1 = std::numeric_limits<double>::lowest();
          for(const auto& mi : ucell) for(const auto& f : mi.m_frac) { const double z = ( H * f ).z; lo1 = std::min(lo1,z); hi1 = std::max(hi1,z); }
          hi1 += ( rep.k - 1 ) * H.m33;
          const double g = bicrystal->m_gap;
          const double hz = hi1 - lo1 + 2.0*g + m_second_thickness;
          const double h0 = S.m33;
          ext = L3 * ( hz / h0 - 1.0 );
          if( ext < 0.0 ) fatal_error() << "lattice_molecule: bicrystal layers : the crystal is thicker than the box needed ("<<hz<<" ang) : negative gap" << std::endl;
          std::ostringstream o;
          o << bicrystal->m_layers<<" layer(s) of the second crystal ("<<m_second_thickness<<" ang of atoms) between two gaps of "<<g<<" ang : extension "<<ext<<" ang, box height "<<hz<<" ang"
            << std::endl << "                   append the second crystal with gap: "<<g<<" ang, layers: "<<bicrystal->m_layers<<", termination: "<<bicrystal->m_termination;
          layers_report = o.str();
        }
        const double z_scale = L3 / ( L3 + ext );   // fraction of the box along A3 taken by the crystal
        if( ext > 0.0 )
        {
          const Vec3d a3 = column3(S) / z_scale;
          S.m13 = a3.x; S.m23 = a3.y; S.m33 = a3.z;
        }
        const Vec3d L = { norm(column1(S)) , norm(column2(S)) , norm(column3(S)) };
        const double cell_size = domain->cell_size() > 0.0 ? domain->cell_size() : 8.0 ;
        domain->set_cell_size( cell_size );
        const IJK grid_dims = { static_cast<ssize_t>(std::ceil(L.x/cell_size)) , static_cast<ssize_t>(std::ceil(L.y/cell_size)) , static_cast<ssize_t>(std::ceil(L.z/cell_size)) };
        domain->set_grid_dimension( grid_dims );
        const Vec3d dom_size = grid_dims * cell_size;
        domain->set_bounds( { {0.0,0.0,0.0} , dom_size } );
        const Mat3d dom_H = { dom_size.x,0.,0., 0.,dom_size.y,0., 0.,0.,dom_size.z };
        domain->set_xform( S * inverse(dom_H) );
        domain->set_expandable( false );

        grid->set_offset( IJK{0,0,0} );
        grid->set_origin( domain->bounds().bmin );
        grid->set_cell_size( domain->cell_size() );
        grid->set_dimension( domain->grid_dimension() );

        // 7. molecules : unit cells ordered with c fastest, molecules of the unit cell in order. Without region, every
        // molecule (atom id = unit cell * atoms_per_cell + atom offset of the molecule in the unit cell + atom index)
        const uint64_t n_cells_ucell = uint64_t(rep.i) * rep.j * rep.k;
        const uint64_t n_all = n_cells_ucell * mols_per_cell;
        const Vec3d inv_rep = { 1.0/rep.i , 1.0/rep.j , 1.0/rep.k };
        auto cell_ijk = [&](uint64_t uc) { return Vec3d{ double( uc / (uint64_t(rep.j)*rep.k) ) , double( (uc / rep.k) % rep.j ) , double( uc % rep.k ) }; };
        std::vector<Vec3d> centre( mols_per_cell );
        for(size_t m=0;m<mols_per_cell;m++)
        {
          Vec3d c = {0.,0.,0.};
          for(const auto& f : ucell[m].m_frac) c = c + f;
          centre[m] = c / double( ucell[m].m_frac.size() );
        }
        std::vector<uint64_t> kept;
        if( reg != nullptr )
        {
          for(uint64_t g=0;g<n_all;g++)
          {
            const uint64_t uc = g / mols_per_cell, m = g % mols_per_cell;
            Vec3d f = ( centre[m] + cell_ijk(uc) ) * inv_rep;
            f.z *= z_scale;
            f = Vec3d{ frac_mod1(f.x) , frac_mod1(f.y) , frac_mod1(f.z) };
            if( lattice_in_region( reg , S * f ) ) kept.push_back( g );
          }
        }
        const uint64_t n_molecules = ( reg != nullptr ) ? kept.size() : n_all;
        auto global_index = [&](uint64_t k) { return ( reg != nullptr ) ? kept[k] : k; };
        std::vector<int> mol_template( n_molecules );
        for(uint64_t k=0;k<n_molecules;k++) mol_template[k] = ucell[ global_index(k) % mols_per_cell ].m_template;

        molecules->m_molecules.clear();
        molecules->m_bridge_molecules.clear();
        molecules->m_molecule_type.clear();
        for(const auto& name : moltype_names)
        {
          MoleculeSpecies mol = {};
          mol.set_name( name );
          molecules->m_molecules.push_back( mol );
        }
        auto atom_frac = [&](uint64_t k, std::vector<Vec3d>& f)
        {
          const uint64_t g = global_index(k);
          const uint64_t uc = g / mols_per_cell, m = g % mols_per_cell;
          const Vec3d ijk = cell_ijk(uc);
          const auto& mi = ucell[m];
          f.resize( mi.m_frac.size() );
          for(size_t a=0;a<mi.m_frac.size();a++)
          {
            Vec3d fa = ( mi.m_frac[a] + ijk ) * inv_rep; // fraction of the supercell
            fa.z *= z_scale;
            f[a] = fa;
          }
        };
        const uint64_t n_atoms = molecule_builder_add( *mpi, *domain, *grid, *molecules, tpls, mol_template, atom_frac, 0, 0, "lattice_molecule" );

        // 8. report
        report( ops, symmetry_origin, moltype_names, tpls, ucell, mols_per_ucell, orientation_report, termination_report );
        if( ! bicrystal_report.empty() ) lout << "Bicrystal        = "<<bicrystal_report << std::endl;
        lout << "Unit cell        = "<<mols_per_cell<<" molecules, "<<atoms_per_cell<<" atoms"<< std::endl;
        lout << "Repeat           = "<<rep<< ( size.has_value() ? " (from size)" : "" ) << std::endl;
        if( ext > 0.0 ) lout << "Extension        = "<<ext<<" ang along A3 : crystal from 0 to "<<z_scale<<" of the box" << std::endl;
        if( ! layers_report.empty() ) lout << "Second crystal   = "<<layers_report << std::endl;
        if( reg != nullptr ) lout << "Region           = "<<n_molecules<<" of "<<n_all<<" molecules kept" << std::endl;
        lout << "Particles        = "<<n_atoms<< std::endl;
        lout << "Molecules        = "<<n_molecules<< std::endl;
        lout << "Domain XForm     = "<<domain->xform()<<std::endl;
        lout << "Domain bounds    = "<<domain->bounds()<<std::endl;
        lout << "Box vectors      = "<<column1(S)<<" , "<<column2(S)<<" , "<<column3(S)<<" ang"<<std::endl;
        lout << "Cell size        = "<<domain->cell_size()<<std::endl;
        lout << "Grid dimensions  = "<<domain->grid_dimension()<<" ("<<grid_cell_count(domain->grid_dimension())<<" cells)"<< std::endl;
        lout << "================================="<< std::endl;
      }
#     ifndef NDEBUG
      bool particles_inside_cell = check_particles_inside_cell(*grid);
      assert( particles_inside_cell );
#     endif
    }

  private:

    // supercell of the crystal (columns in the basis a, b, c), identity without orientation : for match directions
    LatticeIMat3 m_supercell = { LatticeIVec3{1,0,0} , LatticeIVec3{0,1,0} , LatticeIVec3{0,0,1} };
    // bicrystal layers : z extent of the atoms of the second crystal's layers
    double m_second_thickness = 0.0;

    // cell parameters of the cell vectors (columns of Hs) : its matrix is Hs rotated to A1 along x, A2 in the xy plane

    inline void report( const std::vector<SymmetryOperation>& ops, const std::string& symmetry_origin, const std::vector<std::string>& moltype_names,
                        const std::vector<LatticeMoleculeResolved>& tpls, const std::vector<LatticeMoleculeInstance>& ucell, size_t mols_per_ucell,
                        const std::string& orientation_report, const std::string& termination_report )
    {
      lout << "Symmetry ops     = "<<ops.size() << " ("<<symmetry_origin<<")" << std::endl;
      for(size_t t=0;t<moltype_names.size();t++)
      {
        size_t z = 0;
        std::set<size_t> sizes;
        for(const auto& mi : ucell) if( tpls[mi.m_template].m_moltype == int(t) ) { ++z; sizes.insert( mi.m_frac.size() ); }
        std::string sz;
        for(auto n : sizes) sz += ( sz.empty() ? "" : "/" ) + std::to_string(n);
        lout << "Molecule         = "<<moltype_names[t]<<" : "<<sz<<" atoms, "<<z<<" per (super)cell" << ( ucell.size()!=mols_per_ucell ? "" : "" ) << std::endl;
      }
      if( ucell.size() != mols_per_ucell ) lout << "Crystal cell     = "<<mols_per_ucell<<" molecules (Z)" << std::endl;
      if( ! orientation_report.empty() ) lout << "Orientation      = "<<orientation_report << std::endl;
      if( ! termination_report.empty() ) lout << "Termination      = "<<termination_report << std::endl;
    }

    // replaces the cell H by the supercell N (columns : new vectors in the basis of H) written in the lattice_molecule
    // frame, and the cell content by the molecules whose centre is in the supercell (fractional coordinates of it)
    // termination along the third cell vector : the face at s3 = s_cut of A3, molecules re-wrapped by their centre
    static inline std::string apply_termination( const std::string& term, const Mat3d& H, std::vector<LatticeMoleculeInstance>& ucell )
    {
      std::string termination_report;
      if( term == "none" ) return termination_report;
      double s_cut = 0.0;
      const double h3 = std::fabs( determinant(H) ) / norm( cross( column1(H) , column2(H) ) );
      std::vector< std::vector<double> > s3( ucell.size() );
      for(size_t m=0;m<ucell.size();m++) for(const auto& f : ucell[m].m_frac) s3[m].push_back( f.z );
      if( term == "auto" )
      {
        const auto t = lattice_best_termination( s3, h3 );
        s_cut = t.m_s;
        std::ostringstream o;
        o << "auto, face at "<<s_cut<<" of A3 : "<<t.m_crossed<<" molecule(s) crossed, "<<t.m_clearance<<" ang to the nearest atom";
        termination_report = o.str();
      }
      else
      {
        try { size_t pos=0; s_cut = std::stod( term , &pos ); if( pos != term.size() ) throw 1; }
        catch(...) { fatal_error() << "lattice_molecule: termination must be none, auto or a number (fraction of the third cell vector)" << std::endl; }
        int crossed = 0;
        for(const auto& m : s3) { const double mn=*std::min_element(m.begin(),m.end()), mx=*std::max_element(m.begin(),m.end()); if( std::floor(mx-s_cut) >= std::ceil(mn-s_cut) ) ++crossed; }
        std::ostringstream o;
        o << "face at "<<s_cut<<" of A3 : "<<crossed<<" molecule(s) crossed";
        termination_report = o.str();
      }
      for(auto& mi : ucell)
      {
        double c = 0.0;
        for(auto& f : mi.m_frac) { f.z -= s_cut; c += f.z; }
        const double sh = std::floor( c / mi.m_frac.size() + 1.e-9 );
        for(auto& f : mi.m_frac) f.z -= sh;
      }
      return termination_report;
    }

    inline void apply_supercell( const LatticeIMat3& N, Mat3d& H, std::vector<LatticeMoleculeInstance>& ucell, const std::vector<LatticeMoleculeResolved>& tpls )
    {
      const long det = lattice_check_supercell( N );
      const Mat3d Nm = lattice_imat_to_mat( N );
      const Mat3d Ninv = inverse( Nm );
      // new cell in the frame A1 along x, A2 in the xy plane
      const CrystalCell c = lattice_cell_of( H * Nm );
      // range of the lattice translations that cover the supercell
      long lo[3] = { 0,0,0 }, hi[3] = { 0,0,0 };
      for(int cx=0;cx<=1;cx++) for(int cy=0;cy<=1;cy++) for(int cz=0;cz<=1;cz++)
      {
        const Vec3d p = Nm * Vec3d{ double(cx), double(cy), double(cz) };
        const double pp[3] = { p.x , p.y , p.z };
        for(int k=0;k<3;k++) { lo[k] = std::min( lo[k] , long(std::floor(pp[k]))-1 ); hi[k] = std::max( hi[k] , long(std::ceil(pp[k]))+1 ); }
      }
      std::vector<LatticeMoleculeInstance> nu;
      for(const auto& mi : ucell)
      {
        Vec3d centre = {0.,0.,0.};
        for(const auto& f : mi.m_frac) centre = centre + f;
        centre = centre / double( mi.m_frac.size() );
        for(long i=lo[0];i<=hi[0];i++) for(long j=lo[1];j<=hi[1];j++) for(long k=lo[2];k<=hi[2];k++)
        {
          const Vec3d t = { double(i), double(j), double(k) };
          const Vec3d s = Ninv * ( centre + t );
          if( std::floor(s.x+1.e-9)!=0.0 || std::floor(s.y+1.e-9)!=0.0 || std::floor(s.z+1.e-9)!=0.0 ) continue;
          LatticeMoleculeInstance m2;
          m2.m_template = mi.m_template;
          m2.m_operation = mi.m_operation;
          for(const auto& f : mi.m_frac) m2.m_frac.push_back( Ninv * ( f + t ) );
          nu.push_back( std::move(m2) );
        }
      }
      if( nu.size() != ucell.size() * size_t(det) )
      {
        fatal_error() << "lattice_molecule: internal error, the supercell holds "<<nu.size()<<" molecules, expected "<<ucell.size()*det << std::endl;
      }
      ucell = std::move( nu );
      H = c.matrix();
      (void) tpls;
    }

    // append : the crystal (cell H, content ucell) is tiled over the existing domain, from its origin
    inline void execute_append( const Mat3d& H, const std::vector<LatticeMoleculeInstance>& ucell, const std::vector<LatticeMoleculeResolved>& tpls, const ParticleRegionCSGShallowCopy* reg )
    {
      if( size.has_value() || *extension != 0.0 ) lout << "lattice_molecule: WARNING, with append, repeat, size and extension are ignored (the crystal fills the domain)" << std::endl;
      if( grid->number_of_cells() == 0 )
      {
        if( domain->grid_dimension().i <= 0 ) fatal_error() << "lattice_molecule: append needs a domain (domain operator or a previous builder)" << std::endl;
        grid->set_offset( IJK{0,0,0} );
        grid->set_origin( domain->bounds().bmin );
        grid->set_cell_size( domain->cell_size() );
        grid->set_dimension( domain->grid_dimension() );
      }
      LatticeBox box; box.init( *domain );
      std::vector<Vec3d> existing;
      int64_t max_id = -1, max_idmol = -1;
      lattice_existing_atoms( *mpi, *domain, *grid, box, existing, max_id, max_idmol );
      const double dmin = *min_distance;
      LatticeOverlap overlap;
      if( dmin > 0.0 ) { overlap.init( box, dmin ); for(const auto& f : existing) overlap.insert( f ); }

      // placement : a point r of the crystal (frame of H) goes to G3 r + origin; a molecule of centre c keeps its shape,
      // rotated by R3 : atom r -> G3 c + R3 (r - c) + origin. Without match, G3 = R3 = identity.
      Mat3d G3 = onika::math::make_identity_matrix();
      Mat3d R3 = onika::math::make_identity_matrix();
      std::string match_report;
      if( match.has_value() )
      {
        const Vec3d B1 = column1(box.m_B), B2 = column2(box.m_B);
        if( std::fabs(B1.z) > 1.e-6*norm(B1) || std::fabs(B2.z) > 1.e-6*norm(B2) )
        {
          fatal_error() << "lattice_molecule: match needs the first two domain vectors in the xy plane (a domain built by lattice_molecule)" << std::endl;
        }
        const LatticeIMat3& Nc = m_supercell;
        long fi=0,fj=0,fk=0,fl=0;
        long max_index = match->m_max_index;
        if( match->m_has_directions )
        {
          if( match->m_directions_den != 1 ) fatal_error() << "lattice_molecule: match directions must be integers" << std::endl;
          if( ! lattice_plane_coords( Nc, match->m_directions[0], fi, fj ) || ! lattice_plane_coords( Nc, match->m_directions[1], fk, fl ) )
          {
            fatal_error() << "lattice_molecule: match directions "<<lattice_ivec_str(match->m_directions[0])<<" , "<<lattice_ivec_str(match->m_directions[1])<<" are not lattice vectors of the plane of the crystal (A1 = "<<lattice_ivec_str(Nc[0])<<", A2 = "<<lattice_ivec_str(Nc[1])<<")" << std::endl;
          }
          max_index = std::max( { max_index, std::labs(fi), std::labs(fj), std::labs(fk), std::labs(fl) } );
        }
        const double tw_tol = 0.5*M_PI/180.0;
        const auto mt = lattice_match_plane( column1(H), column2(H), B1, B2, match->m_max_strain, max_index,
          [&](long i, long j, long k, long l, double psi) -> bool
          {
            if( match->m_has_directions && ( i!=fi || j!=fj || k!=fk || l!=fl ) ) return false;
            if( ! match->m_free_twist && std::fabs( lattice_wrap_angle( psi - match->m_twist ) ) > tw_tol ) return false;
            return true;
          } );
        if( ! mt.found ) fatal_error() << "lattice_molecule: match : no plane lattice vectors within max_index "<<match->m_max_index<<" fit the domain vectors within 3 x max_strain : raise max_index, max_strain, or change the size of the first crystal" << std::endl;
        const double emax = std::max( std::fabs(mt.strain1) , std::fabs(mt.strain2) );
        std::ostringstream o;
        o << "p = "<<lattice_ivec_str(lattice_plane_uvw(Nc,mt.i,mt.j))<<" -> B1 ("<<norm(B1)<<" ang), q = "<<lattice_ivec_str(lattice_plane_uvw(Nc,mt.k,mt.l))<<" -> B2 ("<<norm(B2)<<" ang)" << std::endl
          << "                   twist "<<mt.twist*180/M_PI<<" degree, principal strains "<<mt.strain1*100<<" % , "<<mt.strain2*100<<" % (molecule centres; molecules rigid)" << std::endl;
        {
          const Vec3d a1 = column1(H), a2 = column2(H);
          const double u1x = mt.G[0][0]*a1.x + mt.G[0][1]*a1.y, u1y = mt.G[1][0]*a1.x + mt.G[1][1]*a1.y;
          const double u2x = mt.G[0][0]*a2.x + mt.G[0][1]*a2.y, u2y = mt.G[1][0]*a2.x + mt.G[1][1]*a2.y;
          o << "                   plane cell of the crystal in the box (in-plane shifts of origin modulo these) : "<<u1x<<" "<<u1y<<" , "<<u2x<<" "<<u2y<<" ang";
        }
        match_report = o.str();
        if( emax > match->m_max_strain )
        {
          fatal_error() << "lattice_molecule: match : the best fit has a strain of "<<emax*100<<" % > max_strain "<<match->m_max_strain*100<<" % ("<<match_report<<") : raise max_index or max_strain, or change the size of the first crystal" << std::endl;
        }
        G3 = Mat3d{ mt.G[0][0], mt.G[0][1], 0., mt.G[1][0], mt.G[1][1], 0., 0., 0., 1. };
        const double c = std::cos(mt.twist), sn = std::sin(mt.twist);
        R3 = Mat3d{ c, -sn, 0., sn, c, 0., 0., 0., 1. };
      }
      Vec3d org = origin.has_value() ? *origin : box.m_origin;

      // layers and gap : z extent of the crystal's layers (G3, R3 keep z), slab of the existing atoms
      const bool use_layers = layers.has_value() || gap.has_value();
      long n_layers = layers.has_value() ? *layers : 0;
      double layer_lo = std::numeric_limits<double>::max(), layer_hi = std::numeric_limits<double>::lowest();
      for(const auto& mi : ucell) for(const auto& f : mi.m_frac) { const double z = ( H * f ).z; layer_lo = std::min(layer_lo,z); layer_hi = std::max(layer_hi,z); }
      const double layer_dz = H.m33;
      bool have_slab = false;
      double slab_top = 0.0, slab_next = 0.0;   // highest existing atom below the largest empty space, lowest one above it
      if( use_layers )
      {
        if( layers.has_value() && *layers < 1 ) fatal_error() << "lattice_molecule: layers must be at least 1" << std::endl;
        if( layer_dz <= 0.0 ) fatal_error() << "lattice_molecule: layers needs a third cell vector with a positive z component" << std::endl;
        const Vec3d B3 = column3(box.m_B);
        if( std::fabs(B3.z) <= 0.0 ) fatal_error() << "lattice_molecule: layers needs a domain with a height along z" << std::endl;
        const double hz = B3.z, z0 = box.m_origin.z;
        std::vector<double> zs; zs.reserve( existing.size() );
        for(const auto& f : existing)
        {
          double z = box.phys_of_frac(f).z - z0;
          if( box.m_periodic[2] ) z -= hz * std::floor( z / hz );
          zs.push_back( z );
        }
        if( ! zs.empty() )
        {
          std::sort( zs.begin(), zs.end() );
          double best = -1.0;
          for(size_t q=0;q+1<zs.size();q++) if( zs[q+1]-zs[q] > best ) { best = zs[q+1]-zs[q]; slab_top = zs[q]; slab_next = zs[q+1]; }
          const double wrap_gap = box.m_periodic[2] ? zs.front() + hz - zs.back() : hz - zs.back();
          if( wrap_gap > best ) { best = wrap_gap; slab_top = zs.back(); slab_next = box.m_periodic[2] ? zs.front() + hz : hz; }
          slab_top += z0; slab_next += z0;
          have_slab = true;
        }
        if( gap.has_value() )
        {
          if( ! have_slab ) fatal_error() << "lattice_molecule: gap needs existing atoms" << std::endl;
          org.z = slab_top + *gap - layer_lo;
          if( ! layers.has_value() )
          {
            n_layers = long( std::floor( ( slab_next - *gap - ( org.z + layer_hi ) ) / layer_dz + 1.e-9 ) ) + 1;
            if( n_layers < 1 ) fatal_error() << "lattice_molecule: no whole layer of the crystal fits in the empty space of "<<(slab_next-slab_top)<<" ang with two gaps of "<<*gap<<" ang : raise the extension of the first crystal" << std::endl;
          }
        }
      }
      if( use_layers && have_slab )
      {
        const double c_hi = org.z + layer_hi + (n_layers-1)*layer_dz;
        if( c_hi > slab_next )
        {
          const Vec3d B3 = column3(box.m_B);
          const double need = c_hi - slab_next + ( gap.has_value() ? *gap : 0.0 );
          fatal_error() << "lattice_molecule: "<<n_layers<<" layer(s) reach z = "<<c_hi<<" ang, past the next existing atoms at z = "<<slab_next
                        <<" ang : use fewer layers, or raise the extension of the first crystal by "<<need*norm(B3)/B3.z<<" ang" << std::endl;
        }
      }
      const Mat3d Hm = G3 * H;                 // lattice of the placed crystal
      auto atom_pos = [&](const Vec3d& r, const Vec3d& c) -> Vec3d { return G3 * c + R3 * ( r - c ) + org; };

      // lattice vectors of the domain ?
      const Mat3d inv_H = inverse(Hm);
      bool commensurate = true;
      bool comm_axis[3] = {true,true,true};
      int ax = 0;
      for(const Vec3d& v : { column1(box.m_B) , column2(box.m_B) , column3(box.m_B) })
      {
        const Vec3d n = inv_H * v;
        if( std::fabs(n.x-std::round(n.x)) > 1.e-3 || std::fabs(n.y-std::round(n.y)) > 1.e-3 || std::fabs(n.z-std::round(n.z)) > 1.e-3 ) { commensurate = false; comm_axis[ax] = false; }
        ++ax;
      }

      // translations that cover the domain
      long lo[3] = {0,0,0}, hi[3] = {0,0,0};
      bool first = true;
      for(int cx=0;cx<=1;cx++) for(int cy=0;cy<=1;cy++) for(int cz=0;cz<=1;cz++)
      {
        const Vec3d p = inv_H * ( box.m_B * Vec3d{ double(cx), double(cy), double(cz) } + box.m_origin - org );
        const double pp[3] = { p.x , p.y , p.z };
        for(int k=0;k<3;k++)
        {
          const long a = long(std::floor(pp[k]))-1, b = long(std::ceil(pp[k]))+1;
          lo[k] = first ? a : std::min(lo[k],a); hi[k] = first ? b : std::max(hi[k],b);
        }
        first = false;
      }
      if( use_layers )
      {
        // in-plane range of the layers [0, n_layers) : the prism of the domain over their height
        const double zlo = org.z + layer_lo - 1.0, zhi = org.z + layer_hi + (n_layers-1)*layer_dz + 1.0;
        const Vec3d B3 = column3(box.m_B);
        bool f2 = true;
        for(int cx=0;cx<=1;cx++) for(int cy=0;cy<=1;cy++) for(int cz=0;cz<=1;cz++)
        {
          const Vec3d pxy = box.m_B * Vec3d{ double(cx), double(cy), 0.0 } + box.m_origin;
          const double z = cz ? zhi : zlo;
          const Vec3d pc = pxy + B3 * ( ( z - pxy.z ) / B3.z );
          const Vec3d q = inv_H * ( pc - org );
          for(int k=0;k<2;k++)
          {
            const double v = k==0 ? q.x : q.y;
            const long a = long(std::floor(v))-2, b = long(std::ceil(v))+2;
            lo[k] = f2 ? a : std::min(lo[k],a); hi[k] = f2 ? b : std::max(hi[k],b);
          }
          f2 = false;
        }
        lo[2] = 0; hi[2] = n_layers-1;
      }
      // a crystal that is not periodic with the domain : its molecules are also tested against each other, for the
      // contacts through the domain boundaries
      LatticeOverlap self_overlap;
      const bool test_self = ( dmin > 0.0 ) && ! commensurate;
      if( test_self ) self_overlap.init( box, dmin );
      struct Placed { int m; long t[3]; };
      std::vector<Placed> placed;
      size_t n_in_domain = 0, n_overlap = 0;
      std::vector<Vec3d> fb, fu;
      for(long i=lo[0];i<=hi[0];i++) for(long j=lo[1];j<=hi[1];j++) for(long k=lo[2];k<=hi[2];k++)
      {
        const Vec3d t = { double(i), double(j), double(k) };
        for(size_t m=0;m<ucell.size();m++)
        {
          const auto& mi = ucell[m];
          Vec3d c = {0.,0.,0.};
          for(const auto& f : mi.m_frac) c = c + f;
          c = c / double( mi.m_frac.size() );
          const Vec3d cl = H * ( c + t );
          const Vec3d cp = G3 * cl + org;
          Vec3d cf = box.frac_of_phys( cp );
          // a centre on a domain face : the same side on every process (-1e-17 and its image 1.0 would both be rejected)
          for(double* x : { &cf.x, &cf.y, &cf.z } ) { const double r = std::round(*x); if( std::fabs(*x-r) < 1.e-9 ) *x = r; }
          if( cf.x < 0.0 || cf.x >= 1.0 || cf.y < 0.0 || cf.y >= 1.0 ) continue;
          if( ! use_layers && ( cf.z < 0.0 || cf.z >= 1.0 ) ) continue;
          if( use_layers && ! box.m_periodic[2] && ( cf.z < 0.0 || cf.z >= 1.0 ) ) continue;
          if( ! lattice_in_region( reg , cp ) ) continue;
          ++ n_in_domain;
          fb.clear(); fu.clear();
          bool ok = true;
          for(const auto& f : mi.m_frac)
          {
            const Vec3d fu1 = box.frac_of_phys( atom_pos( H * ( f + t ) , cl ) );
            const Vec3d fa = lattice_wrap( box, fu1 );
            if( fa.x < 0.0 || fa.x >= 1.0 || fa.y < 0.0 || fa.y >= 1.0 || fa.z < 0.0 || fa.z >= 1.0 ) { ok = false; break; } // outside a non periodic boundary
            if( dmin > 0.0 && overlap.overlaps( fa ) ) { ok = false; break; }
            if( test_self && self_overlap.overlaps_across_boundary( fa, fu1, comm_axis ) ) { ok = false; break; }
            fb.push_back( fa ); fu.push_back( fu1 );
          }
          if( ! ok ) { ++ n_overlap; continue; }
          if( test_self ) for(size_t q=0;q<fb.size();q++) self_overlap.insert_unwrapped( fb[q], fu[q] );
          placed.push_back( Placed{ int(m) , { i, j, k } } );
        }
      }

      std::vector<int> mol_template( placed.size() );
      for(size_t q=0;q<placed.size();q++) mol_template[q] = ucell[ placed[q].m ].m_template;
      auto atom_frac = [&](uint64_t q, std::vector<Vec3d>& f)
      {
        const auto& p = placed[q];
        const Vec3d t = { double(p.t[0]) , double(p.t[1]) , double(p.t[2]) };
        f.clear();
        Vec3d c = {0.,0.,0.};
        for(const auto& fa : ucell[p.m].m_frac) c = c + fa;
        const Vec3d cl = H * ( c / double( ucell[p.m].m_frac.size() ) + t );
        for(const auto& fa : ucell[p.m].m_frac) f.push_back( box.frac_of_phys( atom_pos( H * ( fa + t ) , cl ) ) );
      };
      const uint64_t first_id = uint64_t( max_id + 1 );
      const uint64_t first_idmol = std::max( uint64_t( max_idmol + 1 ) , uint64_t( molecules->m_molecule_type.size() ) );
      const uint64_t n_atoms = molecule_builder_add( *mpi, *domain, *grid, *molecules, tpls, mol_template, atom_frac, first_id, first_idmol, "lattice_molecule" );

      lout << "Append           = "<<placed.size()<<" molecules ("<<n_atoms<<" atoms) after "<<existing.size()<<" existing atoms : atom ids from "<<first_id<<", molecule ids from "<<first_idmol << std::endl;
      if( dmin > 0.0 ) lout << "Overlaps         = "<<n_overlap<<" of "<<n_in_domain<<" molecules skipped (atom closer than "<<dmin<<" ang)" << std::endl;
      if( ! match_report.empty() ) lout << "Match            = "<<match_report << std::endl;
      if( use_layers )
      {
        const double c_lo = org.z + layer_lo, c_hi = org.z + layer_hi + (n_layers-1)*layer_dz;
        lout << "Layers           = "<<n_layers<<" (layer "<<layer_dz<<" ang along z), atoms from z = "<<c_lo<<" to "<<c_hi<<" ang, lattice origin "<<org.x<<" , "<<org.y<<" , "<<org.z<<" ang" << std::endl;
        if( have_slab )
        {
          const double g1 = c_lo - slab_top, g2 = slab_next - c_hi;
          const Vec3d B3 = column3(box.m_B);
          lout << "Gaps             = "<<g1<<" ang below (above the atom at z = "<<slab_top<<"), "<<g2<<" ang above (below the atom at z = "<<slab_next<<")" << std::endl;
          if( std::fabs(g2-g1) > 1.e-3 )
          {
            const long more = long( std::floor( (g2-g1)/layer_dz + 1.e-9 ) );
            lout << "                   equal gaps : change the extension of the first crystal by "<<(g1-g2)*norm(B3)/B3.z<<" ang";
            if( more > 0 ) lout << " (after adding "<<more<<" layer(s), by "<<(g1-g2+more*layer_dz)*norm(B3)/B3.z<<" ang)";
            lout << std::endl;
          }
        }
      }
      if( ! commensurate )
      {
        std::string axes;
        for(int k=0;k<3;k++) if( ! comm_axis[k] ) axes += std::string( axes.empty() ? "" : ", " ) + "B" + std::to_string(k+1);
        lout << "lattice_molecule: "<< ( comm_axis[0] && comm_axis[1] ? "" : "WARNING, " ) <<"the domain vector(s) "<<axes<<" are not lattice vectors of the crystal : it is not periodic across these domain boundaries"
             << ( comm_axis[0] && comm_axis[1] ? " (normal to the interface : expected)" : " (use match)" ) << std::endl;
      }
      lout << "================================="<< std::endl;
    }

    // CIF : cell, symmetry and sites from the file, molecules from the bonds of the unit cell atoms. Each molecule of the
    // unit cell is its own template (instance with the identity), all with molecule type 0.
    inline void build_from_cif( const YAML::Node& node, double tol, Mat3d& H, std::vector<SymmetryOperation>& ops, std::string& symmetry_origin,
                                std::vector<LatticeMoleculeResolved>& tpls, std::vector<LatticeMoleculeInstance>& ucell,
                                std::vector<std::string>& moltype_names )
    {
      static const std::set<std::string> keys = { "file","name","block","species_key","species_map","bond_tolerance" };
      for(const auto& kv : node)
      {
        const std::string k = kv.first.as<std::string>();
        if( keys.find(k) == keys.end() ) fatal_error() << "lattice_molecule: unknown cif key '"<<k<<"'" << std::endl;
      }
      if( ! node["file"] || ! node["name"] ) fatal_error() << "lattice_molecule: cif needs file and name" << std::endl;
      const std::string fname = onika::data_file_path( node["file"].as<std::string>() );
      const auto blocks = read_cif_file( fname );
      const CifBlock* blk = &blocks.front();
      if( node["block"] )
      {
        const std::string bn = node["block"].as<std::string>();
        blk = nullptr;
        for(const auto& b : blocks) if( b.m_name == bn ) blk = &b;
        if( blk == nullptr ) fatal_error() << "lattice_molecule: no data block "<<bn<<" in "<<fname << std::endl;
      }
      else if( blocks.size() > 1 ) lout << "lattice_molecule: "<<fname<<" has "<<blocks.size()<<" data blocks, the first one ("<<blk->m_name<<") is used" << std::endl;

      const CrystalCell c = cif_cell( *blk );
      H = c.matrix();
      ops = cif_symmetry_operations( *blk , symmetry_origin );
      check_symmetry_group( ops );
      const auto sites = cif_sites( *blk );
      const auto atoms = cif_expand_sites( H, sites, ops, tol );

      // species of each site
      const std::string skey = node["species_key"] ? node["species_key"].as<std::string>() : "label";
      if( skey != "label" && skey != "symbol" ) fatal_error() << "lattice_molecule: cif species_key must be label or symbol" << std::endl;
      std::map<std::string,std::string> smap;
      if( node["species_map"] ) smap = node["species_map"].as< std::map<std::string,std::string> >();
      std::vector<int> site_type( sites.size() );
      std::vector<double> site_rcov( sites.size() );
      for(size_t s=0;s<sites.size();s++)
      {
        std::string k = ( skey == "label" ) ? sites[s].m_label : sites[s].m_symbol;
        const auto it = smap.find(k);
        if( it != smap.end() ) k = it->second;
        site_type[s] = species_index( k );
        site_rcov[s] = covalent_radius( element_atomic_number( sites[s].m_symbol ) );
        if( site_rcov[s] == 0.0 ) fatal_error() << "lattice_molecule: CIF atom "<<sites[s].m_label<<" : unknown element '"<<sites[s].m_symbol<<"'" << std::endl;
      }

      std::vector<double> rcov;
      std::vector<std::string> names;
      for(const auto& a : atoms)
      {
        rcov.push_back( site_rcov[a.m_site] );
        names.push_back( sites[a.m_site].m_label + " ('" + ops[a.m_op].text + "')" );
      }
      const double btol = node["bond_tolerance"] ? node["bond_tolerance"].as<double>() : 1.15;
      const auto mols = cif_molecules( H, atoms, rcov, btol, names );

      const std::string mname = node["name"].as<std::string>();
      moltype_names = { mname };
      std::set< std::vector<int> > compositions;
      for(const auto& m : mols)
      {
        LatticeMoleculeResolved tp;
        tp.m_name = mname;
        tp.m_moltype = 0;
        for(int i : m.m_atoms)
        {
          tp.m_type.push_back( site_type[ atoms[i].m_site ] );
          tp.m_charge.push_back( species->at( tp.m_type.back() ).m_charge );
        }
        tp.m_frac = m.m_frac;
        tp.m_neighbors = m.m_neighbors;
        std::vector<int> comp = tp.m_type; std::sort( comp.begin(), comp.end() ); compositions.insert( comp );
        LatticeMoleculeInstance mi;
        mi.m_template = tpls.size();
        mi.m_operation = "x,y,z";
        mi.m_frac = m.m_frac;
        tpls.push_back( std::move(tp) );
        ucell.push_back( std::move(mi) );
      }
      lout << "CIF file         = "<<fname<<" (block "<<blk->m_name<<") : "<<sites.size()<<" sites, "<<atoms.size()<<" atoms and "<<mols.size()<<" molecules in the unit cell" << std::endl;
      lout << "Cell             = a "<<c.a<<" , b "<<c.b<<" , c "<<c.c<<" ang , alpha "<<c.alpha*180/M_PI<<" , beta "<<c.beta*180/M_PI<<" , gamma "<<c.gamma*180/M_PI<<" degree" << std::endl;
      if( compositions.size() > 1 )
      {
        lout << "lattice_molecule: WARNING, the CIF unit cell holds molecules of "<<compositions.size()<<" different compositions, all named "<<mname << std::endl;
      }
    }

    inline int species_index( const std::string& name ) { return molecule_builder_species_index( *species , name , "lattice_molecule" ); }

    // number of atoms of a that coincide (same species, distance < tol modulo lattice vectors) with an atom of b
    static inline int count_coincident_atoms( const Mat3d& H, const LatticeMoleculeInstance& a, const LatticeMoleculeResolved& ta,
                                              const LatticeMoleculeInstance& b, const LatticeMoleculeResolved& tb, double tol )
    {
      int n = 0;
      for(size_t i=0;i<a.m_frac.size();i++)
      {
        for(size_t j=0;j<b.m_frac.size();j++)
        {
          Vec3d d = a.m_frac[i] - b.m_frac[j];
          d = d - Vec3d{ std::round(d.x) , std::round(d.y) , std::round(d.z) };
          if( norm( H * d ) < tol )
          {
            if( ta.m_type[i] != tb.m_type[j] )
            {
              fatal_error() << "lattice_molecule: atoms of different species coincide in molecules "<<ta.m_name<<" and "<<tb.m_name << std::endl;
            }
            ++n; break;
          }
        }
      }
      return n;
    }

    // warns about atoms of different molecules closer than 0.8 ang (a wrong template position or symmetry)
    inline void check_close_contacts( const Mat3d& H, const std::vector<LatticeMoleculeInstance>& ucell, const std::vector<LatticeMoleculeResolved>& tpls )
    {
      double dmin = std::numeric_limits<double>::max();
      for(size_t m1=0;m1<ucell.size();m1++) for(size_t m2=m1;m2<ucell.size();m2++)
      {
        for(size_t i=0;i<ucell[m1].m_frac.size();i++) for(size_t j=0;j<ucell[m2].m_frac.size();j++)
        {
          // no wrap of d0 : (0,0,0) is the same image, molecules are whole and centred in the cell
          const Vec3d d0 = ucell[m1].m_frac[i] - ucell[m2].m_frac[j];
          for(int x=-2;x<=2;x++) for(int y=-2;y<=2;y++) for(int z=-2;z<=2;z++)
          {
            if( m1==m2 && x==0 && y==0 && z==0 ) continue; // same molecule, same image
            const double dd = norm( H * ( d0 + Vec3d{double(x),double(y),double(z)} ) );
            dmin = std::min( dmin , dd );
          }
        }
      }
      ldbg << "lattice_molecule: shortest intermolecular distance = "<<dmin<<" ang" << std::endl;
      if( dmin < 0.8 )
      {
        lout << "lattice_molecule: WARNING, atoms of different molecules (or periodic images) are "<<dmin<<" ang apart"<<std::endl;
      }
      (void) tpls;
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(lattice_molecule)
  {
    OperatorNodeFactory::instance()->register_factory("lattice_molecule", make_grid_variant_operator< LatticeMolecule >);
  }

}

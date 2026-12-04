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

#include <vector>
#include <string>
#include <limits>
#include <numeric>
#include <set>
#include <algorithm>
#include <mpi.h>

namespace exaStamp
{
  // YAML inputs of lattice_molecule : the cell is decoded here, templates are kept as YAML nodes and decoded in
  // execute(), once the species are known.
  struct LatticeMoleculeTemplateInput { YAML::Node m_node; };
  using LatticeMoleculeTemplateInputs = std::vector<LatticeMoleculeTemplateInput>;
}

namespace YAML
{
  template<> struct convert< exaStamp::LatticeMoleculeCell >
  {
    static inline bool decode(const Node& node, exaStamp::LatticeMoleculeCell& c)
    {
      if( ! node.IsMap() ) return false;
      for(const char* k : {"a","b","c"}) if( ! node[k] ) { onika::lerr << "lattice_molecule: cell needs a, b and c" << std::endl; return false; }
      c.a = exaStamp::lattice_molecule_length( node["a"] );
      c.b = exaStamp::lattice_molecule_length( node["b"] );
      c.c = exaStamp::lattice_molecule_length( node["c"] );
      if( node["alpha"] ) c.alpha = exaStamp::lattice_molecule_angle_rad( node["alpha"] );
      if( node["beta"]  ) c.beta  = exaStamp::lattice_molecule_angle_rad( node["beta"] );
      if( node["gamma"] ) c.gamma = exaStamp::lattice_molecule_angle_rad( node["gamma"] );
      return true;
    }
  };
  template<> struct convert< exaStamp::LatticeMoleculeTemplateInput >
  {
    static inline bool decode(const Node& node, exaStamp::LatticeMoleculeTemplateInput& t)
    {
      if( ! node.IsMap() ) return false;
      t.m_node = Clone(node);
      return true;
    }
  };
}

namespace exaStamp
{
  using namespace exanb;

  // molecule template resolved against the species
  struct LatticeMoleculeResolved
  {
    std::string m_name;
    std::vector<int> m_type;                       // species index
    std::vector<double> m_charge;
    std::vector<int> m_reactivity;                 // POLY_* codes
    bool m_has_reactivity = false;
    std::vector<Vec3d> m_frac;                     // fractional positions in the crystal cell, whole molecule
    std::vector< std::array<int,4> > m_neighbors;  // bonded atom indices, -1 = none
  };

  // one molecule of the unit cell
  struct LatticeMoleculeInstance
  {
    int m_template = 0;
    std::string m_operation;
    std::vector<Vec3d> m_frac;
  };

  template<typename GridT>
  class LatticeMolecule : public OperatorNode
  {
    using StringVector = std::vector<std::string>;

    ADD_SLOT( MPI_Comm              , mpi                 , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( Domain                , domain              , INPUT_OUTPUT );
    ADD_SLOT( GridT                 , grid                , INPUT_OUTPUT );
    ADD_SLOT( ParticleSpecies       , species             , INPUT , REQUIRED , DocString{"Declared species"} );
    ADD_SLOT( MoleculeSpeciesVector , molecules           , INPUT_OUTPUT , MoleculeSpeciesVector{} , DocString{"Molecule descriptions"} );

    ADD_SLOT( LatticeMoleculeCell   , cell                , INPUT , REQUIRED , DocString{"Crystal cell : a, b, c (ang by default) and alpha, beta, gamma (degree by default, 90 if omitted). a is along x, b in the xy plane"} );
    ADD_SLOT( std::string           , space_group         , INPUT , OPTIONAL , DocString{"Space group name (Hermann-Mauguin, standard setting), e.g. P-1, P21/c, P21/n, Pbca"} );
    ADD_SLOT( StringVector          , symmetry_operations , INPUT , OPTIONAL , DocString{"Symmetry operations as in CIF files, e.g. [ \"x,y,z\", \"-x+1/2,y+1/2,-z+1/2\" ]. Exclusive with space_group"} );
    ADD_SLOT( IJK                   , repeat              , INPUT , IJK{1,1,1} , DocString{"Number of unit cells along a, b and c"} );
    ADD_SLOT( LatticeMoleculeTemplateInputs , templates   , INPUT , REQUIRED , DocString{"Molecule templates : name, atoms (inline) or file (.mol, .mol2), bonds, ... (see the documentation)"} );
    ADD_SLOT( double                , symmetry_tolerance  , INPUT , 0.1 , DocString{"Distance (ang) under which two atoms of symmetry images coincide : an image equal to an existing molecule is dropped (molecule on a special position)"} );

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
  file        .mol (MDL V2000) or .mol2 (Tripos) file, instead of atoms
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
)EOF";
    }

    inline void execute() override final
    {
      using MoleculeTupleIO = onika::soatl::FieldTuple<field::_rx, field::_ry, field::_rz, field::_vx, field::_vy, field::_vz, field::_id, field::_type, field::_idmol, field::_cmol, field::_charge, field::_polystate>;

      int rank=0, np=1;
      MPI_Comm_rank(*mpi, &rank);
      MPI_Comm_size(*mpi, &np);

      lout << "======== lattice_molecule ========" << std::endl;

      // 1. cell and symmetry operations
      const Mat3d H = cell->matrix();
      const Mat3d inv_H = inverse(H);
      if( space_group.has_value() == symmetry_operations.has_value() )
      {
        fatal_error() << "lattice_molecule: give either space_group or symmetry_operations" << std::endl;
      }
      std::vector<SymmetryOperation> ops;
      if( space_group.has_value() ) ops = space_group_operations( *space_group );
      else for(const auto& s : *symmetry_operations) ops.push_back( parse_symmetry_operation(s) );
      check_symmetry_group( ops );

      // 2. templates
      std::vector<LatticeMoleculeResolved> tpls;
      for(const auto& in : *templates) tpls.push_back( resolve_template( in.m_node , inv_H ) );

      // 3. unit cell content : images of each template, whole, centre wrapped in the cell, duplicates dropped
      const double tol = *symmetry_tolerance;
      std::vector<LatticeMoleculeInstance> ucell;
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
      check_close_contacts( H, ucell, tpls );

      std::vector<uint64_t> atom_offset( ucell.size()+1 , 0 );
      for(size_t m=0;m<ucell.size();m++) atom_offset[m+1] = atom_offset[m] + ucell[m].m_frac.size();
      const uint64_t atoms_per_cell = atom_offset.back();
      const uint64_t mols_per_cell = ucell.size();

      // 4. domain
      const IJK rep = *repeat;
      if( rep.i<1 || rep.j<1 || rep.k<1 ) fatal_error() << "lattice_molecule: repeat must be positive" << std::endl;
      if( ! domain->periodic_boundary_x() || ! domain->periodic_boundary_y() || ! domain->periodic_boundary_z() )
      {
        fatal_error() << "lattice_molecule: the domain must be periodic in the 3 directions (domain: periodic: [true,true,true])" << std::endl;
      }
      const Mat3d S = H * Mat3d{ double(rep.i),0.,0., 0.,double(rep.j),0., 0.,0.,double(rep.k) };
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

      // 5. molecule table (same on all processes)
      const uint64_t n_cells_ucell = uint64_t(rep.i) * rep.j * rep.k;
      const uint64_t n_molecules = n_cells_ucell * mols_per_cell;
      const uint64_t n_atoms = n_cells_ucell * atoms_per_cell;
      if( tpls.size() > 255 ) fatal_error() << "lattice_molecule: at most 255 templates" << std::endl;
      molecules->m_molecules.clear();
      molecules->m_bridge_molecules.clear();
      for(const auto& tp : tpls)
      {
        MoleculeSpecies mol = {};
        mol.set_name( tp.m_name );
        molecules->m_molecules.push_back( mol );
      }
      molecules->m_molecule_type.resize( n_molecules );
      for(uint64_t g=0;g<n_molecules;g++) molecules->m_molecule_type[g] = ucell[ g % mols_per_cell ].m_template;
      molecules->m_unfold_anchor_id.clear();
      molecules->m_unfold_anchor_pos.clear();

      // 6. atoms : each process generates a contiguous range of molecules. Atom id = unit cell * atoms_per_cell +
      // atom offset of the molecule in the unit cell + atom index. Unit cells are ordered with c fastest.
      constexpr uint64_t NO_BOND = std::numeric_limits<uint64_t>::max();
      const uint64_t g_begin = ( n_molecules * rank ) / np;
      const uint64_t g_end = ( n_molecules * (rank+1) ) / np;
      const Vec3d inv_rep = { 1.0/rep.i , 1.0/rep.j , 1.0/rep.k };
      uint64_t local_atoms = 0;
      for(uint64_t g=g_begin;g<g_end;g++)
      {
        const uint64_t uc = g / mols_per_cell;
        const uint64_t m = g % mols_per_cell;
        const Vec3d ijk = { double( uc / (uint64_t(rep.j)*rep.k) ) , double( (uc / rep.k) % rep.j ) , double( uc % rep.k ) };
        const auto& mi = ucell[m];
        const auto& tp = tpls[ mi.m_template ];
        const uint64_t id0 = uc * atoms_per_cell + atom_offset[m];
        for(size_t a=0;a<mi.m_frac.size();a++)
        {
          Vec3d f = ( mi.m_frac[a] + ijk ) * inv_rep; // fraction of the supercell
          f = Vec3d{ frac_mod1(f.x) , frac_mod1(f.y) , frac_mod1(f.z) };
          const Vec3d r = f * dom_size;
          AtomBondConnectivity cm = { NO_BOND , NO_BOND , NO_BOND , NO_BOND };
          for(int k=0;k<4;k++) if( tp.m_neighbors[a][k] >= 0 ) cm[k] = id0 + tp.m_neighbors[a][k];
          const uint64_t poly = tp.m_has_reactivity ? polymer_state_encode( g , tp.m_reactivity[a] ) : 0;
          MoleculeTupleIO pt( r.x, r.y, r.z, 0., 0., 0., id0+a, tp.m_type[a], g, cm, tp.m_charge[a], poly );
          IJK loc = grid->locate_cell( r );
          loc = IJK{ std::clamp(loc.i,ssize_t(0),grid_dims.i-1) , std::clamp(loc.j,ssize_t(0),grid_dims.j-1) , std::clamp(loc.k,ssize_t(0),grid_dims.k-1) };
          grid->cell(loc).push_back( pt );
          ++ local_atoms;
        }
      }
      grid->rebuild_particle_offsets();

      uint64_t total_atoms = local_atoms;
      MPI_Allreduce( MPI_IN_PLACE, &total_atoms, 1, MPI_UINT64_T, MPI_SUM, *mpi );
      if( total_atoms != n_atoms ) fatal_error() << "lattice_molecule: generated "<<total_atoms<<" atoms, expected "<<n_atoms << std::endl;

      // 7. report
      lout << "Symmetry ops     = "<<ops.size() << ( space_group.has_value() ? " ("+(*space_group)+")" : std::string() ) << std::endl;
      for(size_t t=0;t<tpls.size();t++)
      {
        size_t z = 0;
        for(const auto& mi : ucell) if( mi.m_template == int(t) ) ++z;
        lout << "Template         = "<<tpls[t].m_name<<" : "<<tpls[t].m_frac.size()<<" atoms, Z = "<<z<< std::endl;
      }
      lout << "Unit cell        = "<<mols_per_cell<<" molecules, "<<atoms_per_cell<<" atoms"<< std::endl;
      lout << "Repeat           = "<<rep<< std::endl;
      lout << "Particles        = "<<n_atoms<< std::endl;
      lout << "Molecules        = "<<n_molecules<< std::endl;
      lout << "Domain XForm     = "<<domain->xform()<<std::endl;
      lout << "Domain bounds    = "<<domain->bounds()<<std::endl;
      lout << "Cell size        = "<<domain->cell_size()<<std::endl;
      lout << "Grid dimensions  = "<<domain->grid_dimension()<<" ("<<grid_cell_count(domain->grid_dimension())<<" cells)"<< std::endl;
      lout << "================================="<< std::endl;
#     ifndef NDEBUG
      bool particles_inside_cell = check_particles_inside_cell(*grid);
      assert( particles_inside_cell );
#     endif
    }

  private:

    inline int species_index( const std::string& name )
    {
      for(size_t i=0;i<species->size();i++) if( species->at(i).name() == name ) return i;
      std::string known;
      for(size_t i=0;i<species->size();i++) known += " " + species->at(i).name();
      fatal_error() << "lattice_molecule: unknown species '"<<name<<"', declared species are :"<<known << std::endl;
      return -1;
    }

    inline LatticeMoleculeResolved resolve_template( const YAML::Node& node , const Mat3d& inv_H )
    {
      static const std::set<std::string> keys = { "name","atoms","file","species_key","species_map","species","coordinates",
                                                  "bonds","connectivity","bond_tolerance","charges","reactivity" };
      for(const auto& kv : node)
      {
        const std::string k = kv.first.as<std::string>();
        if( keys.find(k) == keys.end() ) fatal_error() << "lattice_molecule: unknown template key '"<<k<<"'" << std::endl;
      }
      if( ! node["name"] ) fatal_error() << "lattice_molecule: template without name" << std::endl;

      LatticeMoleculeTemplate raw;
      raw.m_name = node["name"].as<std::string>();
      const std::string coords = node["coordinates"] ? node["coordinates"].as<std::string>() : "cartesian";
      if( coords != "cartesian" && coords != "fractional" ) fatal_error() << "lattice_molecule: coordinates must be cartesian or fractional" << std::endl;
      raw.m_fractional = ( coords == "fractional" );

      if( node["atoms"].IsDefined() == node["file"].IsDefined() ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" needs either atoms or file" << std::endl;
      bool file_bonds = false;
      if( node["file"] )
      {
        const std::string fname = onika::data_file_path( node["file"].as<std::string>() );
        std::string ext = fname.substr( fname.rfind('.')+1 );
        for(auto& ch : ext) ch = std::tolower(static_cast<unsigned char>(ch));
        const std::string skey = node["species_key"] ? node["species_key"].as<std::string>() : "type";
        if( ext == "mol" || ext == "sdf" ) read_mdl_molfile( fname, raw );
        else if( ext == "mol2" ) read_tripos_mol2( fname, skey, raw );
        else fatal_error() << "lattice_molecule: "<<fname<<" : unknown template file format (.mol, .sdf or .mol2)" << std::endl;
        if( raw.m_fractional ) fatal_error() << "lattice_molecule: template files have cartesian coordinates" << std::endl;
        file_bonds = true;
      }
      else
      {
        for(const auto& at : node["atoms"])
        {
          if( ! at.IsSequence() || ( at.size()!=4 && at.size()!=5 ) ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : atoms are [ species, x, y, z ] or [ species, x, y, z, charge ]" << std::endl;
          raw.m_atom_key.push_back( at[0].as<std::string>() );
          raw.m_atom_z.push_back( 0 );
          if( raw.m_fractional ) raw.m_atom_pos.push_back( Vec3d{ at[1].as<double>() , at[2].as<double>() , at[3].as<double>() } );
          else raw.m_atom_pos.push_back( Vec3d{ lattice_molecule_length(at[1]) , lattice_molecule_length(at[2]) , lattice_molecule_length(at[3]) } );
          raw.m_atom_charge.push_back( at.size()==5 ? at[4].as<onika::physics::Quantity>().convert() : 0.0 );
        }
        raw.m_has_charges = ! raw.m_atom_pos.empty() && std::all_of( node["atoms"].begin(), node["atoms"].end(), [](const YAML::Node& a){ return a.size()==5; } );
      }
      const size_t na = raw.m_atom_pos.size();
      if( na == 0 ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" has no atom" << std::endl;

      LatticeMoleculeResolved tp;
      tp.m_name = raw.m_name;

      // species
      std::vector<std::string> sp_names = raw.m_atom_key;
      if( node["species_map"] )
      {
        const auto smap = node["species_map"].as< std::map<std::string,std::string> >();
        for(auto& s : sp_names) { const auto it = smap.find(s); if( it != smap.end() ) s = it->second; }
      }
      if( node["species"] )
      {
        sp_names = node["species"].as< std::vector<std::string> >();
        if( sp_names.size() != na ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : species has "<<sp_names.size()<<" entries for "<<na<<" atoms" << std::endl;
      }
      for(const auto& s : sp_names) tp.m_type.push_back( species_index(s) );

      // charges
      const std::string charges = node["charges"] ? node["charges"].as<std::string>() : "species";
      if( charges == "species" ) { for(int t : tp.m_type) tp.m_charge.push_back( species->at(t).m_charge ); }
      else if( charges == "template" )
      {
        if( ! raw.m_has_charges ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : charges: template, but the template has no charge for every atom" << std::endl;
        tp.m_charge = raw.m_atom_charge;
      }
      else fatal_error() << "lattice_molecule: charges must be species or template" << std::endl;

      // fractional positions
      for(const auto& r : raw.m_atom_pos) tp.m_frac.push_back( raw.m_fractional ? r : inv_H * r );

      // bonds
      std::vector< std::pair<int,int> > bonds;
      const YAML::Node bnode = node["bonds"];
      const YAML::Node cnode = node["connectivity"];
      if( bnode && cnode ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : give bonds or connectivity, not both" << std::endl;
      const bool auto_bonds = ( bnode && bnode.IsScalar() && bnode.as<std::string>()=="auto" ) || ( !bnode && !cnode && !file_bonds );
      if( auto_bonds )
      {
        const double ftol = node["bond_tolerance"] ? node["bond_tolerance"].as<double>() : 1.15;
        const Mat3d Hm = inverse(inv_H);
        std::vector<double> rcov(na);
        for(size_t a=0;a<na;a++)
        {
          unsigned int z = species->at(tp.m_type[a]).m_z;
          if( z == 0 ) z = raw.m_atom_z[a];
          rcov[a] = covalent_radius( z );
          if( rcov[a] == 0.0 ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : automatic bonds need the atomic number (species key z) of "<<sp_names[a] << std::endl;
        }
        for(size_t a=0;a<na;a++) for(size_t b=a+1;b<na;b++)
        {
          const double d = norm( Hm * ( tp.m_frac[b] - tp.m_frac[a] ) );
          if( d < ftol * ( rcov[a] + rcov[b] ) ) bonds.push_back( { int(a) , int(b) } );
        }
      }
      else if( bnode )
      {
        for(const auto& b : bnode)
        {
          const auto p = b.as< std::vector<int> >();
          if( p.size() != 2 ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : a bond is a pair of 1-based atom indices" << std::endl;
          bonds.push_back( { p[0]-1 , p[1]-1 } );
        }
      }
      else bonds = raw.m_bonds;

      tp.m_neighbors.assign( na , std::array<int,4>{-1,-1,-1,-1} );
      if( cnode )
      {
        // ordered neighbour lists (the order sets the atom order of improper torsions), kept as given
        if( ! cnode.IsSequence() || cnode.size() != na ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : connectivity needs one list per atom ("<<na<<")" << std::endl;
        for(size_t a=0;a<na;a++)
        {
          const auto nb = cnode[a].as< std::vector<int> >();
          if( nb.size() > 4 ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : atom "<<a+1<<" has more than 4 bonds" << std::endl;
          for(size_t k=0;k<nb.size();k++)
          {
            if( nb[k]<1 || size_t(nb[k])>na || size_t(nb[k])==a+1 ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : bad neighbour "<<nb[k]<<" of atom "<<a+1 << std::endl;
            tp.m_neighbors[a][k] = nb[k]-1;
          }
        }
        for(size_t a=0;a<na;a++) for(int k=0;k<4;k++)
        {
          const int b = tp.m_neighbors[a][k];
          if( b < 0 ) continue;
          if( std::count( tp.m_neighbors[a].begin(), tp.m_neighbors[a].end(), b ) != 1 ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : neighbour "<<b+1<<" of atom "<<a+1<<" given twice" << std::endl;
          if( std::find( tp.m_neighbors[b].begin(), tp.m_neighbors[b].end(), int(a) ) == tp.m_neighbors[b].end() )
          {
            fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : atom "<<a+1<<" lists "<<b+1<<" as neighbour, but not the reverse" << std::endl;
          }
          if( int(a) < b ) bonds.push_back( { int(a) , b } );
        }
      }
      auto add_neighbor = [&](int a, int b)
      {
        for(int k=0;k<4;k++)
        {
          if( tp.m_neighbors[a][k] == b ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : bond "<<a+1<<"-"<<b+1<<" given twice" << std::endl;
          if( tp.m_neighbors[a][k] == -1 ) { tp.m_neighbors[a][k] = b; return; }
        }
        fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : atom "<<a+1<<" has more than 4 bonds" << std::endl;
      };
      if( ! cnode ) for(const auto& b : bonds)
      {
        if( b.first<0 || b.second<0 || size_t(b.first)>=na || size_t(b.second)>=na || b.first==b.second )
        {
          fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : bad bond "<<b.first+1<<"-"<<b.second+1 << std::endl;
        }
        add_neighbor( b.first , b.second );
        add_neighbor( b.second , b.first );
      }

      // connected ?
      std::vector<int> seen( na , 0 ); std::vector<int> stack = {0}; seen[0]=1; size_t nseen = 1;
      while( ! stack.empty() )
      {
        const int a = stack.back(); stack.pop_back();
        for(int k=0;k<4;k++) { const int b = tp.m_neighbors[a][k]; if( b>=0 && !seen[b] ) { seen[b]=1; ++nseen; stack.push_back(b); } }
      }
      if( nseen != na )
      {
        lout << "lattice_molecule: WARNING, template "<<raw.m_name<<" is not connected ("<<nseen<<" of "<<na<<" atoms bonded to atom 1) : its fragments share one molecule id" << std::endl;
      }

      // reactivity
      if( node["reactivity"] )
      {
        const auto rn = node["reactivity"].as< std::vector<std::string> >();
        if( rn.size() != na ) fatal_error() << "lattice_molecule: template "<<raw.m_name<<" : reactivity has "<<rn.size()<<" entries for "<<na<<" atoms" << std::endl;
        for(const auto& s : rn)
        {
          int r = POLY_INERT;
          if( ! polymer_reactivity_from_name(s,r) ) fatal_error() << "lattice_molecule: unknown reactivity '"<<s<<"'" << std::endl;
          tp.m_reactivity.push_back( r );
        }
        tp.m_has_reactivity = true;
      }

      ldbg << "lattice_molecule: template "<<tp.m_name<<" : "<<na<<" atoms, "<<bonds.size()<<" bonds" << std::endl;
      return tp;
    }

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

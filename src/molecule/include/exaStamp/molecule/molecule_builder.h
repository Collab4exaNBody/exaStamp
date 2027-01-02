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

#pragma once

// Shared parts of the molecule builders (lattice_molecule, insert_molecules) :
//  - molecule templates resolved against the species (inline atoms, .mol, .mol2, FAtomes)
//  - a portable random generator (same sequence on every platform and MPI process)
//  - an overlap test in a periodic triclinic box (cell hash in fractional coordinates)
//  - the insertion of new molecules into the grid, after the existing ones (atom ids, idmol, molecule types continue)

#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/grid_cell_particles/particle_region.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <onika/math/basic_types_accessors.h>
#include <onika/soatl/field_tuple.h>
#include <onika/log.h>
#include <onika/file_utils.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/molecule/molecule_species.h>
#include <exaStamp/molecule/polymer_state.h>
#include <exaStamp/molecule/lattice_molecule.h>
#include <exaStamp/lattice/lattice_box.h>
#include <yaml-cpp/yaml.h>

#include <vector>
#include <string>
#include <set>
#include <map>
#include <array>
#include <limits>
#include <algorithm>
#include <functional>
#include <mpi.h>

namespace exaStamp
{
  // YAML inputs : templates are kept as YAML nodes and decoded in execute(), once the species are known.
  struct LatticeMoleculeTemplateInput { YAML::Node m_node; };
  struct LatticeMoleculeCifInput { YAML::Node m_node; };
  using LatticeMoleculeTemplateInputs = std::vector<LatticeMoleculeTemplateInput>;

  // molecule template resolved against the species
  struct LatticeMoleculeResolved
  {
    std::string m_name;
    int m_moltype = 0;                             // molecule type (index in the molecule names)
    std::vector<int> m_type;                       // species index
    std::vector<double> m_charge;
    std::vector<int> m_reactivity;                 // POLY_* codes
    bool m_has_reactivity = false;
    std::vector<Vec3d> m_frac;                     // fractional positions in the crystal cell (cartesian if no cell), whole molecule
    std::vector< std::array<int,4> > m_neighbors;  // bonded atom indices, -1 = none
  };

  // one molecule of the unit cell
  struct LatticeMoleculeInstance
  {
    int m_template = 0;
    std::string m_operation;
    std::vector<Vec3d> m_frac;
  };
}

namespace YAML
{
  template<> struct convert< exaStamp::LatticeMoleculeCifInput >
  {
    static inline bool decode(const Node& node, exaStamp::LatticeMoleculeCifInput& t)
    {
      if( ! node.IsMap() ) return false;
      t.m_node = Clone(node);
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

  inline int molecule_builder_species_index( const ParticleSpecies& species, const std::string& name, const char* op )
  {
    for(size_t i=0;i<species.size();i++) if( species.at(i).name() == name ) return i;
    std::string known;
    for(size_t i=0;i<species.size();i++) known += " " + species.at(i).name();
    fatal_error() << op << ": unknown species '"<<name<<"', declared species are :"<<known << std::endl;
    return -1;
  }

  // template of a molecule. inv_H : inverse of the crystal cell matrix (positions are stored as fractions of the cell),
  // identity for a molecule without crystal (positions stay cartesian, ang).
  inline LatticeMoleculeResolved resolve_molecule_template( const YAML::Node& node , const Mat3d& inv_H , const ParticleSpecies& species , const char* op )
  {
    static const std::set<std::string> keys = { "name","atoms","file","species_key","species_map","species","coordinates",
                                                "bonds","connectivity","bond_tolerance","charges","reactivity","format","molecule" };
    for(const auto& kv : node)
    {
      const std::string k = kv.first.as<std::string>();
      if( keys.find(k) == keys.end() ) fatal_error() << op << ": unknown template key '"<<k<<"'" << std::endl;
    }
    if( ! node["name"] ) fatal_error() << op << ": template without name" << std::endl;

    LatticeMoleculeTemplate raw;
    raw.m_name = node["name"].as<std::string>();
    const std::string coords = node["coordinates"] ? node["coordinates"].as<std::string>() : "cartesian";
    if( coords != "cartesian" && coords != "fractional" ) fatal_error() << op << ": coordinates must be cartesian or fractional" << std::endl;
    raw.m_fractional = ( coords == "fractional" );

    if( node["atoms"].IsDefined() == node["file"].IsDefined() ) fatal_error() << op << ": template "<<raw.m_name<<" needs either atoms or file" << std::endl;
    bool file_bonds = false;
    bool is_fatomes = false;
    if( node["file"] )
    {
      const std::string fname = onika::data_file_path( node["file"].as<std::string>() );
      std::string ext = fname.substr( fname.rfind('.')+1 );
      for(auto& ch : ext) ch = std::tolower(static_cast<unsigned char>(ch));
      const std::string skey = node["species_key"] ? node["species_key"].as<std::string>() : "type";
      std::string fmt;
      if( node["format"] ) fmt = node["format"].as<std::string>();
      else
      {
        const std::string base = fname.substr( fname.rfind('/')+1 );
        if( ext == "mol" || ext == "sdf" || ext == "mol2" ) fmt = ext;
        else if( base.compare(0,7,"FAtomes") == 0 ) fmt = "fatomes";
      }
      if( node["molecule"] && fmt != "fatomes" ) fatal_error() << op << ": template key molecule is for FAtomes files" << std::endl;
      if( fmt == "mol" || fmt == "sdf" ) read_mdl_molfile( fname, raw );
      else if( fmt == "mol2" ) read_tripos_mol2( fname, skey, raw );
      else if( fmt == "fatomes" ) { read_fatomes_template( fname, node["molecule"] ? node["molecule"].as<long>() : -1 , raw ); is_fatomes = true; }
      else fatal_error() << op << ": "<<fname<<" : unknown template file format (.mol, .sdf, .mol2, or format: fatomes)" << std::endl;
      if( raw.m_fractional ) fatal_error() << op << ": template files have cartesian coordinates" << std::endl;
      file_bonds = true;
    }
    else
    {
      for(const auto& at : node["atoms"])
      {
        if( ! at.IsSequence() || ( at.size()!=4 && at.size()!=5 ) ) fatal_error() << op << ": template "<<raw.m_name<<" : atoms are [ species, x, y, z ] or [ species, x, y, z, charge ]" << std::endl;
        raw.m_atom_key.push_back( at[0].as<std::string>() );
        raw.m_atom_z.push_back( 0 );
        if( raw.m_fractional ) raw.m_atom_pos.push_back( Vec3d{ at[1].as<double>() , at[2].as<double>() , at[3].as<double>() } );
        else raw.m_atom_pos.push_back( Vec3d{ lattice_length(at[1]) , lattice_length(at[2]) , lattice_length(at[3]) } );
        raw.m_atom_charge.push_back( at.size()==5 ? at[4].as<onika::physics::Quantity>().convert() : 0.0 );
      }
      raw.m_has_charges = ! raw.m_atom_pos.empty() && std::all_of( node["atoms"].begin(), node["atoms"].end(), [](const YAML::Node& a){ return a.size()==5; } );
    }
    const size_t na = raw.m_atom_pos.size();
    if( na == 0 ) fatal_error() << op << ": template "<<raw.m_name<<" has no atom" << std::endl;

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
      if( sp_names.size() != na ) fatal_error() << op << ": template "<<raw.m_name<<" : species has "<<sp_names.size()<<" entries for "<<na<<" atoms" << std::endl;
    }
    for(const auto& s : sp_names) tp.m_type.push_back( molecule_builder_species_index(species,s,op) );

    // charges. FAtomes : the charges of the atoms (individual changes included), as read_fatomes_mol
    const std::string charges = node["charges"] ? node["charges"].as<std::string>() : ( is_fatomes ? "template" : "species" );
    if( charges == "species" ) { for(int t : tp.m_type) tp.m_charge.push_back( species.at(t).m_charge ); }
    else if( charges == "template" )
    {
      if( ! raw.m_has_charges ) fatal_error() << op << ": template "<<raw.m_name<<" : charges: template, but the template has no charge for every atom" << std::endl;
      tp.m_charge = raw.m_atom_charge;
    }
    else fatal_error() << op << ": charges must be species or template" << std::endl;

    // fractional positions
    for(const auto& r : raw.m_atom_pos) tp.m_frac.push_back( raw.m_fractional ? r : inv_H * r );

    // bonds
    std::vector< std::pair<int,int> > bonds;
    const YAML::Node bnode = node["bonds"];
    const YAML::Node cnode = node["connectivity"];
    if( bnode && cnode ) fatal_error() << op << ": template "<<raw.m_name<<" : give bonds or connectivity, not both" << std::endl;
    const bool auto_bonds = ( bnode && bnode.IsScalar() && bnode.as<std::string>()=="auto" ) || ( !bnode && !cnode && !file_bonds );
    if( auto_bonds )
    {
      const double ftol = node["bond_tolerance"] ? node["bond_tolerance"].as<double>() : 1.15;
      const Mat3d Hm = inverse(inv_H);
      std::vector<double> rcov(na);
      for(size_t a=0;a<na;a++)
      {
        unsigned int z = species.at(tp.m_type[a]).m_z;
        if( z == 0 ) z = raw.m_atom_z[a];
        rcov[a] = covalent_radius( z );
        if( rcov[a] == 0.0 ) fatal_error() << op << ": template "<<raw.m_name<<" : automatic bonds need the atomic number (species key z) of "<<sp_names[a] << std::endl;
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
        if( p.size() != 2 ) fatal_error() << op << ": template "<<raw.m_name<<" : a bond is a pair of 1-based atom indices" << std::endl;
        bonds.push_back( { p[0]-1 , p[1]-1 } );
      }
    }
    else bonds = raw.m_bonds;

    tp.m_neighbors.assign( na , std::array<int,4>{-1,-1,-1,-1} );
    const bool file_connectivity = ! bnode && ! cnode && ! raw.m_connectivity.empty();
    if( file_connectivity )
    {
      // ordered neighbour lists of the file (FAtomes Zmatrice), kept as given
      tp.m_neighbors = raw.m_connectivity;
      for(size_t a=0;a<na;a++) for(int k=0;k<4;k++)
      {
        const int b = tp.m_neighbors[a][k];
        if( b < 0 ) continue;
        if( std::find( tp.m_neighbors[b].begin(), tp.m_neighbors[b].end(), int(a) ) == tp.m_neighbors[b].end() )
        {
          fatal_error() << op << ": template "<<raw.m_name<<" : atom "<<a+1<<" lists "<<b+1<<" as neighbour, but not the reverse" << std::endl;
        }
        if( int(a) < b ) bonds.push_back( { int(a) , b } );
      }
    }
    else if( cnode )
    {
      // ordered neighbour lists (the order sets the atom order of improper torsions), kept as given
      if( ! cnode.IsSequence() || cnode.size() != na ) fatal_error() << op << ": template "<<raw.m_name<<" : connectivity needs one list per atom ("<<na<<")" << std::endl;
      for(size_t a=0;a<na;a++)
      {
        const auto nb = cnode[a].as< std::vector<int> >();
        if( nb.size() > 4 ) fatal_error() << op << ": template "<<raw.m_name<<" : atom "<<a+1<<" has more than 4 bonds" << std::endl;
        for(size_t k=0;k<nb.size();k++)
        {
          if( nb[k]<1 || size_t(nb[k])>na || size_t(nb[k])==a+1 ) fatal_error() << op << ": template "<<raw.m_name<<" : bad neighbour "<<nb[k]<<" of atom "<<a+1 << std::endl;
          tp.m_neighbors[a][k] = nb[k]-1;
        }
      }
      for(size_t a=0;a<na;a++) for(int k=0;k<4;k++)
      {
        const int b = tp.m_neighbors[a][k];
        if( b < 0 ) continue;
        if( std::count( tp.m_neighbors[a].begin(), tp.m_neighbors[a].end(), b ) != 1 ) fatal_error() << op << ": template "<<raw.m_name<<" : neighbour "<<b+1<<" of atom "<<a+1<<" given twice" << std::endl;
        if( std::find( tp.m_neighbors[b].begin(), tp.m_neighbors[b].end(), int(a) ) == tp.m_neighbors[b].end() )
        {
          fatal_error() << op << ": template "<<raw.m_name<<" : atom "<<a+1<<" lists "<<b+1<<" as neighbour, but not the reverse" << std::endl;
        }
        if( int(a) < b ) bonds.push_back( { int(a) , b } );
      }
    }
    auto add_neighbor = [&](int a, int b)
    {
      for(int k=0;k<4;k++)
      {
        if( tp.m_neighbors[a][k] == b ) fatal_error() << op << ": template "<<raw.m_name<<" : bond "<<a+1<<"-"<<b+1<<" given twice" << std::endl;
        if( tp.m_neighbors[a][k] == -1 ) { tp.m_neighbors[a][k] = b; return; }
      }
      fatal_error() << op << ": template "<<raw.m_name<<" : atom "<<a+1<<" has more than 4 bonds" << std::endl;
    };
    if( ! cnode && ! file_connectivity ) for(const auto& b : bonds)
    {
      if( b.first<0 || b.second<0 || size_t(b.first)>=na || size_t(b.second)>=na || b.first==b.second )
      {
        fatal_error() << op << ": template "<<raw.m_name<<" : bad bond "<<b.first+1<<"-"<<b.second+1 << std::endl;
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
      lout << op << ": WARNING, template "<<raw.m_name<<" is not connected ("<<nseen<<" of "<<na<<" atoms bonded to atom 1) : its fragments share one molecule id" << std::endl;
    }

    // reactivity
    if( node["reactivity"] )
    {
      const auto rn = node["reactivity"].as< std::vector<std::string> >();
      if( rn.size() != na ) fatal_error() << op << ": template "<<raw.m_name<<" : reactivity has "<<rn.size()<<" entries for "<<na<<" atoms" << std::endl;
      for(const auto& s : rn)
      {
        int r = POLY_INERT;
        if( ! polymer_reactivity_from_name(s,r) ) fatal_error() << op << ": template "<<raw.m_name<<" : "<<polymer_reactivity_name_error(s) << std::endl;
        tp.m_reactivity.push_back( r );
      }
      tp.m_has_reactivity = true;
    }
    else if( ! raw.m_reactivity.empty() )
    {
      tp.m_reactivity = raw.m_reactivity;
      tp.m_has_reactivity = true;
    }

    ldbg << op << ": template "<<tp.m_name<<" : "<<na<<" atoms, "<<bonds.size()<<" bonds" << std::endl;
    return tp;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // splitmix64 : a portable generator, the same sequence on every platform, compiler and MPI process (the
  // distributions of <random> are implementation defined)
  struct MoleculeBuilderRng
  {
    uint64_t m_state = 0;
    explicit MoleculeBuilderRng( uint64_t seed ) : m_state( seed ) {}
    inline uint64_t next()
    {
      uint64_t z = ( m_state += 0x9E3779B97F4A7C15ull );
      z = ( z ^ (z >> 30) ) * 0xBF58476D1CE4E5B9ull;
      z = ( z ^ (z >> 27) ) * 0x94D049BB133111EBull;
      return z ^ (z >> 31);
    }
    // uniform in [0,1)
    inline double uniform() { return double( next() >> 11 ) * 0x1.0p-53; }
    // uniform integer in [0,n)
    inline uint64_t below( uint64_t n ) { return n==0 ? 0 : uint64_t( uniform() * double(n) ) % n; }
  };

  // uniform random rotation (Shoemake's quaternion method)
  inline Mat3d molecule_builder_random_rotation( MoleculeBuilderRng& rng )
  {
    const double u1 = rng.uniform(), u2 = rng.uniform(), u3 = rng.uniform();
    const double s1 = std::sqrt(1.0-u1), s2 = std::sqrt(u1);
    const double w = s1*std::sin(2*M_PI*u2), x = s1*std::cos(2*M_PI*u2), y = s2*std::sin(2*M_PI*u3), z = s2*std::cos(2*M_PI*u3);
    return Mat3d{ 1-2*(y*y+z*z) , 2*(x*y-w*z)   , 2*(x*z+w*y) ,
                  2*(x*y+w*z)   , 1-2*(x*x+z*z) , 2*(y*z-w*x) ,
                  2*(x*z-w*y)   , 2*(y*z+w*x)   , 1-2*(x*x+y*y) };
  }

  // Adds molecules to the grid. mol_template[k] : template of new molecule k (index in tpls), atom_frac(k, f) fills
  // the positions of molecule k as fractions of the box (whole molecule, not wrapped). The molecule types are matched by
  // name to molecules->m_molecules (new names are added). Atom ids start at first_id, idmol at first_idmol, in the
  // order of k. Every process calls it with the same molecules : if each process holds the whole grid (setup, before
  // the domain decomposition), molecule k is created by one process (contiguous ranges), otherwise each process
  // creates the atoms of its own cells. Returns the number of atoms added (all processes).
  template<class GridT>
  inline uint64_t molecule_builder_add( MPI_Comm comm, const Domain& domain, GridT& grid, MoleculeSpeciesVector& molecules,
                                        const std::vector<LatticeMoleculeResolved>& tpls, const std::vector<int>& mol_template,
                                        const std::function<void(uint64_t, std::vector<Vec3d>&)>& atom_frac,
                                        uint64_t first_id, uint64_t first_idmol, const char* op )
  {
    using MoleculeTupleIO = onika::soatl::FieldTuple<field::_rx, field::_ry, field::_rz, field::_vx, field::_vy, field::_vz, field::_id, field::_type, field::_idmol, field::_cmol, field::_charge, field::_polystate>;
    int rank=0, np=1;
    MPI_Comm_rank( comm, &rank );
    MPI_Comm_size( comm, &np );

    LatticeBox box; box.init( domain );

    // molecule types
    std::vector<int> moltype( tpls.size() );
    for(size_t t=0;t<tpls.size();t++)
    {
      int mt = molecules.molecule_type_index( tpls[t].m_name );
      if( mt < 0 )
      {
        MoleculeSpecies mol = {};
        mol.set_name( tpls[t].m_name );
        molecules.m_molecules.push_back( mol );
        mt = molecules.m_molecules.size() - 1;
      }
      moltype[t] = mt;
    }
    if( molecules.m_molecules.size() > 255 ) fatal_error() << op << ": at most 255 molecule types" << std::endl;
    const uint64_t n_new = mol_template.size();
    // m_molecule_type : an empty table means type 0 for the existing molecules
    if( molecules.m_molecule_type.size() < first_idmol ) molecules.m_molecule_type.resize( first_idmol , 0 );
    molecules.m_molecule_type.resize( first_idmol + n_new );
    for(uint64_t k=0;k<n_new;k++) molecules.m_molecule_type[ first_idmol + k ] = moltype[ mol_template[k] ];
    molecules.m_unfold_anchor_id.clear();
    molecules.m_unfold_anchor_pos.clear();

    // atom id of the first atom of each molecule
    std::vector<uint64_t> id0( n_new+1 , first_id );
    for(uint64_t k=0;k<n_new;k++) id0[k+1] = id0[k] + tpls[ mol_template[k] ].m_type.size();

    // whole grid on every process ?
    const IJK dims = grid.dimension();
    const bool whole = lattice_whole_grid( comm, domain, grid );
    const uint64_t k_begin = whole ? ( n_new * rank ) / np : 0;
    const uint64_t k_end   = whole ? ( n_new * (rank+1) ) / np : n_new;

    constexpr uint64_t NO_BOND = std::numeric_limits<uint64_t>::max();
    uint64_t local_atoms = 0;
    std::vector<Vec3d> f;
    for(uint64_t k=k_begin;k<k_end;k++)
    {
      const auto& tp = tpls[ mol_template[k] ];
      const uint64_t g = first_idmol + k;
      atom_frac( k , f );
      if( f.size() != tp.m_type.size() ) fatal_error() << op << ": internal error, "<<f.size()<<" positions for "<<tp.m_type.size()<<" atoms" << std::endl;
      for(size_t a=0;a<f.size();a++)
      {
        const Vec3d fw = lattice_wrap( box, f[a] );
        const Vec3d r = box.grid_of_frac( fw );
        IJK loc = grid.locate_cell( r );
        if( whole )
        {
          loc = IJK{ std::clamp(loc.i,ssize_t(0),dims.i-1) , std::clamp(loc.j,ssize_t(0),dims.j-1) , std::clamp(loc.k,ssize_t(0),dims.k-1) };
        }
        else if( ! grid.contains(loc) || grid.is_ghost_cell(loc) ) continue;
        AtomBondConnectivity cm = { NO_BOND , NO_BOND , NO_BOND , NO_BOND };
        for(int q=0;q<4;q++) if( tp.m_neighbors[a][q] >= 0 ) cm[q] = id0[k] + tp.m_neighbors[a][q];
        const uint64_t poly = tp.m_has_reactivity ? polymer_state_encode( g , tp.m_reactivity[a] ) : 0;
        MoleculeTupleIO pt( r.x, r.y, r.z, 0., 0., 0., id0[k]+a, tp.m_type[a], g, cm, tp.m_charge[a], poly );
        grid.cell(loc).push_back( pt , grid.cell_allocator() );
        ++ local_atoms;
      }
    }
    grid.rebuild_particle_offsets();

    uint64_t total_atoms = local_atoms;
    MPI_Allreduce( MPI_IN_PLACE, &total_atoms, 1, MPI_UINT64_T, MPI_SUM, comm );
    if( total_atoms != id0[n_new] - first_id )
    {
      fatal_error() << op << ": created "<<total_atoms<<" atoms, expected "<<id0[n_new]-first_id<<" (atoms outside the domain ?)" << std::endl;
    }
    return total_atoms;
  }


}

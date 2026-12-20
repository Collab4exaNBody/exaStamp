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
#include <onika/math/basic_types_stream.h>
#include <onika/math/basic_types_operators.h>
#include <onika/math/basic_types_yaml.h>
#include <onika/math/basic_types_accessors.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/lattice/atom_crystal.h>
#include <exanb/grid_cell_particles/particle_region.h>

#include <vector>
#include <string>
#include <sstream>
#include <limits>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  template<typename GridT>
  class OrientedLattice : public OperatorNode
  {
    static constexpr uint64_t MARK = uint64_t(1) << 63;

    ADD_SLOT( MPI_Comm              , mpi                 , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( Domain                , domain              , INPUT_OUTPUT );
    ADD_SLOT( GridT                 , grid                , INPUT_OUTPUT );
    ADD_SLOT( ParticleSpecies       , species             , INPUT , REQUIRED , DocString{"Declared species"} );

    ADD_SLOT( AtomCrystalInput      , crystal             , INPUT , REQUIRED , DocString{"Crystal : { structure: FCC, a: 3.615 ang, types: [Cu] } (SC, BCC, FCC, DIAMOND, ZINCBLENDE, ROCKSALT, FLUORITE, CSCL, L12, PEROVSKITE, HCP, WURTZITE), { cell, positions, types, space_group } or { cif: { file, species_key, species_map } }. Miller indices are those of this (conventional) cell"} );
    ADD_SLOT( LatticeOrientation , orientation    , INPUT , OPTIONAL , DocString{"Oriented supercell : { plane: [h,k,l], x_direction: [u,v,w], max_index: 6 }. The plane (hkl) is normal to z, x_direction (in the plane, default the shortest lattice vector) along x"} );
    ADD_SLOT( LatticeSupercell , supercell        , INPUT , OPTIONAL , DocString{"Explicit supercell : three integer vectors of the conventional cell, [ [n11,n12,n13], [..], [..] ]. Exclusive with orientation"} );
    ADD_SLOT( IJK                   , repeat              , INPUT , IJK{1,1,1} , DocString{"Number of (super)cells along the three cell vectors"} );
    ADD_SLOT( Vec3d                 , size                , INPUT , OPTIONAL , DocString{"Target lengths along the three (super)cell vectors (ang), instead of repeat"} );
    ADD_SLOT( std::string           , termination         , INPUT , std::string("none") , DocString{"Faces normal to the third cell vector : none, auto (middle of the widest gap between atomic planes), a species name (just below a plane of this species) or a fraction of A3"} );
    ADD_SLOT( double                , extension           , INPUT , 0.0 , DocString{"Length (ang) added to the box along the third cell vector, left empty above the crystal"} );
    ADD_SLOT( LatticeBicrystal , bicrystal        , INPUT , OPTIONAL , DocString{"In-plane supercell for a second crystal : { crystal (default the same), plane, x_direction, max_strain, min_length, max_length, parallel, misorientation, objective, candidates, directions, layers, gap, termination, orthogonal }"} );
    ADD_SLOT( bool                  , append              , INPUT , false , DocString{"Keep the domain and the existing particles : the crystal is tiled over the domain (inside region), new atoms get the next ids"} );
    ADD_SLOT( double                , min_distance        , INPUT , 0.0 , DocString{"append : an atom closer than this distance (ang) to an existing atom is not created; with a crystal that is not periodic with the domain, of two new atoms closer than this through a boundary the one at the upper face is not created"} );
    ADD_SLOT( LatticeMatch  , match               , INPUT , OPTIONAL , DocString{"append : map the plane lattice of the crystal onto the first two domain vectors (true or { max_strain, max_index, twist, directions }) : the atoms are strained by the printed amount"} );
    ADD_SLOT( Vec3d                 , origin              , INPUT , OPTIONAL , DocString{"append : origin of the crystal lattice (ang, physical frame)"} );
    ADD_SLOT( long                  , layers              , INPUT , OPTIONAL , DocString{"append : number of whole layers (cells along A3) of the crystal, from its lower face"} );
    ADD_SLOT( double                , gap                 , INPUT , OPTIONAL , DocString{"append : distance (ang, along z) from the highest existing atom to the lowest new atom; replaces origin.z"} );
    ADD_SLOT( ParticleRegions       , particle_regions    , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG     , region              , INPUT , OPTIONAL , DocString{"Only the atoms inside this region (or boolean expression of regions) are created"} );

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(
Atomic crystal in any orientation, for single crystals, surfaces, bicrystals, grain boundaries and interfaces. The
crystal is a built-in structure, a cell with positions (and an optional space group) or a CIF file. Miller indices are
given in the conventional cell; centred lattices (FCC, BCC, diamond, ...) are handled through their primitive cell,
so that the oriented supercells are the smallest ones, and directions are printed in the conventional cell, with
fractions ([1/2,-1/2,0]).

Keys : orientation (plane (hkl) normal to z, x_direction along x),
supercell, repeat or size, termination (auto : the middle of the widest gap between atomic planes; a species : the
face just below a plane of this species, e.g. an O-terminated oxide), extension, bicrystal (common in-plane box with a
second crystal : candidates with their [uvw], strain, misorientation; layers and gap compute the extension), append
with match (the plane lattice is strained onto the box), origin, gap, layers, min_distance and region.

The domain is triclinic (box vectors : the supercell, A1 along x, A2 in the xy plane), periodic in the 3 directions;
the grid is split over the MPI processes. Atoms get dense ids (after the existing ones with append).
)EOF";
    }

    inline void execute() override final
    {
      int rank=0, np=1;
      MPI_Comm_rank(*mpi, &rank);
      MPI_Comm_size(*mpi, &np);
      lout << "======== oriented_lattice ========" << std::endl;

      const AtomCrystal X = atom_crystal_from_yaml( crystal->m_node );
      const LatticeIndexing ix = X.indexing();
      Mat3d H = X.m_Hp;
      std::vector<Vec3d> frac = X.m_pfrac;
      std::vector<std::string> types = X.m_ptype;
      LatticeIMat3 N = { LatticeIVec3{1,0,0} , LatticeIVec3{0,1,0} , LatticeIVec3{0,0,1} };
      std::string orientation_report, bicrystal_report;
      m_second_thickness = 0.0;

      if( orientation.has_value() && supercell.has_value() ) fatal_error() << "oriented_lattice: give orientation or supercell, not both" << std::endl;
      if( orientation.has_value() )
      {
        const auto res = lattice_oriented_supercell( H, X.plane_to_primitive( orientation->m_plane ), X.direction_to_primitive( orientation->m_x_direction ), orientation->m_max_index, ix );
        N = res.m_supercell;
        orientation_report = res.m_report;
      }
      else if( supercell.has_value() )
      {
        for(int c=0;c<3;c++)
        {
          if( ! X.dir_to_primitive( supercell->m_vectors[c], 1, N[c] ) ) fatal_error() << "oriented_lattice: supercell vector "<<lattice_ivec_str(supercell->m_vectors[c])<<" is not a lattice vector" << std::endl;
        }
        std::ostringstream s;
        s << "supercell A1 = "<<ix.dir(N[0])<<" , A2 = "<<ix.dir(N[1])<<" , A3 = "<<ix.dir(N[2]);
        orientation_report = s.str();
      }
      if( orientation.has_value() || supercell.has_value() ) lattice_check_supercell( N );
      // orthogonal : A3 along the normal; also A2 normal to A1 when the in-plane cell is not searched (bicrystal, match)
      auto make_orthogonal = [&](bool in_plane)
      {
        LatticeIMat3 No; std::string rep;
        if( ! lattice_orthogonal_supercell( H, N, std::max( 12L , orientation->m_max_index ), in_plane, No, rep, ix ) )
          fatal_error() << "oriented_lattice: orientation orthogonal : no lattice vector along the normal (or normal to A1 in the plane) with components up to "<<std::max(12L,orientation->m_max_index) << std::endl;
        N = No;
        orientation_report += std::string("\n                   ") + rep;
      };
      const bool orth = orientation.has_value() && orientation->m_orthogonal;
      if( orth && ! bicrystal.has_value() ) make_orthogonal( ! match.has_value() );

      if( bicrystal.has_value() )
      {
        const auto& bc = *bicrystal;
        if( bc.m_has_cell ) fatal_error() << "oriented_lattice: the second crystal of bicrystal is given by crystal (as the crystal key), not cell" << std::endl;
        const AtomCrystal X2 = bc.m_crystal.IsDefined() && ! bc.m_crystal.IsNull() ? atom_crystal_from_yaml( bc.m_crystal ) : X;
        const LatticeIndexing ix2 = X2.indexing();
        LatticeBicrystal bp = bc;
        bp.m_plane = X2.plane_to_primitive( bc.m_plane );
        bp.m_x_direction = X2.direction_to_primitive( bc.m_x_direction );
        bp.m_parallel_first = X.direction_to_primitive( bc.m_parallel_first );
        bp.m_parallel_second = X2.direction_to_primitive( bc.m_parallel_second );
        if( bc.m_has_directions )
        {
          for(int d=0;d<2;d++)
          {
            if( ! X.dir_to_primitive( bc.m_directions[d], bc.m_directions_den, bp.m_directions[d] ) )
              fatal_error() << "oriented_lattice: bicrystal direction "<<(d+1)<<" is not a lattice vector of the first crystal" << std::endl;
          }
          bp.m_directions_den = 1;
        }
        bp.m_rectangular = orth;
        const auto bs = lattice_bicrystal_search( H, N, bp, X2.m_Hp, ix, ix2 );
        bicrystal_report = bs.m_report;
        if( orth ) make_orthogonal( false );
        LatticeIMat3 N2 = bs.m_N2;
        if( bc.m_orthogonal )
        {
          LatticeIMat3 No; std::string rep;
          if( ! lattice_orthogonal_supercell( X2.m_Hp, N2, std::max( 12L , bc.m_max_index ), false, No, rep, ix2 ) ) fatal_error() << "oriented_lattice: bicrystal orthogonal : no lattice vector of the second crystal along the normal" << std::endl;
          N2 = No;
        }
        if( bc.m_layers > 0 )
        {
          if( bc.m_gap < 0.0 ) fatal_error() << "oriented_lattice: bicrystal gap must be positive" << std::endl;
          Mat3d H2 = X2.m_Hp; std::vector<Vec3d> f2 = X2.m_pfrac; std::vector<std::string> t2 = X2.m_ptype;
          atom_crystal_supercell( N2, H2, f2, t2 );
          atom_crystal_termination( bc.m_termination, H2, f2, t2 );
          double lo2=0, hi2=0;
          atom_crystal_z_extent( H2, f2, lo2, hi2 );
          m_second_thickness = hi2 - lo2 + ( bc.m_layers - 1 ) * H2.m33;
        }
      }
      m_supercell = N;
      if( orientation.has_value() || supercell.has_value() || bicrystal.has_value() ) atom_crystal_supercell( N, H, frac, types );
      const std::string termination_report = atom_crystal_termination( *termination, H, frac, types );

      std::vector<unsigned int> tid( types.size() );
      for(size_t a=0;a<types.size();a++) tid[a] = atom_crystal_type_index( *species, types[a] );

      ParticleRegionCSGShallowCopy reg_copy;
      const ParticleRegionCSGShallowCopy* reg = nullptr;
      if( region.has_value() )
      {
        if( ! particle_regions.has_value() ) fatal_error() << "oriented_lattice: region is given, but particle_regions has no value" << std::endl;
        if( region->m_nb_operands == 0 ) region->build_from_expression_string( particle_regions->data() , particle_regions->size() );
        reg_copy = *region;
        reg = &reg_copy;
      }

      lout << "Crystal          = "<<atom_crystal_report( X ) << std::endl;
      if( ! orientation_report.empty() ) lout << "Orientation      = "<<orientation_report << std::endl;
      if( ! bicrystal_report.empty() ) lout << "Bicrystal        = "<<bicrystal_report << std::endl;
      if( ! termination_report.empty() ) lout << "Termination      = "<<termination_report << std::endl;
      lout << "Cell             = "<<frac.size()<<" atom(s), vectors "<<column1(H)<<" , "<<column2(H)<<" , "<<column3(H)<<" ang" << std::endl;

      if( *append ) execute_append( H, frac, tid, reg, ix );
      else execute_new( H, frac, tid, reg );
      lout << "=================================" << std::endl;
    }

  private:

    LatticeIMat3 m_supercell = { LatticeIVec3{1,0,0} , LatticeIVec3{0,1,0} , LatticeIVec3{0,0,1} };
    double m_second_thickness = 0.0;

    // a new domain holding the crystal
    inline void execute_new( const Mat3d& H, const std::vector<Vec3d>& frac, const std::vector<unsigned int>& tid, const ParticleRegionCSGShallowCopy* reg )
    {
      IJK rep = *repeat;
      if( size.has_value() )
      {
        const Vec3d L = { norm(column1(H)) , norm(column2(H)) , norm(column3(H)) };
        rep = IJK{ std::max(1L,std::lround(size->x/L.x)) , std::max(1L,std::lround(size->y/L.y)) , std::max(1L,std::lround(size->z/L.z)) };
      }
      if( bicrystal.has_value() ) { rep.i = 1; rep.j = 1; }
      if( rep.i<1 || rep.j<1 || rep.k<1 ) fatal_error() << "oriented_lattice: repeat must be positive" << std::endl;
      if( ! domain->periodic_boundary_x() || ! domain->periodic_boundary_y() || ! domain->periodic_boundary_z() )
      {
        fatal_error() << "oriented_lattice: the domain must be periodic in the 3 directions (domain: periodic: [true,true,true])" << std::endl;
      }
      if( *extension < 0.0 ) fatal_error() << "oriented_lattice: extension must be positive" << std::endl;
      Mat3d S = H * Mat3d{ double(rep.i),0.,0., 0.,double(rep.j),0., 0.,0.,double(rep.k) };
      const double L3 = norm( column3(S) );
      double ext = *extension;
      std::string layers_report;
      if( bicrystal.has_value() && bicrystal->m_layers > 0 )
      {
        if( *extension != 0.0 ) fatal_error() << "oriented_lattice: with bicrystal layers, the extension is computed : remove extension" << std::endl;
        double lo1=0, hi1=0;
        atom_crystal_z_extent( H, frac, lo1, hi1 );
        hi1 += ( rep.k - 1 ) * H.m33;
        const double g = bicrystal->m_gap;
        const double hz = hi1 - lo1 + 2.0*g + m_second_thickness;
        ext = L3 * ( hz / S.m33 - 1.0 );
        if( ext < 0.0 ) fatal_error() << "oriented_lattice: bicrystal layers : negative gap" << std::endl;
        std::ostringstream o;
        o << bicrystal->m_layers<<" layer(s) of the second crystal ("<<m_second_thickness<<" ang of atoms) between two gaps of "<<g<<" ang : extension "<<ext<<" ang, box height "<<hz<<" ang"
          << std::endl << "                   append the second crystal with gap: "<<g<<" ang, layers: "<<bicrystal->m_layers<<", termination: "<<bicrystal->m_termination;
        layers_report = o.str();
      }
      const double z_scale = L3 / ( L3 + ext );
      if( ext > 0.0 ) { const Vec3d a3 = column3(S) / z_scale; S.m13 = a3.x; S.m23 = a3.y; S.m33 = a3.z; }
      const Vec3d L = { norm(column1(S)) , norm(column2(S)) , norm(column3(S)) };
      const double cell_size = domain->cell_size() > 0.0 ? domain->cell_size() : 8.0;
      domain->set_cell_size( cell_size );
      const IJK grid_dims = { static_cast<ssize_t>(std::ceil(L.x/cell_size)) , static_cast<ssize_t>(std::ceil(L.y/cell_size)) , static_cast<ssize_t>(std::ceil(L.z/cell_size)) };
      domain->set_grid_dimension( grid_dims );
      const Vec3d dom_size = grid_dims * cell_size;
      domain->set_bounds( { {0.0,0.0,0.0} , dom_size } );
      const Mat3d dom_H = { dom_size.x,0.,0., 0.,dom_size.y,0., 0.,0.,dom_size.z };
      domain->set_xform( S * inverse(dom_H) );
      domain->set_expandable( false );
      atom_crystal_init_grid( *mpi, *domain, *grid );

      LatticeBox box; box.init( *domain );
      Vec3d fmin, fmax; atom_crystal_local_frac( *grid, box, fmin, fmax );
      const long r[3] = { rep.i, rep.j, rep.k };
      const double scale[3] = { 1.0, 1.0, z_scale };
      const double lo_f[3] = { fmin.x, fmin.y, fmin.z }, hi_f[3] = { fmax.x, fmax.y, fmax.z };
      long tlo[3], thi[3];
      for(int k=0;k<3;k++)
      {
        tlo[k] = std::max( 0L , long( std::floor( lo_f[k] * r[k] / scale[k] ) ) - 1 );
        thi[k] = std::min( r[k]-1 , long( std::ceil( hi_f[k] * r[k] / scale[k] ) ) + 1 );
      }
      for(long i=tlo[0];i<=thi[0];i++) for(long j=tlo[1];j<=thi[1];j++) for(long k=tlo[2];k<=thi[2];k++)
      {
        for(size_t a=0;a<frac.size();a++)
        {
          const Vec3d f = { ( frac[a].x + i ) / r[0] , ( frac[a].y + j ) / r[1] , ( frac[a].z + k ) / r[2] * z_scale };
          if( reg != nullptr && ! lattice_in_region( reg , box.phys_of_frac(f) ) ) continue;
          atom_crystal_push( *grid, box, f, tid[a], MARK );
        }
      }
      const auto counts = atom_crystal_assign_ids( *mpi, *grid, MARK, 1, 0 );
      lout << "Repeat           = "<<rep.i<<","<<rep.j<<","<<rep.k << std::endl;
      if( ext > 0.0 ) lout << "Extension        = "<<ext<<" ang along A3 : crystal from 0 to "<<z_scale<<" of the box" << std::endl;
      if( ! layers_report.empty() ) lout << "Second crystal   = "<<layers_report << std::endl;
      lout << "Box vectors      = "<<column1(S)<<" , "<<column2(S)<<" , "<<column3(S)<<" ang" << std::endl;
      lout << "Atoms            = "<<counts[0]<<" ("<<frac.size()*rep.i*rep.j*rep.k<<" sites"<<( reg ? ", region" : "" )<<")" << std::endl;
    }

    // the crystal tiles the existing domain, after the existing atoms
    inline void execute_append( const Mat3d& H, const std::vector<Vec3d>& frac, const std::vector<unsigned int>& tid, const ParticleRegionCSGShallowCopy* reg, const LatticeIndexing& ix )
    {
      int rank=0, np=1;
      MPI_Comm_rank(*mpi, &rank);
      MPI_Comm_size(*mpi, &np);
      if( size.has_value() || *extension != 0.0 ) lout << "oriented_lattice: WARNING, with append, repeat, size and extension are ignored (the crystal fills the domain)" << std::endl;
      if( domain->grid_dimension().i <= 0 ) fatal_error() << "oriented_lattice: append needs a domain (domain operator or a previous builder)" << std::endl;
      if( grid->number_of_cells() == 0 ) atom_crystal_init_grid( *mpi, *domain, *grid );
      LatticeBox box; box.init( *domain );
      const bool whole = lattice_whole_grid( *mpi, *domain, *grid );
      const double dmin = *min_distance;
      const bool need_atoms = dmin > 0.0 || gap.has_value() || layers.has_value();
      std::vector<Vec3d> existing;
      int64_t max_id = -1, max_idmol = -1;
      if( need_atoms ) lattice_existing_atoms( *mpi, *domain, *grid, box, existing, max_id, max_idmol );
      else
      {
        const auto* cells = grid->cells();
        for(size_t c=0;c<grid->number_of_cells();c++)
        {
          if( ! whole && grid->is_ghost_cell(c) ) continue;
          const uint64_t* id = cells[c][field::id];
          for(size_t p=0;p<cells[c].size();p++) max_id = std::max( max_id , int64_t(id[p]) );
        }
        MPI_Allreduce( MPI_IN_PLACE, &max_id, 1, MPI_INT64_T, MPI_MAX, *mpi );
      }
      LatticeOverlap overlap;
      if( dmin > 0.0 ) { overlap.init( box, dmin ); for(const auto& f : existing) overlap.insert( f ); }

      // match : G3 maps the plane lattice onto the box vectors (all the atoms are strained)
      Mat3d G3 = onika::math::make_identity_matrix();
      std::string match_report;
      if( match.has_value() )
      {
        const Vec3d B1 = column1(box.m_B), B2 = column2(box.m_B);
        if( std::fabs(B1.z) > 1.e-6*norm(B1) || std::fabs(B2.z) > 1.e-6*norm(B2) )
          fatal_error() << "oriented_lattice: match needs the first two domain vectors in the xy plane" << std::endl;
        const LatticeIMat3& Nc = m_supercell;
        long fi=0,fj=0,fk=0,fl=0;
        long max_index = match->m_max_index;
        if( match->m_has_directions )
        {
          const AtomCrystal X = atom_crystal_from_yaml( crystal->m_node );
          LatticeIVec3 d[2];
          for(int q=0;q<2;q++) if( ! X.dir_to_primitive( match->m_directions[q], match->m_directions_den, d[q] ) ) fatal_error() << "oriented_lattice: match direction "<<(q+1)<<" is not a lattice vector" << std::endl;
          if( ! lattice_plane_coords( Nc, d[0], fi, fj ) || ! lattice_plane_coords( Nc, d[1], fk, fl ) )
            fatal_error() << "oriented_lattice: match directions are not lattice vectors of the plane of the crystal (A1 = "<<ix.dir(Nc[0])<<", A2 = "<<ix.dir(Nc[1])<<")" << std::endl;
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
        if( ! mt.found ) fatal_error() << "oriented_lattice: match : no plane lattice vectors fit the domain vectors within 3 x max_strain : raise max_index or max_strain" << std::endl;
        const double emax = mt.max_strain();
        std::ostringstream o;
        o << "p = "<<ix.dir(lattice_plane_uvw(Nc,mt.i,mt.j))<<" -> B1 ("<<norm(B1)<<" ang), q = "<<ix.dir(lattice_plane_uvw(Nc,mt.k,mt.l))<<" -> B2 ("<<norm(B2)<<" ang)" << std::endl
          << "                   twist "<<mt.twist*180/M_PI<<" degree, principal strains "<<mt.strain1*100<<" % , "<<mt.strain2*100<<" %" << std::endl;
        const Vec3d a1 = column1(H), a2 = column2(H);
        o << "                   plane cell of the crystal in the box (in-plane shifts of origin modulo these) : "
          << mt.G[0][0]*a1.x + mt.G[0][1]*a1.y <<" "<< mt.G[1][0]*a1.x + mt.G[1][1]*a1.y <<" , "
          << mt.G[0][0]*a2.x + mt.G[0][1]*a2.y <<" "<< mt.G[1][0]*a2.x + mt.G[1][1]*a2.y <<" ang";
        match_report = o.str();
        if( emax > match->m_max_strain ) fatal_error() << "oriented_lattice: match : the best fit has a strain of "<<emax*100<<" % > max_strain "<<match->m_max_strain*100<<" % ("<<match_report<<")" << std::endl;
        G3 = Mat3d{ mt.G[0][0], mt.G[0][1], 0., mt.G[1][0], mt.G[1][1], 0., 0., 0., 1. };
      }
      Vec3d org = origin.has_value() ? *origin : box.m_origin;

      // layers and gap
      const bool use_layers = layers.has_value() || gap.has_value();
      long n_layers = layers.has_value() ? *layers : 0;
      double layer_lo = 0.0, layer_hi = 0.0;
      atom_crystal_z_extent( H, frac, layer_lo, layer_hi );
      const double layer_dz = H.m33;
      bool have_slab = false;
      double slab_top = 0.0, slab_next = 0.0;
      if( use_layers )
      {
        if( layers.has_value() && *layers < 1 ) fatal_error() << "oriented_lattice: layers must be at least 1" << std::endl;
        const Vec3d B3 = column3(box.m_B);
        const double hz = B3.z, z0 = box.m_origin.z;
        std::vector<double> zs; zs.reserve( existing.size() );
        for(const auto& f : existing) { double z = box.phys_of_frac(f).z - z0; if( box.m_periodic[2] ) z -= hz * std::floor( z / hz ); zs.push_back( z ); }
        if( ! zs.empty() )
        {
          std::sort( zs.begin(), zs.end() );
          double best = -1.0;
          for(size_t q=0;q+1<zs.size();q++) if( zs[q+1]-zs[q] > best ) { best = zs[q+1]-zs[q]; slab_top = zs[q]; slab_next = zs[q+1]; }
          const double wrap_gap = box.m_periodic[2] ? zs.front() + hz - zs.back() : hz - zs.back();
          if( wrap_gap > best ) { slab_top = zs.back(); slab_next = box.m_periodic[2] ? zs.front() + hz : hz; }
          slab_top += z0; slab_next += z0;
          have_slab = true;
        }
        if( gap.has_value() )
        {
          if( ! have_slab ) fatal_error() << "oriented_lattice: gap needs existing atoms" << std::endl;
          org.z = slab_top + *gap - layer_lo;
          if( ! layers.has_value() )
          {
            n_layers = long( std::floor( ( slab_next - *gap - ( org.z + layer_hi ) ) / layer_dz + 1.e-9 ) ) + 1;
            if( n_layers < 1 ) fatal_error() << "oriented_lattice: no whole layer fits in the empty space with two gaps of "<<*gap<<" ang" << std::endl;
          }
        }
        if( have_slab )
        {
          const double c_hi = org.z + layer_hi + (n_layers-1)*layer_dz;
          if( c_hi > slab_next )
            fatal_error() << "oriented_lattice: "<<n_layers<<" layer(s) reach z = "<<c_hi<<" ang, past the next existing atoms at z = "<<slab_next<<" ang : use fewer layers, or raise the extension of the first crystal by "
                          <<( c_hi - slab_next + ( gap.has_value() ? *gap : 0.0 ) )*norm(B3)/B3.z<<" ang" << std::endl;
        }
      }

      const Mat3d Hm = G3 * H;
      const Mat3d inv_H = inverse(Hm);
      bool comm_axis[3] = {true,true,true};
      {
        int ax = 0;
        for(const Vec3d& v : { column1(box.m_B) , column2(box.m_B) , column3(box.m_B) })
        {
          const Vec3d n = inv_H * v;
          if( std::fabs(n.x-std::round(n.x)) > 1.e-3 || std::fabs(n.y-std::round(n.y)) > 1.e-3 || std::fabs(n.z-std::round(n.z)) > 1.e-3 ) comm_axis[ax] = false;
          ++ax;
        }
      }
      // translations that cover the region of this process (or the whole domain)
      Vec3d fmin = {0,0,0}, fmax = {1,1,1};
      if( ! whole ) atom_crystal_local_frac( *grid, box, fmin, fmax );
      long lo[3] = {0,0,0}, hi[3] = {0,0,0};
      bool first = true;
      auto cover = [&](const Vec3d& p)
      {
        const Vec3d q = inv_H * ( p - org );
        const double qq[3] = { q.x, q.y, q.z };
        for(int k=0;k<3;k++)
        {
          const long a = long(std::floor(qq[k]))-1, b = long(std::ceil(qq[k]))+1;
          lo[k] = first ? a : std::min(lo[k],a); hi[k] = first ? b : std::max(hi[k],b);
        }
        first = false;
      };
      const double fx[2] = { fmin.x, fmax.x }, fy[2] = { fmin.y, fmax.y }, fz[2] = { fmin.z, fmax.z };
      if( ! use_layers )
      {
        for(int cx=0;cx<2;cx++) for(int cy=0;cy<2;cy++) for(int cz=0;cz<2;cz++) cover( box.phys_of_frac( Vec3d{ fx[cx], fy[cy], fz[cz] } ) );
      }
      else
      {
        const double zlo = org.z + layer_lo - 1.0, zhi = org.z + layer_hi + (n_layers-1)*layer_dz + 1.0;
        const Vec3d B3 = column3(box.m_B);
        for(int cx=0;cx<2;cx++) for(int cy=0;cy<2;cy++) for(int cz=0;cz<2;cz++)
        {
          const Vec3d pxy = box.phys_of_frac( Vec3d{ fx[cx], fy[cy], 0.0 } );
          const double z = cz ? zhi : zlo;
          cover( pxy + B3 * ( ( z - pxy.z ) / B3.z ) );
        }
        lo[2] = 0; hi[2] = n_layers-1;
      }

      // accepted : the lattice site (t, a) is created (deterministic : the same on every process)
      const Vec3d hgt = box.heights();
      // sites on a domain face : the same side on every process (f = -1e-17 and its image 1.0 would both be rejected)
      auto snap = [](Vec3d& f)
      {
        for(double* x : { &f.x, &f.y, &f.z } ) { const double r = std::round(*x); if( std::fabs(*x-r) < 1.e-9 ) *x = r; }
      };
      auto site = [&](long i, long j, long k, size_t a, Vec3d& p, Vec3d& cf) -> bool
      {
        p = Hm * ( frac[a] + Vec3d{ double(i), double(j), double(k) } ) + org;
        cf = box.frac_of_phys( p ); snap( cf );
        if( cf.x < 0.0 || cf.x >= 1.0 || cf.y < 0.0 || cf.y >= 1.0 ) return false;
        if( ! use_layers && ( cf.z < 0.0 || cf.z >= 1.0 ) ) return false;
        if( use_layers ) { if( ! box.m_periodic[2] && ( cf.z < 0.0 || cf.z >= 1.0 ) ) return false; cf.z -= std::floor( cf.z ); if( cf.z >= 1.0 ) cf.z = 0.0; }
        if( ! lattice_in_region( reg , box.phys_of_frac(cf) ) ) return false;
        if( dmin > 0.0 && overlap.overlaps( cf ) ) return false;
        return true;
      };
      // through a boundary that is not a lattice vector of the crystal : the atom at the upper face gives way
      auto conflict = [&](const Vec3d& cf) -> bool
      {
        if( dmin <= 0.0 ) return false;
        const double c3[3] = { cf.x, cf.y, cf.z };
        const double h3[3] = { hgt.x, hgt.y, hgt.z };
        for(int ax=0;ax<3;ax++)
        {
          if( comm_axis[ax] || ! box.m_periodic[ax] || ( use_layers && ax == 2 ) ) continue;
          if( c3[ax] < 1.0 - dmin / h3[ax] ) continue;
          Vec3d img = cf; if( ax==0 ) img.x -= 1.0; else if( ax==1 ) img.y -= 1.0; else img.z -= 1.0;
          const Vec3d q = box.phys_of_frac( img );
          const Vec3d s = inv_H * ( q - org );
          const long si = long(std::floor(s.x)), sj = long(std::floor(s.y)), sk = long(std::floor(s.z));
          for(long i=si-1;i<=si+1;i++) for(long j=sj-1;j<=sj+1;j++) for(long k=sk-1;k<=sk+1;k++)
          {
            for(size_t b=0;b<frac.size();b++)
            {
              Vec3d pb, cb;
              const Vec3d x = Hm * ( frac[b] + Vec3d{ double(i), double(j), double(k) } ) + org;
              if( norm( x - q ) >= dmin ) continue;
              if( site( i, j, k, b, pb, cb ) ) return true;
            }
          }
        }
        return false;
      };

      unsigned long long n_sites = 0, n_overlap = 0, n_conflict = 0, counter = 0;
      for(long i=lo[0];i<=hi[0];i++) for(long j=lo[1];j<=hi[1];j++) for(long k=lo[2];k<=hi[2];k++)
      {
        for(size_t a=0;a<frac.size();a++)
        {
          Vec3d p, cf;
          p = Hm * ( frac[a] + Vec3d{ double(i), double(j), double(k) } ) + org;
          cf = box.frac_of_phys( p ); snap( cf );
          if( use_layers ) { cf.z -= std::floor(cf.z); }
          // only the sites of this process are counted
          const bool mine_region = whole || ( cf.x >= fmin.x && cf.x < fmax.x && cf.y >= fmin.y && cf.y < fmax.y && cf.z >= fmin.z && cf.z < fmax.z );
          if( ! mine_region ) continue;
          if( ! site( i, j, k, a, p, cf ) )
          {
            if( dmin > 0.0 && cf.x >= 0.0 && cf.x < 1.0 && cf.y >= 0.0 && cf.y < 1.0 && cf.z >= 0.0 && cf.z < 1.0 && overlap.overlaps( cf ) ) ++n_overlap;
            continue;
          }
          if( whole && ( (counter++) % np ) != uint64_t(rank) ) continue;
          ++ n_sites;
          if( conflict( cf ) ) { ++ n_conflict; continue; }
          atom_crystal_push( *grid, box, cf, tid[a], MARK );
        }
      }
      const auto counts = atom_crystal_assign_ids( *mpi, *grid, MARK, 1, uint64_t( max_id + 1 ) );
      unsigned long long red[3] = { n_sites, n_overlap, n_conflict };
      MPI_Allreduce( MPI_IN_PLACE, red, 3, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );

      lout << "Append           = "<<counts[0]<<" atoms after "<<( max_id + 1 )<<" existing atoms : ids from "<<( max_id + 1 ) << std::endl;
      if( dmin > 0.0 ) lout << "Overlaps         = "<<red[1]<<" atom(s) closer than "<<dmin<<" ang to an existing atom, "<<red[2]<<" new atom(s) through a boundary, not created" << std::endl;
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
          if( std::fabs(g2-g1) > 1.e-3 ) lout << "                   equal gaps : change the extension of the first crystal by "<<(g1-g2)*norm(B3)/B3.z<<" ang" << std::endl;
        }
      }
      if( ! comm_axis[0] || ! comm_axis[1] || ! comm_axis[2] )
      {
        std::string axes;
        for(int k=0;k<3;k++) if( ! comm_axis[k] ) axes += std::string( axes.empty() ? "" : ", " ) + "B" + std::to_string(k+1);
        lout << "oriented_lattice: "<< ( comm_axis[0] && comm_axis[1] ? "" : "WARNING, " ) <<"the domain vector(s) "<<axes<<" are not lattice vectors of the crystal : it is not periodic across these domain boundaries"
             << ( comm_axis[0] && comm_axis[1] ? " (normal to the interface : expected)" : " (use match)" ) << std::endl;
      }
    }
  };

  template<class GridT> using OrientedLatticeTmpl = OrientedLattice<GridT>;

  ONIKA_AUTORUN_INIT(oriented_lattice)
  {
    OperatorNodeFactory::instance()->register_factory( "oriented_lattice", make_grid_variant_operator< OrientedLatticeTmpl > );
  }
}

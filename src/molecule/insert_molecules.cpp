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
#include <exanb/grid_cell_particles/particle_region.h>
#include <onika/math/basic_types_stream.h>
#include <onika/math/basic_types_operators.h>
#include <onika/math/basic_types_yaml.h>
#include <onika/math/basic_types_accessors.h>
#include <onika/physics/units.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/molecule/molecule_species.h>
#include <exaStamp/molecule/molecule_builder.h>

#include <vector>
#include <string>
#include <numeric>
#include <algorithm>
#include <mpi.h>

namespace exaStamp
{
  // mass density : a plain number is in g/cm^3, otherwise the value carries its unit (e.g. 830 kg/m^3)
  struct InsertMoleculesDensity { double m_value = 0.0; };
}

namespace YAML
{
  template<> struct convert< exaStamp::InsertMoleculesDensity >
  {
    static inline bool decode(const Node& node, exaStamp::InsertMoleculesDensity& d)
    {
      double v = 0.0;
      if( YAML::convert<double>::decode(node,v) )
      {
        const double g = onika::physics::make_quantity( 1.0 , "g" ).convert();
        const double cm = onika::physics::make_quantity( 0.01 , "m" ).convert();
        d.m_value = v * g / ( cm*cm*cm );
        return true;
      }
      d.m_value = node.as<onika::physics::Quantity>().convert();
      return true;
    }
  };
}

namespace exaStamp
{
  using namespace exanb;

  template<typename GridT>
  class InsertMolecules : public OperatorNode
  {
    using DoubleVector = std::vector<double>;

    ADD_SLOT( MPI_Comm              , mpi              , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( Domain                , domain           , INPUT , REQUIRED );
    ADD_SLOT( GridT                 , grid             , INPUT_OUTPUT );
    ADD_SLOT( ParticleSpecies       , species          , INPUT , REQUIRED , DocString{"Declared species"} );
    ADD_SLOT( MoleculeSpeciesVector , molecules        , INPUT_OUTPUT , MoleculeSpeciesVector{} , DocString{"Molecule descriptions"} );

    ADD_SLOT( LatticeMoleculeTemplateInputs , templates , INPUT , REQUIRED , DocString{"Molecule templates, as in lattice_molecule (cartesian coordinates)"} );
    ADD_SLOT( DoubleVector          , fractions        , INPUT , OPTIONAL , DocString{"Number fraction of each template (default : equal)"} );
    ADD_SLOT( long                  , count            , INPUT , OPTIONAL , DocString{"Number of molecules to insert"} );
    ADD_SLOT( InsertMoleculesDensity , density         , INPUT , OPTIONAL , DocString{"Mass density of the inserted molecules over the region (the domain without region) : a plain number is in g/cm^3, or a value with its unit (830 kg/m^3). Instead of count"} );
    ADD_SLOT( double                , min_distance     , INPUT , 2.0 , DocString{"Smallest distance (ang) between an inserted atom and any other atom (existing or inserted)"} );
    ADD_SLOT( long                  , max_attempts     , INPUT , 1000 , DocString{"Random trials per molecule before it is given up"} );
    ADD_SLOT( long                  , seed             , INPUT , 0 , DocString{"Random seed : the same seed gives the same system on any number of processes"} );
    ADD_SLOT( std::string           , rotation         , INPUT , std::string("random") , DocString{"random (uniform random orientation of each molecule) or none (orientation of the template)"} );
    ADD_SLOT( ParticleRegions       , particle_regions , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG     , region           , INPUT , OPTIONAL , DocString{"Molecule centres are drawn in this region (or boolean expression of regions)"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Inserts molecules at random positions and orientations in the domain (or in a region), for amorphous phases : liquids,
melts, monomers around a crystal. The domain and the existing particles are kept (a domain operator, read_fatomes_mol
with force_field_only, or a builder such as lattice_molecule must come first); new molecules get the next atom ids and
molecule ids, molecule types are added by name. Templates are those of lattice_molecule (inline atoms, .mol, .mol2,
FAtomes molecule), with cartesian coordinates. Each molecule is drawn by random sequential insertion : a centre
uniform in the domain, kept if it is in the region, a random rotation about the centroid, and the molecule is accepted
if none of its atoms is closer than min_distance to another atom (periodic images included). After max_attempts
failures the molecule is given up; the number inserted and the density reached are printed. A random insertion
reaches about 60 % of a liquid density (jamming) : compress afterwards (NPT) to the target density.
The generator is portable (splitmix64) : the system depends on the seed only, not on the platform nor on the number of
processes. Every process holds the positions of all the atoms during the insertion.

Usage example :
  setup_system:
    - domain: { cell_size: 8 ang, periodic: [true,true,true], bounds: [ [0,0,0], [40,40,40] ] }
    - read_fatomes_mol: { filename: FAtomes_pb, stampinput: DONNEES_pb, force_field_only: true }
    - insert_molecules:
        templates: [ { name: PB, file: FAtomes_pb } ]
        density: 0.5
        min_distance: 2.0 ang
        seed: 1
)EOF";
    }

    inline void execute() override final
    {
      lout << "======== insert_molecules ========" << std::endl;
      const char* op = "insert_molecules";

      // templates, cartesian
      std::vector<LatticeMoleculeResolved> tpls;
      const Mat3d id = onika::math::make_identity_matrix();
      for(const auto& in : *templates)
      {
        if( in.m_node["coordinates"] && in.m_node["coordinates"].as<std::string>() != "cartesian" ) fatal_error() << op << ": templates need cartesian coordinates" << std::endl;
        tpls.push_back( resolve_molecule_template( in.m_node , id , *species , op ) );
      }
      if( tpls.empty() ) fatal_error() << op << ": no template" << std::endl;
      // positions relative to the centroid
      std::vector<double> tpl_mass( tpls.size() , 0.0 );
      for(size_t t=0;t<tpls.size();t++)
      {
        Vec3d c = {0.,0.,0.};
        for(const auto& r : tpls[t].m_frac) c = c + r;
        c = c / double( tpls[t].m_frac.size() );
        for(auto& r : tpls[t].m_frac) r = r - c;
        for(int ty : tpls[t].m_type) tpl_mass[t] += species->at(ty).m_mass;
      }
      std::vector<double> frac( tpls.size() , 1.0 / tpls.size() );
      if( fractions.has_value() )
      {
        if( fractions->size() != tpls.size() ) fatal_error() << op << ": fractions needs one value per template ("<<tpls.size()<<")" << std::endl;
        const double s = std::accumulate( fractions->begin(), fractions->end(), 0.0 );
        if( s <= 0.0 ) fatal_error() << op << ": fractions must be positive" << std::endl;
        for(size_t t=0;t<tpls.size();t++) frac[t] = fractions->at(t) / s;
      }
      const std::string rot = *rotation;
      if( rot != "random" && rot != "none" ) fatal_error() << op << ": rotation must be random or none" << std::endl;

      // domain and grid
      if( domain->grid_dimension().i <= 0 || domain->grid_dimension().j <= 0 || domain->grid_dimension().k <= 0 ) fatal_error() << op << ": the domain is not defined (domain operator or a previous builder first)" << std::endl;
      if( grid->number_of_cells() == 0 )
      {
        grid->set_offset( IJK{0,0,0} );
        grid->set_origin( domain->bounds().bmin );
        grid->set_cell_size( domain->cell_size() );
        grid->set_dimension( domain->grid_dimension() );
        grid->rebuild_particle_offsets();
      }
      LatticeBox box; box.init( *domain );

      ParticleRegionCSGShallowCopy reg_copy;
      const ParticleRegionCSGShallowCopy* reg = nullptr;
      if( region.has_value() )
      {
        if( ! particle_regions.has_value() ) fatal_error() << op << ": region is given, but particle_regions has no value" << std::endl;
        if( region->m_nb_operands == 0 ) region->build_from_expression_string( particle_regions->data() , particle_regions->size() );
        reg_copy = *region;
        reg = &reg_copy;
      }

      MoleculeBuilderRng rng( uint64_t(*seed) ^ 0x5DEECE66Dull );

      // volume of the region : Monte Carlo estimate (same samples on every process)
      double volume = box.volume();
      if( reg != nullptr )
      {
        MoleculeBuilderRng vr( uint64_t(*seed) + 12345 );
        const long ns = 200000;
        long in = 0;
        for(long i=0;i<ns;i++)
        {
          const Vec3d f = { vr.uniform() , vr.uniform() , vr.uniform() };
          if( lattice_in_region( reg , box.phys_of_frac(f) ) ) ++in;
        }
        volume *= double(in) / ns;
        if( in == 0 ) fatal_error() << op << ": the region is empty" << std::endl;
      }

      // number of molecules of each template
      double mean_mass = 0.0;
      for(size_t t=0;t<tpls.size();t++) mean_mass += frac[t] * tpl_mass[t];
      long n_target = 0;
      if( count.has_value() == density.has_value() ) fatal_error() << op << ": give count or density" << std::endl;
      if( count.has_value() ) n_target = *count;
      else n_target = std::lround( density->m_value * volume / mean_mass );
      if( n_target < 0 ) fatal_error() << op << ": negative count" << std::endl;
      std::vector<int> order;
      {
        std::vector<long> nt( tpls.size() , 0 );
        long assigned = 0;
        for(size_t t=0;t<tpls.size();t++) { nt[t] = std::lround( frac[t] * n_target ); assigned += nt[t]; }
        nt.back() += n_target - assigned;
        for(size_t t=0;t<tpls.size();t++) for(long i=0;i<nt[t];i++) order.push_back( t );
        for(size_t i=order.size(); i>1; i--) std::swap( order[i-1] , order[ rng.below(i) ] ); // Fisher-Yates
      }

      // existing atoms
      std::vector<Vec3d> existing;
      int64_t max_id = -1, max_idmol = -1;
      lattice_existing_atoms( *mpi, *domain, *grid, box, existing, max_id, max_idmol );
      const double dmin = *min_distance;
      LatticeOverlap overlap;
      overlap.init( box, dmin );
      for(const auto& f : existing) overlap.insert( f );

      // random sequential insertion
      struct Placed { int t; Vec3d c; Mat3d R; };
      std::vector<Placed> placed;
      std::vector<Vec3d> fa;
      long given_up = 0;
      uint64_t trials = 0;
      for(int t : order)
      {
        bool done = false;
        for(long a=0; a<*max_attempts && !done; a++)
        {
          ++ trials;
          const Vec3d cf = { rng.uniform() , rng.uniform() , rng.uniform() };
          const Mat3d R = ( rot == "random" ) ? molecule_builder_random_rotation( rng ) : id;
          const Vec3d cp = box.phys_of_frac( cf );
          if( ! lattice_in_region( reg , cp ) ) continue;
          fa.clear();
          bool ok = true;
          for(const auto& r : tpls[t].m_frac)
          {
            const Vec3d f = lattice_wrap( box, box.frac_of_phys( cp + R * r ) );
            if( f.x < 0.0 || f.x >= 1.0 || f.y < 0.0 || f.y >= 1.0 || f.z < 0.0 || f.z >= 1.0 || overlap.overlaps( f ) ) { ok = false; break; }
            fa.push_back( f );
          }
          if( ! ok ) continue;
          // atoms of the same molecule are not tested against each other : insert them after the test
          for(const auto& f : fa) overlap.insert( f );
          placed.push_back( Placed{ t , cp , R } );
          done = true;
        }
        if( ! done ) ++ given_up;
      }

      std::vector<int> mol_template( placed.size() );
      for(size_t q=0;q<placed.size();q++) mol_template[q] = placed[q].t;
      auto atom_frac = [&](uint64_t q, std::vector<Vec3d>& f)
      {
        const auto& p = placed[q];
        f.clear();
        for(const auto& r : tpls[p.t].m_frac) f.push_back( box.frac_of_phys( p.c + p.R * r ) );
      };
      const uint64_t first_id = uint64_t( max_id + 1 );
      const uint64_t first_idmol = std::max( uint64_t( max_idmol + 1 ) , uint64_t( molecules->m_molecule_type.size() ) );
      const uint64_t n_atoms = molecule_builder_add( *mpi, *domain, *grid, *molecules, tpls, mol_template, atom_frac, first_id, first_idmol, op );

      double mass = 0.0;
      for(const auto& p : placed) mass += tpl_mass[p.t];
      const double g = onika::physics::make_quantity( 1.0 , "g" ).convert();
      const double cm = onika::physics::make_quantity( 0.01 , "m" ).convert();
      const double to_gcc = cm*cm*cm / g;
      for(size_t t=0;t<tpls.size();t++)
      {
        long n = 0; for(const auto& p : placed) if( p.t == int(t) ) ++n;
        lout << "Template         = "<<tpls[t].m_name<<" : "<<tpls[t].m_type.size()<<" atoms, "<<n<<" inserted" << std::endl;
      }
      lout << "Target           = "<<n_target<<" molecules"<< ( density.has_value() ? " (density "+std::to_string(density->m_value*to_gcc)+" g/cm^3)" : std::string() ) << std::endl;
      lout << "Inserted         = "<<placed.size()<<" molecules, "<<n_atoms<<" atoms ("<<given_up<<" given up after "<<*max_attempts<<" trials, "<<trials<<" trials)" << std::endl;
      lout << "Volume           = "<<volume<<" ang^3"<< ( reg ? " (region, Monte Carlo)" : " (domain)" ) << std::endl;
      lout << "Density          = "<<mass/volume*to_gcc<<" g/cm^3 (inserted molecules)" << std::endl;
      lout << "Ids              = atoms from "<<first_id<<", molecules from "<<first_idmol<<", after "<<existing.size()<<" existing atoms" << std::endl;
      lout << "================================="<< std::endl;
      if( given_up > 0 ) lout << op << ": WARNING, "<<given_up<<" molecules could not be inserted (lower density or min_distance, or more max_attempts)" << std::endl;
#     ifndef NDEBUG
      bool particles_inside_cell = check_particles_inside_cell(*grid);
      assert( particles_inside_cell );
#     endif
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(insert_molecules)
  {
    OperatorNodeFactory::instance()->register_factory("insert_molecules", make_grid_variant_operator< InsertMolecules >);
  }

}

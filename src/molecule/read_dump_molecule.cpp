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

#include <onika/math/basic_types_yaml.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>
#include <onika/math/basic_types_stream.h>
#include <onika/log.h>
#include <exanb/core/domain.h>
#include <onika/file_utils.h>

#include <iostream>
#include <fstream>
#include <string>

#include <exanb/io/sim_dump_reader.h>
#include <exaStamp/io/atom_dump_filter.h>
#include <exaStamp/molecule/molecule_species.h>
#include <exaStamp/molecule/molecule_optional_header_io.h>
#include <exaStamp/molecule/iFFname.h>

namespace exaStamp
{
  using namespace exanb;

  template<class GridT>
  class ReadDumpMolecule : public OperatorNode
  {
    using BoolVector = std::vector<bool>;
    using StringVector = std::vector<std::string>;

    ADD_SLOT( MPI_Comm                         , mpi                      , INPUT );
    ADD_SLOT( std::string                      , filename                 , INPUT , DocString{"Molecule restart file"} );
    ADD_SLOT( Domain                           , domain                   , INPUT_OUTPUT );
    ADD_SLOT( GridT                            , grid                     , INPUT_OUTPUT );
    ADD_SLOT( ParticleSpecies                  , species                  , INPUT_OUTPUT, REQUIRED );
    ADD_SLOT( long                             , timestep                 , INPUT       , DocString{"Iteration number"} );
    ADD_SLOT( double                           , physical_time            , INPUT       , DocString{"Physical time"} );
    ADD_SLOT( RestartExtraState , restart_extra_state , OUTPUT , DocString{"integrator state (thermostat/barostat chains, ...) found in the file"} );

    ADD_SLOT( MoleculeSpeciesVector            , molecules                , INPUT_OUTPUT, MoleculeSpeciesVector{} , DocString{"Molecule descriptions"} );
    ADD_SLOT( BondsPotentialParameters         , potentials_for_bonds     , INPUT_OUTPUT, BondsPotentialParameters{} , DocString{"Bond potentials of the force field"} );
    ADD_SLOT( BendsPotentialParameters         , potentials_for_angles    , INPUT_OUTPUT, BendsPotentialParameters{} , DocString{"Bending angle potentials of the force field"} );
    ADD_SLOT( TorsionsPotentialParameters      , potentials_for_torsions  , INPUT_OUTPUT, TorsionsPotentialParameters{} , DocString{"Torsion potentials of the force field"} );
    ADD_SLOT( ImpropersPotentialParameters     , potentials_for_impropers , INPUT_OUTPUT, ImpropersPotentialParameters{} , DocString{"Improper torsion potentials of the force field"} );    
    ADD_SLOT( LJExp6RFMultiParms               , potentials_for_pairs     , INPUT_OUTPUT, LJExp6RFMultiParms{} , DocString{"Pair potentials (LJ or Exp6, plus reaction field) for each pair of species"} );
    ADD_SLOT( IntramolecularPairWeighting      , mol_pair_weights         , INPUT_OUTPUT, IntramolecularPairWeighting{} , DocString{"Intramolecular pair weights for each pair of species"} );

    ADD_SLOT( IntraFFtypes                     , ffnameVector             , OUTPUT , DocString{"Force field type names, indexed by force field type id"} );
    ADD_SLOT( bool                             , rf_self_pairs            , OUTPUT      , false , DocString{"Reaction field self pairs, from the file"} );
    ADD_SLOT( bool                             , long_range_correction    , OUTPUT      , false , DocString{"Long range correction, from the file"} );
    ADD_SLOT( double                           , bond_max_dist            , INPUT_OUTPUT, 0.0  , DocString{"molecule bond max distance, in physical space"} );
    ADD_SLOT( double                           , bond_max_stretch         , INPUT_OUTPUT, 1.0  , DocString{"fraction of bond_max_dist."} );
    
    ADD_SLOT( double                           , scale_cell_size          , INPUT       , OPTIONAL , DocString{"if set, change cell size stored in file by scaling it with given factor"} );
    ADD_SLOT( BoolVector                       , periodic                 , INPUT       , OPTIONAL , DocString{"if set, overrides domain's periodicity stored in file with this value"}  );
    ADD_SLOT( StringVector                     , mirror                   , INPUT       , OPTIONAL , DocString{"if set, overrides domain's boundary mirror flags in file with provided values"}  );
    ADD_SLOT( bool                             , expandable               , INPUT       , OPTIONAL , DocString{"if set, override domain expandability stored in file"} );
    ADD_SLOT( AABB                             , bounds                   , INPUT       , OPTIONAL , DocString{"if set, override domain's bounds, filtering out particles outside of overriden bounds"} );
    ADD_SLOT( bool                             , shrink_to_fit            , INPUT       , OPTIONAL , DocString{"if set to true and bounds was wpecified, try to reduce domain's grid size to the minimum size enclosing fixed bounds"} );
    ADD_SLOT( bool                             , polymer                  , INPUT       , false , DocString{"the file holds the polymerisation state of atoms (written with polymer: true)"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Reads a molecule restart file (binary dump written by write_dump_molecule) : atoms with their bonds and charges, molecule
types and the force field stored in its header. Species must be declared. The reaction field cutoff mode is not stored :
call reaction_field_cutoff_mode again after reading. Files written with polymer: true (polymerisation state of atoms)
must be read with polymer: true.
)EOF";
    }

    inline void execute () override final
    {
      if( *polymer ) read_molecule_dump( FieldSet< field::_rx,field::_ry,field::_rz, field::_vx,field::_vy,field::_vz, field::_charge, field::_virial, field::_id, field::_idmol, field::_cmol, field::_polystate, field::_type >{} );
      else           read_molecule_dump( FieldSet< field::_rx,field::_ry,field::_rz, field::_vx,field::_vy,field::_vz, field::_charge, field::_virial, field::_id, field::_idmol, field::_cmol, field::_type >{} );
    }

    template<class DumpFieldSet>
    inline void read_molecule_dump( DumpFieldSet )
      {
      using MolIOExt = MoleculeOptionalHeaderIO<decltype(ldbg)>;
      std::string file_name = onika::data_file_path( *filename );

      bool reader_rf_self_pairs = true;
      bool reader_long_range_correction = true;      
      double reader_bond_max_dist = 0.0;
      double reader_bond_max_stretch = 0.0;
      MolIOExt molecule_io = {
        *ffnameVector,
        reader_rf_self_pairs,
        reader_long_range_correction,
        reader_bond_max_dist ,
        reader_bond_max_stretch ,
        molecules.get_pointer() ,
        ldbg,
        potentials_for_bonds.get_pointer() ,
        potentials_for_angles.get_pointer() ,
        potentials_for_torsions.get_pointer() ,
        potentials_for_impropers.get_pointer() ,
        potentials_for_pairs.get_pointer() ,
        mol_pair_weights.get_pointer() };

      AtomDumpFilter<GridT,DumpFieldSet,decltype(ldbg),MolIOExt> dump_filter = { *species, ldbg , molecule_io };
      if( molecules.has_value() ) dump_filter.optional_header_io.m_molecules = molecules.get_pointer();
      dump_filter.restart_state_in = restart_extra_state.get_pointer();
      
      if( scale_cell_size.has_value() )
      {
        dump_filter.scale_cell_size = *scale_cell_size;
        ldbg << "force cell size scaling to "<<dump_filter.scale_cell_size<<std::endl;
      }
      if( periodic.has_value() )
      {
        dump_filter.override_periodicity = true;
        if( periodic->size() >= 1 ) dump_filter.periodic_x = periodic->at(0);
        if( periodic->size() >= 2 ) dump_filter.periodic_y = periodic->at(1);
        if( periodic->size() >= 3 ) dump_filter.periodic_z = periodic->at(2);
        ldbg << "force periodicity to ("<<std::boolalpha<<dump_filter.periodic_x<<","<<dump_filter.periodic_y<<","<<dump_filter.periodic_z<<")" <<std::endl;
      }
      if( expandable.has_value() )
      {
        ldbg << "force expandability to "<<std::boolalpha<< *expandable << std::endl;
        dump_filter.override_expandable = true;
        dump_filter.expandable = *expandable;
      }
      if( bounds.has_value() )
      {
        ldbg << "force domain bounds to "<< *bounds << std::endl;
        dump_filter.override_domain_bounds = true;
        dump_filter.domain_bounds = *bounds;
        if( shrink_to_fit.has_value() )
        {
          dump_filter.shrink_to_fit = *shrink_to_fit;
        }
      }
      if( mirror.has_value() )
      {
        dump_filter.override_mirroring = true;
        for(auto m : *mirror)
        {
          if( onika::str_tolower(m) == "x-" ) { dump_filter.mirror_x_min=true; }
          if( onika::str_tolower(m) == "x+" ) { dump_filter.mirror_x_max=true; }
          if( onika::str_tolower(m) == "x" )  { dump_filter.mirror_x_min=true; dump_filter.mirror_x_max=true; }
          if( onika::str_tolower(m) == "y-" ) { dump_filter.mirror_y_min=true; }
          if( onika::str_tolower(m) == "y+" ) { dump_filter.mirror_y_max=true; }
          if( onika::str_tolower(m) == "y" )  { dump_filter.mirror_y_min=true; dump_filter.mirror_y_max=true; }
          if( onika::str_tolower(m) == "z-" ) { dump_filter.mirror_z_min=true; }
          if( onika::str_tolower(m) == "z+" ) { dump_filter.mirror_z_max=true; }
          if( onika::str_tolower(m) == "z" )  { dump_filter.mirror_z_min=true; dump_filter.mirror_z_max=true; }
        }
      }

      exanb::read_dump( *mpi, ldbg, *grid, *domain, *physical_time, *timestep, file_name, DumpFieldSet{} , dump_filter );
      
      ldbg << "--- Molecule compute parameters ---" << std::endl;
      molecule_io.print( ldbg , *species );

      MPI_Allreduce( MPI_IN_PLACE, &reader_rf_self_pairs , 1 , MPI_C_BOOL , MPI_LOR , *mpi );
      MPI_Allreduce( MPI_IN_PLACE, &reader_long_range_correction , 1 , MPI_C_BOOL , MPI_LOR , *mpi );
      MPI_Allreduce( MPI_IN_PLACE, &reader_bond_max_dist , 1 , MPI_DOUBLE , MPI_MAX , *mpi );
      MPI_Allreduce( MPI_IN_PLACE, &reader_bond_max_stretch , 1 , MPI_DOUBLE , MPI_MAX , *mpi );

      *rf_self_pairs = reader_rf_self_pairs;
      *long_range_correction = reader_long_range_correction;
      
      *bond_max_dist = std::max( *bond_max_dist , reader_bond_max_dist );
      *bond_max_stretch = std::max( *bond_max_stretch , reader_bond_max_stretch );
      ldbg << "bond max dist = "<< *bond_max_dist << " , bond_max_stretch = " << *bond_max_stretch << std::endl;
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(read_dump_molecule)
  {
    OperatorNodeFactory::instance()->register_factory( "read_dump_molecule" , make_grid_variant_operator<ReadDumpMolecule> );
  }

}


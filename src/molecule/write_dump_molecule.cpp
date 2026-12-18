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

#include <iostream>
#include <fstream>
#include <string>

#include <exanb/io/sim_dump_writer.h>
#include <exaStamp/io/atom_dump_filter.h>
#include <exaStamp/molecule/molecule_species.h>
#include <exaStamp/molecule/molecule_optional_header_io.h>
#include <exaStamp/molecule/iFFname.h>

namespace exaStamp
{
  using namespace exanb;

  template<
    class GridT,
    class = AssertGridHasFields< GridT, field::_rx,field::_ry,field::_rz, field::_vx,field::_vy,field::_vz, field::_charge, field::_virial, field::_id, field::_idmol, field::_cmol, field::_type >
    >
  class WriteDumpMolecule : public OperatorNode
  {
    ADD_SLOT( MPI_Comm    , mpi             , INPUT );
    ADD_SLOT( GridT       , grid     , INPUT , REQUIRED );
    ADD_SLOT( Domain      , domain   , INPUT , REQUIRED );
    ADD_SLOT( std::string , filename , INPUT , "molecule.dump" , DocString{"Molecule restart file"} );
    ADD_SLOT( long        , timestep      , INPUT , DocString{"Iteration number"} );
    ADD_SLOT( double      , physical_time , INPUT , DocString{"Physical time"} );
    ADD_SLOT( long        , compression_level , INPUT , 6 , DocString{"Zlib compression level"} );
    ADD_SLOT( long        , max_part_size , INPUT , -1 , DocString{"Maximum file partition size. set -1 for system default value"} );

    ADD_SLOT( ParticleSpecies                  , species                  , INPUT, REQUIRED );
    ADD_SLOT( MoleculeSpeciesVector            , molecules                , INPUT, OPTIONAL , DocString{"Molecule descriptions"} );
    ADD_SLOT( BondsPotentialParameters         , potentials_for_bonds     , INPUT, OPTIONAL , DocString{"Bond potentials of the force field"} );
    ADD_SLOT( BendsPotentialParameters         , potentials_for_angles    , INPUT, OPTIONAL , DocString{"Bending angle potentials of the force field"} );
    ADD_SLOT( TorsionsPotentialParameters      , potentials_for_torsions  , INPUT, OPTIONAL , DocString{"Torsion potentials of the force field"} );
    ADD_SLOT( ImpropersPotentialParameters     , potentials_for_impropers , INPUT, OPTIONAL , DocString{"Improper torsion potentials of the force field"} );    
    ADD_SLOT( LJExp6RFMultiParms               , potentials_for_pairs     , INPUT, OPTIONAL , DocString{"Pair potentials (LJ or Exp6, plus reaction field) for each pair of species"} );
    ADD_SLOT( IntramolecularPairWeighting      , mol_pair_weights         , INPUT, OPTIONAL , DocString{"Intramolecular pair weights for each pair of species"} );

    ADD_SLOT( IntraFFtypes                     , ffnameVector             , INPUT, REQUIRED , DocString{"Force field type names, indexed by force field type id"} );
    ADD_SLOT( bool                             , rf_self_pairs            , INPUT, REQUIRED , DocString{"Reaction field self pairs, stored in the file"} );
    ADD_SLOT( bool                             , long_range_correction    , INPUT, REQUIRED , DocString{"Long range correction, stored in the file"} );
    
    ADD_SLOT(double , bond_max_dist     , INPUT , 0.0 , DocString{"molecule bond max distance, in physical space"} );
    ADD_SLOT(double , bond_max_stretch  , INPUT , 0.0 , DocString{"fraction of bond_max_dist."} );
    ADD_SLOT(bool   , polymer           , INPUT , false , DocString{"also write the polymerisation state of atoms (read back with polymer: true)"} );
    ADD_SLOT( RestartExtraState , restart_extra_state , INPUT , OPTIONAL , DocString{"integrator state (thermostat/barostat chains, ...) to store, entries saved at this timestep only"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Writes a molecule restart file (binary dump) : atoms with their bonds and charges, molecule types and the force field in
its header. Read it back with read_dump_molecule. With polymer: true, the polymerisation state of atoms is also written.
)EOF";
    }

    inline void execute () override final
    {
      if( *polymer ) write_molecule_dump( FieldSet< field::_rx,field::_ry,field::_rz, field::_vx,field::_vy,field::_vz, field::_charge, field::_virial, field::_id, field::_idmol, field::_cmol, field::_polystate, field::_type >{} );
      else           write_molecule_dump( FieldSet< field::_rx,field::_ry,field::_rz, field::_vx,field::_vy,field::_vz, field::_charge, field::_virial, field::_id, field::_idmol, field::_cmol, field::_type >{} );
    }

    template<class DumpFieldSet>
    inline void write_molecule_dump( DumpFieldSet )
    {
      using MolIOExt = MoleculeOptionalHeaderIO<decltype(ldbg)>;
      size_t mps = MpiIO::DEFAULT_MAX_FILE_SIZE;
      if( *max_part_size > 0 ) mps = *max_part_size;

      ldbg << "writing bond_max_stretch = "<< *bond_max_stretch << std::endl;

      MolIOExt molecule_io = {
        *ffnameVector,
        *rf_self_pairs,
        *long_range_correction,
        *bond_max_dist ,
        *bond_max_stretch ,
        molecules.get_pointer() ,
        ldbg,
        potentials_for_bonds.get_pointer() ,
        potentials_for_angles.get_pointer() ,
        potentials_for_torsions.get_pointer() ,
        potentials_for_impropers.get_pointer() ,
        potentials_for_pairs.get_pointer() ,
        mol_pair_weights.get_pointer() };

      ldbg << "--- Molecule compute parameters ---" << std::endl;
      molecule_io.print( ldbg , *species );

      AtomDumpFilter<GridT,DumpFieldSet,decltype(ldbg),MolIOExt> dump_filter = { *species, ldbg , molecule_io };
      
      if( molecules.has_value() ) dump_filter.optional_header_io.m_molecules = molecules.get_pointer();
      dump_filter.restart_state_out = restart_extra_state.get_pointer();
      dump_filter.restart_state_timestep = *timestep;

      exanb::write_dump( *mpi, ldbg, *grid, *domain, *physical_time, *timestep, *filename, *compression_level, DumpFieldSet{} , dump_filter , mps );
    }
  };

  template<class GridT> using WriteDumpMoleculeTmpl = WriteDumpMolecule<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(write_dump_molecule)
  {
    OperatorNodeFactory::instance()->register_factory( "write_dump_molecule" , make_grid_variant_operator<WriteDumpMoleculeTmpl> );
  }

}


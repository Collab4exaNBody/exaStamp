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
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>
#include <exanb/core/particle_id_codec.h>
#include <onika/log.h>

#include <exaStamp/molecule/mol_connectivity.h>
#include <exaStamp/molecule/molecule_compute_param.h>
#include <exaStamp/molecule/polymer_links.h>
#include <exaStamp/molecule/polymer_state.h>

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_polystate > >
  class PolymerTermMask : public OperatorNode
  {
    ADD_SLOT( GridT                , grid                 , INPUT , REQUIRED );
    ADD_SLOT( PolymerisationState  , polymerisation_state , INPUT , OPTIONAL );
    ADD_SLOT( ChemicalAngles       , chemical_angles      , INPUT , OPTIONAL , DocString{"Bending angles (atom locations)"} );
    ADD_SLOT( ChemicalTorsions     , chemical_torsions    , INPUT , OPTIONAL , DocString{"Torsions (atom locations)"} );
    ADD_SLOT( ChemicalImpropers    , chemical_impropers   , INPUT , OPTIONAL , DocString{"Improper torsions (atom locations)"} );
    ADD_SLOT( IntramolecularParameterIndexLists , intramolecular_parameters , INPUT_OUTPUT , REQUIRED , DocString{"Intramolecular functional parameter index lists"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Polymerisation phases 0 to 2 : the angle, torsion and improper terms containing a bond created at the current
polymerisation step (seed ANCIENNEGRAINE bonded to acceptor ANCIENALIBRE) are switched off (no parameters), as in
Stamp4. Run after mol_optimize_connectivity : the terms are switched on again when the connectivity is rebuilt in
phase 3.
)EOF";
    }

    inline void execute () override final
    {
      if( ! polymerisation_state.has_value() ) return;
      const int phase = polymerisation_state->m_phase;
      if( phase < 0 || phase > 2 ) return;
      auto cells = grid->cells();
      auto reactivity = [cells]( uint64_t enc ) -> int
      {
        size_t c=0, p=0; decode_cell_particle( enc, c, p );
        return polymer_reactivity( cells[c][field::polystate][p] );
      };
      auto new_bond = [&]( uint64_t a , uint64_t b ) -> bool
      {
        const int ra = reactivity(a), rb = reactivity(b);
        return ( polymer_is_old_seed(ra) && polymer_is_old_free_acceptor(rb) ) || ( polymer_is_old_seed(rb) && polymer_is_old_free_acceptor(ra) );
      };
      size_t n_masked = 0;
      if( chemical_angles.has_value() )
      {
        auto& idx = intramolecular_parameters->m_angle_param_idx;
        for(size_t i=0;i<chemical_angles->size();i++)
        {
          const auto& t = (*chemical_angles)[i];
          if( new_bond(t[0],t[1]) || new_bond(t[1],t[2]) ) { idx[i] = -1; ++ n_masked; }
        }
      }
      if( chemical_torsions.has_value() )
      {
        auto& idx = intramolecular_parameters->m_torsion_param_idx;
        for(size_t i=0;i<chemical_torsions->size();i++)
        {
          const auto& t = (*chemical_torsions)[i];
          if( new_bond(t[0],t[1]) || new_bond(t[1],t[2]) || new_bond(t[2],t[3]) ) { idx[i] = -1; ++ n_masked; }
        }
      }
      if( chemical_impropers.has_value() )
      {
        auto& idx = intramolecular_parameters->m_improper_param_idx;
        for(size_t i=0;i<chemical_impropers->size();i++)
        {
          const auto& t = (*chemical_impropers)[i];
          if( new_bond(t[0],t[1]) || new_bond(t[0],t[2]) || new_bond(t[0],t[3]) ) { idx[i] = -1; ++ n_masked; }
        }
      }
      ldbg << "polymer_term_mask : "<<n_masked<<" terms switched off (phase "<<phase<<")" << std::endl;
    }
  };

  template<class GridT> using PolymerTermMaskTmpl = PolymerTermMask<GridT>;

  ONIKA_AUTORUN_INIT(polymer_term_mask)
  {
    OperatorNodeFactory::instance()->register_factory( "polymer_term_mask", make_grid_variant_operator< PolymerTermMaskTmpl > );
  }

}

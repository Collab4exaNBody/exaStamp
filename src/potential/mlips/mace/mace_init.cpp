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

#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/mlip_mace/mace_model.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>
#include <onika/file_utils.h>

#include <algorithm>
#include <memory>
#include <sstream>
#include <string>

#include "mace_params.h"
#include "mace_config.h"

namespace exaStamp
{
  using namespace exanb;

  namespace
  {
    // element symbols, index = atomic number
    static const char* kMaceElements[] = {
      "X",  "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar", "K",
      "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",
      "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr",
      "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au",
      "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es",
      "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og" };
    static constexpr int kMaceNElements = int( sizeof(kMaceElements) / sizeof(kMaceElements[0]) );
  }

  class MaceInit : public OperatorNode
  {
    ADD_SLOT( MaceParams      , parameters , INPUT        , REQUIRED , DocString{"file: TurboMACE .tmace model; head: head to use (multi-head models)"} );
    ADD_SLOT( double          , rcut_max   , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( ParticleSpecies , species    , INPUT        , REQUIRED );
    ADD_SLOT( MaceContext     , mace_ctx   , OUTPUT );

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(
Reads a MACE model in the TurboMACE format (.tmace, written by turbomace-export from a mace-torch checkpoint:
https://github.com/SMTG-Bham/TurboMACE) and raises rcut_max to the model cutoff. exaStamp species are matched to
the model elements by atomic number (species z), or by name (element symbol) when z is not set. Supported: MACE and
ScaleShiftMACE models with short-range ops (MACE-MP, MACE-OMAT, MACE-OFF, ZBL repulsion, agnesi / soft radial
transforms); not supported: polar, MACEField, MACELES models, charge / spin inputs, several heads in one file.
Place it in init_parameters, after species.

Usage example:

init_parameters:
  - species
  - mace_init:
      parameters: { file: "mace-mp-0-small.tmace" }
)EOF";
    }

    inline void execute() override final
    {
      const std::string file = onika::data_file_path( parameters->file );
      auto P = std::make_shared<mlip_mace::MaceProgram>();
      try { *P = mlip_mace::read_tmace( file, parameters->head ); }
      catch( const std::exception& e ) { fatal_error() << "mace_init: " << e.what() << std::endl; }

      const auto& sp = *species;
      const int nspecies = sp.size();
      MaceContext& ctx = *mace_ctx;
      ctx.type_map.assign( nspecies, -1 );
      std::ostringstream map;
      for(int s=0;s<nspecies;s++)
      {
        const std::string name( sp[s].m_name );
        int z = int( sp[s].m_z );
        if( z <= 0 ) for(int k=1;k<kMaceNElements;k++) if( name == kMaceElements[k] ) z = k;
        if( z <= 0 ) fatal_error() << "mace_init: species " << name << " has no atomic number (set its z, or name it by its element symbol)" << std::endl;
        const auto it = std::find( P->atomic_numbers.begin(), P->atomic_numbers.end(), z );
        if( it == P->atomic_numbers.end() ) fatal_error() << "mace_init: species " << name << " (Z = " << z << ") is not an element of the model " << file << std::endl;
        ctx.type_map[s] = int( it - P->atomic_numbers.begin() );
        map << ( s ? ", " : "" ) << name << " -> Z=" << z;
      }
      ctx.program = P;
      *rcut_max = std::max( *rcut_max , P->r_max );

      int nconv = 0;
      for(const auto& op : P->ops) if( op.kind == mlip_mace::MACE_CONV ) ++ nconv;
      size_t nweights = 0;
      for(const auto& op : P->ops)
      {
        nweights += op.table.size();
        for(const auto& w : op.pw) nweights += w.size();
        for(const auto& g : op.groups) for(const auto& L : g.layers) nweights += L.w.size();
        for(const auto& L : op.mlp) nweights += L.w.size();
        for(const auto& b : op.sym) nweights += b.w.size();
      }
      lout << "MACE: " << ( P->model_class.empty() ? std::string("model") : P->model_class ) << ( P->head.empty() ? std::string() : " head " + P->head )
           << ", " << P->n_el() << " elements (" << map.str() << "), r_max " << P->r_max << " ang, l_max " << P->sh_lmax << ", "
           << nconv << " interactions, " << P->ops.size() << " ops, " << nweights << " weights" << std::endl;
    }
  };

  ONIKA_AUTORUN_INIT(mace_init)
  {
    OperatorNodeFactory::instance()->register_factory( "mace_init", make_simple_operator<MaceInit> );
  }
}

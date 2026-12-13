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
#include <exaStamp/mlip_n2p2/n2p2_model.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>
#include <onika/file_utils.h>

#include <sstream>

#include "include/n2p2_params.h"
#include "include/n2p2_config.h"

namespace exaStamp
{
  using namespace exanb;

  class N2p2Init : public OperatorNode
  {
    ADD_SLOT( N2p2Params      , parameters , INPUT        , REQUIRED );
    ADD_SLOT( double          , rcut_max   , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( ParticleSpecies , species    , INPUT        , REQUIRED );
    ADD_SLOT( N2p2Context     , n2p2_ctx   , OUTPUT );

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(
Reads an n2p2 neural network potential (directory with input.nn, scaling.data and weights.ZZZ.data) and builds the
flat tables used by n2p2_force, and raises rcut_max to the largest symmetry function cutoff. exaStamp species are
matched to the n2p2 elements by name. cflength and cfenergy convert exaStamp units (Angstrom, eV) to the units of the
model (cflength and cfenergy of the n2p2 training): model length = cflength x Angstrom, model energy = cfenergy x eV (defaults 1).
Supported: short-range HDNNP (nnp_type 2), symmetry functions 2, 3, 9, 20, 21, 22.

Usage example (model trained in Bohr and Hartree):

init_parameters:
  - species
  - n2p2_init:
      parameters: { dir: "H2O_RPBE-D3", cflength: 1.8897261328, cfenergy: 0.0367493254 }

Optional parameter mem_gb (default 1): memory budget of the per-chunk buffers of n2p2_force.
)EOF";
    }

    inline void execute() override final
    {
      const std::string dir = onika::data_file_path( parameters->dir );
      if( !( parameters->cflength > 0.0 ) || !( parameters->cfenergy > 0.0 ) ) fatal_error() << "n2p2_init: cflength and cfenergy must be > 0" << std::endl;
      mlip_n2p2::N2p2Model M;
      auto T = std::make_shared<mlip_n2p2::N2p2Tables>();
      try { M = mlip_n2p2::read_n2p2( dir ); mlip_n2p2::build_n2p2_tables( M, parameters->cflength, parameters->cfenergy, *T ); }
      catch( const std::exception& e ) { fatal_error() << "n2p2_init: " << e.what() << std::endl; }
      n2p2_ctx->rcut = T->rcut / T->len;
      *rcut_max = std::max( *rcut_max , n2p2_ctx->rcut );

      const auto& sp = *species;
      const int nspecies = sp.size();
      n2p2_ctx->nspecies = nspecies;
      n2p2_ctx->type_map.assign( nspecies, -1 );
      std::ostringstream map;
      for(int i=0;i<nspecies;i++)
      {
        const std::string name( sp[i].m_name );
        for(int e=0;e<int(M.elements.size());e++) if( M.elements[e] == name ) n2p2_ctx->type_map[i] = e;
        if( n2p2_ctx->type_map[i] < 0 ) fatal_error() << "n2p2_init: species " << name << " is not an element of " << dir << "/input.nn" << std::endl;
        map << ( i ? ", " : "" ) << name << " -> " << n2p2_ctx->type_map[i];
      }
      n2p2_ctx->mem_gb = parameters->mem_gb;
      n2p2_ctx->tables = T;
      std::ostringstream sizes;
      for(int e=0;e<T->ne;e++)
      {
        const auto& n = M.net[e];
        sizes << ( e ? ", " : "" ) << M.elements[e] << " " << n.size[0];
        for(int l=1;l<=n.nl;l++) sizes << "-" << n.size[l];
      }
      lout << "n2p2: " << T->ne << " elements (" << map.str() << "), rcut " << n2p2_ctx->rcut << " ang, networks " << sizes.str() << std::endl;
    }
  };

  ONIKA_AUTORUN_INIT(n2p2_init)
  {
    OperatorNodeFactory::instance()->register_factory( "n2p2_init", make_simple_operator<N2p2Init> );
  }
}

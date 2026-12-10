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
#include <exaStamp/mlip_utils/ace/ace_model.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>
#include <onika/file_utils.h>

#include <algorithm>
#include <fstream>
#include <stdexcept>
#include <string>

#include "pace_params.h"

namespace exaStamp
{
  using namespace exanb;

  class PaceInit : public OperatorNode
  {
    ADD_SLOT( PaceParams      , parameters , INPUT        , REQUIRED , DocString{"coef: .yace or .ace model; algorithm, nspecies, chunksize, mem_gb, analytic: see documentation"} );
    ADD_SLOT( double          , rcut_max   , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( ParticleSpecies , species    , INPUT        , REQUIRED );
    ADD_SLOT( PaceContext     , pace_ctx   , OUTPUT );

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(

Atomic cluster expansion potential (ML-PACE C-tilde form) for pace_force, on the native ACE engine of exaStamp
(exaStamp/mlip_utils/ace, shared with ye3t): onika kernels, GPU if available, else OpenMP. No external library.

pace_init:
  parameters:
    coef: model.yace        # .yace (YAML) or .ace (text) file; B-basis .yaml files: convert with pace_yaml2yace
    algorithm: recursive    # accepted for compatibility (recursive / product evaluate the same expansion)
    nspecies: 2             # accepted for compatibility (species are mapped to the model elements by name)
    chunksize: 0            # central atoms per kernel chunk (0: from mem_gb)
    mem_gb: 1.0             # budget of the per-chunk buffers
    analytic: false         # radial functions evaluated directly instead of the cubic splines of the model (debug)

Supported models: ChebExpCos, ChebPow and SBessel radial bases, core repulsion with the 'density' (energy cutoff on
rho_core) or 'distance' (rcut_in, dcut_in) inner cutoff, FinnisSinclair / FinnisSinclairShiftedScaled embeddings with
any number of densities. Not supported: the ZBL inner cutoff.

)EOF";
    }

    inline void execute() override final
    {
      const std::string path = onika::data_file_path( parameters->pace_coef );
      if( ! std::ifstream( path ).good() ) fatal_error() << "pace_init: cannot open potential file '" << path << "'" << std::endl;
      std::shared_ptr<mlip_ace::AceTables> T;
      std::string summary;
      try
      {
        mlip_ace::AceBuildOptions opt;
        opt.analytic = parameters->analytic;
        T = mlip_ace::build_ace_tables( mlip_ace::read_ace_model( path ), opt, summary );
      }
      catch( const std::runtime_error& e ) { fatal_error() << "pace_init: " << e.what() << " (" << path << ")" << std::endl; }
      lout << "PACE: " << summary << std::endl;

      PaceContext& ctx = *pace_ctx;
      ctx = PaceContext{};
      const auto& sp = *species;
      ctx.species_type.assign( sp.size(), -1 );
      for(size_t s=0;s<sp.size();s++)
      {
        const auto it = std::find( T->elements.begin(), T->elements.end(), std::string( sp[s].m_name ) );
        if( it != T->elements.end() ) ctx.species_type[s] = it - T->elements.begin();
        else lout << "pace_init: warning: species " << sp[s].m_name << " is not an element of the model, its atoms are ignored" << std::endl;
      }
      ctx.tables = T;
      ctx.rcut = T->rcut;
      ctx.mem_gb = parameters->mem_gb;
      ctx.chunksize = parameters->chunksize;
      *rcut_max = std::max( *rcut_max , T->rcut );
    }
  };

  ONIKA_AUTORUN_INIT(pace_init)
  {
    OperatorNodeFactory::instance()->register_factory( "pace_init", make_simple_operator<PaceInit> );
  }

}

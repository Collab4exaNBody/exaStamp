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

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/config.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <exaStamp/particle_species/particle_specie.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <onika/log.h>
#include <fstream>
#include <onika/cpp_utils.h>
#include <onika/file_utils.h>


#include "include/mtp_params.h"
#include "include/mtp_config.h"
#include <exaStamp/mlip_mtp/mtp_model.h>

#include <sstream>

namespace exaStamp
{

  using namespace exanb;

  class MtpInit : public OperatorNode
  {
    ADD_SLOT( MtpParams        , parameters , INPUT        , REQUIRED );
    ADD_SLOT( double           , rcut_max   , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( ParticleSpecies  , species    , INPUT        , REQUIRED );
    ADD_SLOT( MtpContext       , mtp_ctx    , OUTPUT );

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(

Reads a moment tensor potential file (MLIP-2/3 text format, .mtp / .almtp, RBChebyshev radial basis) and builds the
flat tables used by mtp_force and compute_descriptor_mtp, and raises rcut_max to the MTP cutoff. The file has no
species names: exaStamp species are mapped to MTP species by position (order of the species block), and the numbers of
species must match.
Place it in init_parameters, after species.

Usage example:

init_parameters:
  - species
  - mtp_init:
      parameters: { mtp_file: "pot.almtp" }

Optional parameter mem_gb (default 1): memory budget of the per-chunk buffers of mtp_force (2 x alpha_moments_count
doubles per central atom).

)EOF";
    }

    inline void execute() override final
    {
      const std::string mtp_file = onika::data_file_path( parameters->mtp_file );
      mlip_mtp::MtpModel M;
      auto T = std::make_shared<mlip_mtp::MtpTables>();
      try { M = mlip_mtp::read_mtp( mtp_file ); mlip_mtp::build_mtp_tables( M, *T ); }
      catch( const std::exception& e ) { fatal_error() << "mtp_init: " << e.what() << std::endl; }

      *rcut_max = std::max( *rcut_max , T->rmax );

      // exaStamp species -> MTP species, by position (the file has no species names)
      const auto& sp = *species;
      const int nspecies = sp.size();
      if( nspecies != T->nsp )
      {
        fatal_error() << "mtp_init: " << nspecies << " species declared, " << T->nsp << " in the MTP file " << mtp_file << std::endl;
      }
      mtp_ctx->nspecies = nspecies;
      mtp_ctx->type_map.resize( nspecies );
      for(int i=0;i<nspecies;i++) mtp_ctx->type_map[i] = i;
      mtp_ctx->mem_gb = parameters->mem_gb;
      mtp_ctx->tables = T;

      std::ostringstream map;
      for(int i=0;i<nspecies;i++) map << ( i ? ", " : "" ) << sp[i].m_name << " -> " << i;
      lout << "MTP: " << T->nsp << " species (" << map.str() << ", by position), rcut " << T->rmax << ", " << T->nrf << " radial functions x "
           << T->nrb << " Chebyshev, " << T->nbasic << " basic moments (rank <= " << T->max_rank << "), " << T->nmom << " moments, "
           << T->nscal << " scalar" << std::endl;
    }

  };

  ONIKA_AUTORUN_INIT(mtp_init)
  {
    OperatorNodeFactory::instance()->register_factory("mtp_init", make_simple_operator<MtpInit>);
  }

}

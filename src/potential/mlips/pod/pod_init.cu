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
#include <exaStamp/mlip_pod/pod_model.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>
#include <onika/file_utils.h>

#include <sstream>

#include "pod_params.h"
#include "pod_config.h"

namespace exaStamp
{
  using namespace exanb;

  class PodInit : public OperatorNode
  {
    ADD_SLOT( PodParams       , parameters , INPUT        , REQUIRED );
    ADD_SLOT( double          , rcut_max   , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( ParticleSpecies , species    , INPUT        , REQUIRED );
    ADD_SLOT( PodContext      , pod_ctx    , OUTPUT );

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(
Reads a POD model (parameter file and coefficient file of the POD fitting code) and builds the flat tables used by
pod_force and compute_descriptor_pod, and raises rcut_max to the POD cutoff. exaStamp species are matched to POD
elements by name; species absent from the POD file are not allowed.
Place it in init_parameters, after species.

Usage example:

init_parameters:
  - species
  - pod_init:
      parameters: { pod_file: "Ta_param.pod", coeff_file: "Ta_coefficients.pod" }

Optional parameter mem_gb (default 1): memory budget of the per-chunk buffers of pod_force and compute_descriptor_pod.
)EOF";
    }

    inline void execute() override final
    {
      const std::string pod_file   = onika::data_file_path( parameters->pod_file );
      const std::string coeff_file = onika::data_file_path( parameters->coeff_file );
      mlip_pod::PodModel M;
      auto T = std::make_shared<mlip_pod::PodTables>();
      try
      {
        M = mlip_pod::read_pod_param( pod_file );
        mlip_pod::read_pod_coeff( coeff_file, M );
        mlip_pod::build_pod_tables( M, *T );
      }
      catch( const std::exception& e ) { fatal_error() << "pod_init: " << e.what() << std::endl; }
      for(const auto& k : M.unknown) lout << "pod_init: warning, keyword '" << k << "' of " << pod_file << " ignored" << std::endl;
      *rcut_max = std::max( *rcut_max , T->rcut );

      // exaStamp species -> POD element, by name
      const auto& sp = *species;
      const int nspecies = sp.size();
      pod_ctx->elements = M.species;
      pod_ctx->nspecies = nspecies;
      pod_ctx->type_map.assign( nspecies, -1 );
      std::ostringstream map;
      for(int i=0;i<nspecies;i++)
      {
        const std::string name( sp[i].m_name );
        for(int j=0;j<int(M.species.size());j++) if( M.species[j] == name ) pod_ctx->type_map[i] = j;
        if( pod_ctx->type_map[i] < 0 ) fatal_error() << "pod_init: species " << name << " is not an element of the POD file " << pod_file << std::endl;
        map << ( i ? ", " : "" ) << name << " -> " << pod_ctx->type_map[i];
      }
      pod_ctx->mem_gb = parameters->mem_gb;
      pod_ctx->tables = T;
      lout << "POD: " << T->ne << " elements (" << map.str() << "), rin " << T->rin << ", rcut " << T->rcut << ", " << T->n_raw
           << " raw radial functions -> " << T->n_radial_max << ", " << T->n_desc << " descriptors (2-body " << T->n_desc_2b << ", 3-body " << T->n_desc_3b
           << ", 4-body " << T->n_desc_4b << ", products " << T->n_desc_33 << " / " << T->n_desc_34 << " / " << T->n_desc_44 << "), " << T->n_clusters
           << " environment cluster(s)" << std::endl;
    }
  };

  ONIKA_AUTORUN_INIT(pod_init)
  {
    OperatorNodeFactory::instance()->register_factory( "pod_init", make_simple_operator<PodInit> );
  }
}

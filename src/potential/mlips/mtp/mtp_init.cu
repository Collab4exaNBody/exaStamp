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

#include <omp.h>

#include "include/mtp_params.h"
#include "include/mtp_config.h"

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

Reads an MTP potential file (MLIP-3 .mtp / .almtp, RBChebyshev radial basis) and builds the MTP context used by
mtp_force (flat tables of the native kernels) and compute_descriptor_mtp (one engine per OpenMP thread), and raises
rcut_max to the MTP cutoff. The file has no species
names: exaStamp species are mapped to MTP species by position (order of the species block).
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
      ldbg << "Initializing MTP potential" << std::endl;

      const std::string mtp_file = onika::data_file_path( parameters->mtp_file );
      if( ! std::ifstream(mtp_file).good() ) { onika::fatal_error() << "MTP: cannot open potential file '" << mtp_file << "'" << std::endl; }

      // Eagerly construct one EMTP per OpenMP thread, scratch fixed to MAX_PARTICLE_NEIGHBORS
      // (not grown on demand) -- see emtp.h.
      const int nt = omp_get_max_threads();
      ldbg << "Initializing " << nt << " MTP thread context(s)" << std::endl;
      mtp_ctx->m_emtp.resize(nt);
      for (int t = 0; t < nt; t++) {
        mtp_ctx->m_emtp[t] = std::make_shared<EMTP>(mtp_file, static_cast<int>(exanb::MAX_PARTICLE_NEIGHBORS));
      }

      auto& emtp = *mtp_ctx->m_emtp[0];

      *rcut_max = std::max(*rcut_max, emtp.rcut);
      ldbg << "MTP cutoff radius: " << emtp.rcut << std::endl;

      // Build exaStamp-type -> MTP-species mapping. PURELY POSITIONAL (see mtp_config.h): the
      // .mtp file carries no species names, so type i (in the declared species: block order)
      // maps to MTP species index i. Only the count can be validated -- log the resulting
      // mapping so a misordered species: block is at least visible.
      const auto& sp = *species;
      const int nspecies = sp.size();
      if (nspecies != emtp.species_count) {
        fatal_error() << "mtp_init: declared species count (" << nspecies << ") does not match "
                      << "species_count in MTP file " << mtp_file << " (" << emtp.species_count << ")" << std::endl;
      }
      mtp_ctx->nspecies = nspecies;
      mtp_ctx->mem_gb = parameters->mem_gb;

      // flat tables of the native kernels
      if( emtp.radial_basis_size < 1 || emtp.radial_basis_size > mlip_mtp::kMtpMaxRadialBasis
       || emtp.radial_funcs_count < 1 || emtp.radial_funcs_count > mlip_mtp::kMtpMaxRadialFuncs )
      {
        fatal_error() << "mtp_init: radial_basis_size (" << emtp.radial_basis_size << ") must be in 1.." << mlip_mtp::kMtpMaxRadialBasis
                      << " and radial_funcs_count (" << emtp.radial_funcs_count << ") in 1.." << mlip_mtp::kMtpMaxRadialFuncs << std::endl;
      }
      auto T = std::make_shared<mlip_mtp::MtpTables>();
      T->nsp = emtp.species_count; T->nrb = emtp.radial_basis_size; T->nrf = emtp.radial_funcs_count;
      T->scaling = emtp.scaling; T->rmin = emtp.min_dist; T->rmax = emtp.max_dist;
      T->nbasic = emtp.alpha_index_basic_count; T->ntimes = emtp.alpha_index_times_count;
      T->nmom = emtp.alpha_moments_count; T->nscal = emtp.alpha_scalar_moments;
      T->rcoef.assign( emtp.radial_basis_coeffs.begin(), emtp.radial_basis_coeffs.end() );
      T->basic.assign( emtp.alpha_index_basic.begin(), emtp.alpha_index_basic.end() );
      T->times.assign( emtp.alpha_index_times.begin(), emtp.alpha_index_times.end() );
      T->mapping.assign( emtp.alpha_moment_mapping.begin(), emtp.alpha_moment_mapping.end() );
      T->lin.assign( emtp.linear_coeffs.begin(), emtp.linear_coeffs.end() );
      T->spc.assign( emtp.species_coeffs.begin(), emtp.species_coeffs.end() );
      for(int k=0;k<T->nbasic;k++)
      {
        const int* b = &emtp.alpha_index_basic[4*k];
        if( b[0] < 0 || b[0] >= T->nrf || b[1] < 0 || b[2] < 0 || b[3] < 0 ) fatal_error() << "mtp_init: bad alpha_index_basic entry " << k << std::endl;
        T->max_rank = std::max( T->max_rank , b[1] + b[2] + b[3] );
      }
      if( T->max_rank > mlip_mtp::kMtpMaxRank ) fatal_error() << "mtp_init: basic moments of rank " << T->max_rank << " > " << mlip_mtp::kMtpMaxRank << std::endl;
      for(int k=0;k<T->ntimes;k++)
      {
        const int* tk = &emtp.alpha_index_times[4*k];
        if( tk[0] < 0 || tk[1] < 0 || tk[3] < 0 || tk[0] >= T->nmom || tk[1] >= T->nmom || tk[3] >= T->nmom ) fatal_error() << "mtp_init: bad alpha_index_times entry " << k << std::endl;
      }
      for(int m : emtp.alpha_moment_mapping) if( m < 0 || m >= T->nmom ) fatal_error() << "mtp_init: bad alpha_moment_mapping entry " << m << std::endl;
      mtp_ctx->tables = T;
      lout << "MTP: " << T->nsp << " species, rcut " << T->rmax << ", " << T->nrf << " radial functions x " << T->nrb << " Chebyshev, "
           << T->nbasic << " basic moments (rank <= " << T->max_rank << "), " << T->nmom << " moments, " << T->nscal << " scalar" << std::endl;
      mtp_ctx->type_map.resize(nspecies);
      for (int i = 0; i < nspecies; i++) {
        mtp_ctx->type_map[i] = i;
        ldbg << "Mapping atom type #" << i << " (" << sp[i].m_name
             << ") -> MTP species index #" << i
             << " (positional -- MTP files carry no species names; verify this order matches training)"
             << std::endl;
      }
    }

  };

  ONIKA_AUTORUN_INIT(mtp_init)
  {
    OperatorNodeFactory::instance()->register_factory("mtp_init", make_simple_operator<MtpInit>);
  }

}

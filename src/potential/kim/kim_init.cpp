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
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>
#include <exaStamp/particle_species/particle_specie_yaml.h>

#include "kim.h"

#include <algorithm>
#include <set>

namespace exaStamp
{
  using namespace exanb;

  class KIMInitOperator : public OperatorNode
  {
    ADD_SLOT( std::string     , model      , INPUT        , OPTIONAL , DocString{"OpenKIM model name, e.g. SW_StillingerWeber_1985_Si__MO_405512056662_006"} );
    ADD_SLOT( KIMParams       , parameters , INPUT        , OPTIONAL , DocString{"older form: { model: <name> }"} );
    ADD_SLOT( ParticleSpecies , species    , INPUT        , REQUIRED , DocString{"species, in particle type order; their names must be species names known to the model"} );
    ADD_SLOT( double          , rcut_max   , INPUT_OUTPUT , 0.0      , DocString{"max cutoff over all potentials, raised to the model's influence distance"} );
    ADD_SLOT( bool            , verbose    , INPUT        , false    , DocString{"KIM log verbosity: false = silent, true = information"} );
    ADD_SLOT( KIMContext      , kim_ctx    , OUTPUT       , DocString{"model information and per-thread model instances, used by kim_force"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(

Loads an OpenKIM portable model (installed with kim-api-collections-management) and checks
that kim_force can drive it: units, routines, compute arguments, callbacks, species and
neighbor lists. kim_force does the force computation.

Usage example (config_kim.msp zeroes and folds back the ghost contributions):

includes:
  - config_kim.msp

species:
  - Si: { mass: 28.0855 Da, z: 14, charge: 0 e- }

init_parameters:
  - species
  - kim_init: { model: SW_StillingerWeber_1985_Si__MO_405512056662_006 }

compute_force:
  - kim_force

)EOF";
    }

    inline void execute () override final
    {
      KIM::Log::PushDefaultVerbosity( *verbose ? KIM::LOG_VERBOSITY::information : KIM::LOG_VERBOSITY::silent );
      const std::string name = model.has_value() ? *model : ( parameters.has_value() ? parameters->model : std::string() );
      if( name.empty() ) fatal_error() << "kim_init: no model, give kim_init: { model: <OpenKIM model name> }" << std::endl;
      KIMModelInfo info;
      info.model = name;

      KIM::Model * kim_model = nullptr;
      int accepted = 0;
      kim_create_model( name, &kim_model, accepted );

      // --- routines: every required one must be one this interface calls
      {
        using namespace KIM::MODEL_ROUTINE_NAME;
        int nroutines = 0;
        GetNumberOfModelRoutineNames( &nroutines );
        for( int i = 0; i < nroutines; ++i )
        {
          KIM::ModelRoutineName r;
          GetModelRoutineName( i, &r );
          int present = 0, required = 0;
          if( kim_model->IsRoutinePresent( r, &present, &required ) )
            fatal_error() << "kim_init: cannot query routine " << r.ToString() << std::endl;
          const bool known = r == Create || r == ComputeArgumentsCreate || r == Compute || r == Refresh
                          || r == ComputeArgumentsDestroy || r == Destroy;
          if( present && required && ! known )
            fatal_error() << "kim_init: model " << name << " requires routine " << r.ToString() << ", not supported by exaStamp" << std::endl;
        }
      }

      // --- units: exaStamp asks for angstrom / eV; convert when the model has fixed other units
      {
        KIM::LengthUnit lu; KIM::EnergyUnit eu; KIM::ChargeUnit cu; KIM::TemperatureUnit tu; KIM::TimeUnit tiu;
        kim_model->GetUnits( &lu, &eu, &cu, &tu, &tiu );
        if( ! kim_length_to_angstrom( lu, info.length_factor ) )
          fatal_error() << "kim_init: unsupported model length unit " << lu.ToString() << std::endl;
        if( ! kim_energy_to_ev( eu, info.energy_factor ) )
          fatal_error() << "kim_init: unsupported model energy unit " << eu.ToString() << std::endl;
        lout << "KIM model      = " << name << std::endl
             << "KIM units      = " << lu.ToString() << " , " << eu.ToString()
             << ( accepted ? "" : " (converted to angstrom , eV)" ) << std::endl;
      }

      // --- compute arguments: per-particle energies and forces are needed, per-particle virials
      // are used when the grid has a virial field
      {
        using namespace KIM::COMPUTE_ARGUMENT_NAME;
        using namespace KIM::SUPPORT_STATUS;
        KIM::ComputeArguments * args = nullptr;
        if( kim_model->ComputeArgumentsCreate( &args ) ) fatal_error() << "kim_init: ComputeArgumentsCreate failed" << std::endl;
        int nargs = 0;
        GetNumberOfComputeArgumentNames( &nargs );
        for( int i = 0; i < nargs; ++i )
        {
          KIM::ComputeArgumentName a;
          GetComputeArgumentName( i, &a );
          KIM::SupportStatus s;
          args->GetArgumentSupportStatus( a, &s );
          const bool provided = a == numberOfParticles || a == particleSpeciesCodes || a == particleContributing
                             || a == coordinates || a == partialParticleEnergy || a == partialForces || a == partialParticleVirial;
          if( s == required && ! provided )
            fatal_error() << "kim_init: model " << name << " requires compute argument " << a.ToString() << ", not provided by exaStamp" << std::endl;
          if( ( a == partialParticleEnergy || a == partialForces ) && s == notSupported )
            fatal_error() << "kim_init: model " << name << " does not compute " << a.ToString() << std::endl;
          if( a == partialParticleVirial ) info.particle_virial = ( s != notSupported );
        }
        int ncallbacks = 0;
        KIM::COMPUTE_CALLBACK_NAME::GetNumberOfComputeCallbackNames( &ncallbacks );
        for( int i = 0; i < ncallbacks; ++i )
        {
          KIM::ComputeCallbackName c;
          KIM::COMPUTE_CALLBACK_NAME::GetComputeCallbackName( i, &c );
          KIM::SupportStatus s;
          args->GetCallbackSupportStatus( c, &s );
          if( s == required && c != KIM::COMPUTE_CALLBACK_NAME::GetNeighborList )
            fatal_error() << "kim_init: model " << name << " requires callback " << c.ToString() << ", not provided by exaStamp" << std::endl;
        }
        kim_model->ComputeArgumentsDestroy( &args );
      }

      // --- species, in exaStamp particle type order
      for( const ParticleSpecie & sp : *species )
      {
        int supported = 0, code = 0;
        const int error = kim_model->GetSpeciesSupportAndCode( KIM::SpeciesName( sp.name() ), &supported, &code );
        if( error || ! supported )
          fatal_error() << "kim_init: species " << sp.name() << " is not supported by model " << name << std::endl;
        info.species_codes.push_back( code );
      }

      // --- neighbor lists. kim_force evaluates the model on blocks of cells: the block atoms are
      // contributing, their neighbors are not. When the model also needs the neighbors of
      // non-contributing particles, kim_force gives complete lists to the neighbors of the block atoms
      // (first ring) and adds their own neighbors (second ring): the model then sees every particle
      // it can reach from a contributing one through two neighbor links.
      {
        int nlists = 0;
        const double * cutoffs = nullptr;
        const int * no_noncontrib_nbh = nullptr;
        kim_model->GetNeighborListPointers( &nlists, &cutoffs, &no_noncontrib_nbh );
        for( int i = 0; i < nlists; ++i )
        {
          if( ! no_noncontrib_nbh[i] ) info.noncontrib_neighbors = true;
          info.nl_cutoffs.push_back( cutoffs[i] * info.length_factor );
          info.cutoff = std::max( info.cutoff, info.nl_cutoffs.back() );
        }
        double influence = 0.0;
        kim_model->GetInfluenceDistance( &influence );
        info.influence_distance = influence * info.length_factor;
        // second ring: the ghost layer must hold the neighbors of the neighbors of owned atoms
        if( info.noncontrib_neighbors ) info.influence_distance = std::max( info.influence_distance, 2.0 * info.cutoff );
      }

      lout << "KIM species    =";
      for( size_t t = 0; t < species->size(); ++t ) lout << " " << species->at(t).name() << ":" << info.species_codes[t];
      lout << std::endl << "KIM cutoffs    =";
      for( double rc : info.nl_cutoffs ) lout << " " << rc;
      lout << " ang , influence distance = " << info.influence_distance << " ang" << std::endl
           << "KIM per-atom virial = " << ( info.particle_virial ? "yes" : "no" ) << std::endl
           << "KIM neighbors of non-contributing particles = " << ( info.noncontrib_neighbors ? "yes (two rings of padding atoms)" : "no" ) << std::endl;

      KIM::Model::Destroy( &kim_model );
      KIM::Log::PopDefaultVerbosity();

      *rcut_max = std::max( { *rcut_max, info.cutoff, info.influence_distance } );
      kim_ctx->m_thread_ctx.clear(); // instances and clusters of a previous model, if any
      kim_ctx->blocks.clear();
      kim_ctx->blocks_valid = false;
      kim_ctx->info = std::move( info );
    }
  };

  ONIKA_AUTORUN_INIT(kim_init)
  {
    OperatorNodeFactory::instance()->register_factory( "kim_init", make_simple_operator< KIMInitOperator > );
  }
}

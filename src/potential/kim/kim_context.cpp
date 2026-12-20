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

#include <onika/log.h>
#include "kim.h"

namespace exaStamp
{
  using onika::fatal_error;

  bool kim_length_to_angstrom( const KIM::LengthUnit& u, double& factor )
  {
    using namespace KIM::LENGTH_UNIT;
    if( u == A )    { factor = 1.0; return true; }
    if( u == nm )   { factor = 10.0; return true; }
    if( u == Bohr ) { factor = 0.529177210903; return true; }
    if( u == cm )   { factor = 1.0e8; return true; }
    if( u == m )    { factor = 1.0e10; return true; }
    return false;
  }

  bool kim_energy_to_ev( const KIM::EnergyUnit& u, double& factor )
  {
    using namespace KIM::ENERGY_UNIT;
    static constexpr double J_to_eV = 1.0 / 1.602176634e-19;
    if( u == eV )             { factor = 1.0; return true; }
    if( u == J )              { factor = J_to_eV; return true; }
    if( u == erg )            { factor = 1.0e-7 * J_to_eV; return true; }
    if( u == Hartree )        { factor = 27.211386245988; return true; }
    if( u == kcal_mol )       { factor = 4184.0 / 6.02214076e23 * J_to_eV; return true; }
    if( u == amu_A2_per_ps2 ) { factor = 1.66053906660e-27 * 1.0e-20 / 1.0e-24 * J_to_eV; return true; }
    return false;
  }

  void kim_create_model( const std::string& name, KIM::Model ** model, int& requested_units_accepted )
  {
    requested_units_accepted = 0;
    const int error = KIM::Model::Create( KIM::NUMBERING::zeroBased,
                                          KIM::LENGTH_UNIT::A, KIM::ENERGY_UNIT::eV, KIM::CHARGE_UNIT::e,
                                          KIM::TEMPERATURE_UNIT::K, KIM::TIME_UNIT::ps,
                                          name, &requested_units_accepted, model );
    if( error || *model == nullptr )
    {
      fatal_error() << "KIM: cannot create model '" << name << "'. Is it installed? (kim-api-collections-management list)" << std::endl;
    }
  }

  // GetNeighborList callback: the block atoms have neighbor lists, and the first ring of padding atoms
  // too for models that request neighbors of non-contributing particles; the other (outermost)
  // padding atoms get an empty list.
  static int kim_get_neighbor_list( void * data, int number_of_lists, double const * /*cutoffs*/, int list_index,
                                    int particle, int * number_of_neighbors, int const ** neighbors )
  {
    const KIMBlock * b = static_cast<const KIMThreadContext*>( data )->block;
    if( b == nullptr || list_index < 0 || list_index >= number_of_lists || size_t(list_index) >= b->nl_start.size() ) return 1;
    if( particle < 0 || particle >= b->np ) return 1;
    const std::vector<int> & start = b->nl_start[list_index];
    if( size_t(particle) + 1 >= start.size() ) { *number_of_neighbors = 0; *neighbors = nullptr; return 0; }
    *number_of_neighbors = start[particle+1] - start[particle];
    *neighbors = b->nl_index[list_index].data() + start[particle];
    return 0;
  }

  void KIMIndexMap::clear()
  {
    for( size_t s : used ) keys[s] = EMPTY;
    used.clear();
  }

  void KIMIndexMap::reserve( size_t n )
  {
    size_t cap = 64;
    while( cap < 2 * n ) cap *= 2;
    if( cap <= keys.size() ) return;
    std::vector<size_t> old_keys = std::move( keys );
    std::vector<int> old_values = std::move( values );
    keys.assign( cap, EMPTY );
    values.assign( cap, -1 );
    mask = cap - 1;
    std::vector<size_t> old_used = std::move( used );
    used.clear();
    for( size_t s : old_used ) { bool ins = false; find_or_insert( old_keys[s], old_values[s], ins ); }
  }

  int KIMIndexMap::find_or_insert( size_t key, int v, bool& inserted )
  {
    if( 2 * ( used.size() + 1 ) > keys.size() ) reserve( used.size() + 1 );
    size_t s = ( key * 0x9E3779B97F4A7C15ull ) & mask;
    while( keys[s] != EMPTY )
    {
      if( keys[s] == key ) { inserted = false; return values[s]; }
      s = ( s + 1 ) & mask;
    }
    keys[s] = key; values[s] = v; used.push_back( s );
    inserted = true;
    return v;
  }

  KIMThreadContext::~KIMThreadContext()
  {
    if( model != nullptr )
    {
      if( args != nullptr ) model->ComputeArgumentsDestroy( &args );
      KIM::Model::Destroy( &model );
    }
  }

  void KIMThreadContext::bind( const KIMBlock & b, bool with_virial )
  {
    block = &b;
    np = b.np;
    coords.resize( 3 * size_t(np) );
    forces.resize( 3 * size_t(np) );
    particle_energy.resize( np );
    if( with_virial ) particle_virial.resize( 6 * size_t(np) );
    using namespace KIM::COMPUTE_ARGUMENT_NAME;
    const int err = args->SetArgumentPointer( numberOfParticles, &np )
                 || args->SetArgumentPointer( particleSpeciesCodes, b.species.data() )
                 || args->SetArgumentPointer( particleContributing, b.contributing.data() )
                 || args->SetArgumentPointer( coordinates, coords.data() )
                 || args->SetArgumentPointer( partialForces, forces.data() )
                 || args->SetArgumentPointer( partialParticleEnergy, particle_energy.data() )
                 || args->SetArgumentPointer( partialParticleVirial, with_virial ? particle_virial.data() : static_cast<double*>(nullptr) );
    if( err ) fatal_error() << "KIM: cannot set compute arguments" << std::endl;
  }

  std::shared_ptr<KIMThreadContext> kim_make_thread_context( const KIMModelInfo& info )
  {
    auto ctx = std::make_shared<KIMThreadContext>();
    int accepted = 0;
    kim_create_model( info.model, &ctx->model, accepted );
    if( ctx->model->ComputeArgumentsCreate( &ctx->args ) )
    {
      fatal_error() << "KIM: ComputeArgumentsCreate failed for model '" << info.model << "'" << std::endl;
    }
    if( ctx->args->SetCallbackPointer( KIM::COMPUTE_CALLBACK_NAME::GetNeighborList, KIM::LANGUAGE_NAME::cpp,
                                       reinterpret_cast<KIM::Function*>( &kim_get_neighbor_list ), ctx.get() ) )
    {
      fatal_error() << "KIM: cannot set the neighbor list callback of model '" << info.model << "'" << std::endl;
    }
    return ctx;
  }
}

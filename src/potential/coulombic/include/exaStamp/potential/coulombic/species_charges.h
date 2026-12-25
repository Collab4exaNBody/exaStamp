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
#pragma once

#include <onika/cuda/cuda.h>
#include <exaStamp/particle_species/particle_specie.h>

namespace exaStamp
{
  // Charge of each particle type, for kernels that do not read per particle charges. The first types are kept in the
  // kernel object : the species array may be in host memory on a discrete GPU.
  template<unsigned int NB_LOCAL>
  struct SpeciesChargesTmpl
  {
    double m_charge[NB_LOCAL] = {};
    const ParticleSpecie * __restrict__ m_species = nullptr; // read for the types after NB_LOCAL
    SpeciesChargesTmpl() = default;
    inline SpeciesChargesTmpl( const ParticleSpecies& species ) : m_species( species.data() )
    {
      for( unsigned int i = 0 ; i < NB_LOCAL && i < species.size() ; i++ ) m_charge[i] = species[i].m_charge;
    }
    ONIKA_HOST_DEVICE_FUNC inline double operator [] ( unsigned int t ) const { return ( t < NB_LOCAL ) ? m_charge[t] : m_species[t].m_charge; }
  };
  using SpeciesCharges = SpeciesChargesTmpl<16>;
}

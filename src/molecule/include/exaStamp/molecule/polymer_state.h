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

#include <cstdint>
#include <string>
#include <onika/cuda/cuda.h>

namespace exaStamp
{

  // Per atom polymerisation state (field polystate) : reactivity code in the low 16 bits, monomer id + 1 above
  // (0 = no monomer). Reactivity codes are class * 100 + state, class 1 to 4, inert atoms are POLY_INERT.
  // A value of 0 is an inert atom without monomer.
  static constexpr int POLY_INERT          = -100;
  static constexpr int POLY_ACCEPTOR       = 0;   // free acceptor
  static constexpr int POLY_OLD_FREE_ACC   = 1;   // acceptor bonded at the current polymerisation step
  static constexpr int POLY_OLD_ACCEPTOR   = 2;   // acceptor bonded at a previous step
  static constexpr int POLY_DONOR          = 10;
  static constexpr int POLY_SEED           = 11;  // chain end looking for an acceptor
  static constexpr int POLY_OLD_SEED       = 12;  // seed bonded at the current polymerisation step
  static constexpr int POLY_OLD_DONOR      = 13;  // seed bonded at a previous step
  static constexpr int POLY_MAX_CLASS      = 4;

  static constexpr uint64_t POLY_CODE_BITS = 16;
  static constexpr uint64_t POLY_CODE_MASK = ( uint64_t(1) << POLY_CODE_BITS ) - 1;
  static constexpr uint64_t POLY_NO_MONOMER = ~uint64_t(0);

  ONIKA_HOST_DEVICE_FUNC inline uint64_t polymer_state_encode( uint64_t monomer , int reactivity )
  {
    const uint64_t code = uint64_t( reactivity - POLY_INERT );
    const uint64_t mono = ( monomer == POLY_NO_MONOMER ) ? 0 : ( monomer + 1 );
    return ( mono << POLY_CODE_BITS ) | ( code & POLY_CODE_MASK );
  }

  ONIKA_HOST_DEVICE_FUNC inline int polymer_reactivity( uint64_t s ) { return int( s & POLY_CODE_MASK ) + POLY_INERT; }
  ONIKA_HOST_DEVICE_FUNC inline uint64_t polymer_monomer( uint64_t s ) { const uint64_t m = s >> POLY_CODE_BITS; return m==0 ? POLY_NO_MONOMER : m-1; }
  ONIKA_HOST_DEVICE_FUNC inline uint64_t polymer_set_reactivity( uint64_t s , int reactivity ) { return polymer_state_encode( polymer_monomer(s) , reactivity ); }

  ONIKA_HOST_DEVICE_FUNC inline int polymer_class( int r ) { return ( r == POLY_INERT ) ? 0 : r / 100; }
  ONIKA_HOST_DEVICE_FUNC inline int polymer_kind( int r ) { return ( r == POLY_INERT ) ? POLY_INERT : r % 100; }
  ONIKA_HOST_DEVICE_FUNC inline int polymer_code( int cls , int kind ) { return cls * 100 + kind; }

  ONIKA_HOST_DEVICE_FUNC inline bool polymer_is_seed( int r )           { return polymer_kind(r) == POLY_SEED; }
  ONIKA_HOST_DEVICE_FUNC inline bool polymer_is_free_acceptor( int r )  { return polymer_kind(r) == POLY_ACCEPTOR; }
  ONIKA_HOST_DEVICE_FUNC inline bool polymer_is_donor( int r )          { return polymer_kind(r) == POLY_DONOR; }
  ONIKA_HOST_DEVICE_FUNC inline bool polymer_is_old_seed( int r )       { return polymer_kind(r) == POLY_OLD_SEED; }
  ONIKA_HOST_DEVICE_FUNC inline bool polymer_is_old_free_acceptor( int r ) { return polymer_kind(r) == POLY_OLD_FREE_ACC; }
  ONIKA_HOST_DEVICE_FUNC inline bool polymer_is_old_donor( int r )      { return polymer_kind(r) == POLY_OLD_DONOR; }
  ONIKA_HOST_DEVICE_FUNC inline bool polymer_is_old_acceptor( int r )   { return polymer_kind(r) == POLY_OLD_ACCEPTOR; }

  // reactivity names of the FAtomes Reactivite section (no class number means class 1). Returns false if unknown.
  inline bool polymer_reactivity_from_name( const std::string& name , int& r )
  {
    if( name == "INERTE" ) { r = POLY_INERT; return true; }
    static const struct { const char* n; int k; } kinds[] = {
      {"ACCEPTEUR",POLY_ACCEPTOR}, {"ANCIENALIBRE",POLY_OLD_FREE_ACC}, {"ANCIENA",POLY_OLD_ACCEPTOR},
      {"DONNEUR",POLY_DONOR}, {"GRAINE",POLY_SEED}, {"ANCIENNEGRAINE",POLY_OLD_SEED}, {"ANCIEND",POLY_OLD_DONOR} };
    for(const auto& k : kinds)
    {
      const std::string kn = k.n;
      if( name == kn ) { r = polymer_code(1,k.k); return true; }
      if( name.size() == kn.size()+1 && name.compare(0,kn.size(),kn) == 0 && name.back() >= '1' && name.back() <= '0'+POLY_MAX_CLASS )
      {
        r = polymer_code( name.back()-'0' , k.k ); return true;
      }
    }
    return false;
  }

  inline std::string polymer_reactivity_name( int r )
  {
    if( r == POLY_INERT ) return "INERTE";
    const char* n = "?";
    switch( polymer_kind(r) )
    {
      case POLY_ACCEPTOR : n = "ACCEPTEUR"; break;
      case POLY_OLD_FREE_ACC : n = "ANCIENALIBRE"; break;
      case POLY_OLD_ACCEPTOR : n = "ANCIENA"; break;
      case POLY_DONOR : n = "DONNEUR"; break;
      case POLY_SEED : n = "GRAINE"; break;
      case POLY_OLD_SEED : n = "ANCIENNEGRAINE"; break;
      case POLY_OLD_DONOR : n = "ANCIEND"; break;
    }
    return std::string(n) + std::to_string( polymer_class(r) );
  }

}

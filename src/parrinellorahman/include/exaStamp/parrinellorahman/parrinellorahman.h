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

#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <exanb/core/domain.h>
#include <onika/print_utils.h>
#include <exaStamp/restart_extra_state.h>
#include <string>
#include <vector>

namespace exaStamp
{

  struct ParrinelloRahmanConfig
  {
    using Mat3d = exanb::Mat3d;

    double m_Text;
    double m_masseNVT;
    double m_Pext;
    double m_masseB;    
    Mat3d m_hmask { 1.,1.,1., 1.,1.,1., 1.,1.,1. };
    Mat3d m_hblend { 1.,0.,0., 0.,1.,0., 0.,0.,1. };
  };

  struct ParrinelloRahmanContext
  {
    using Mat3d = exanb::Mat3d;

    ParrinelloRahmanConfig m_config;

    // evolutive parameters
    double m_gammaNVT = 0.0;
    double m_gammaNVTp = 0.0;
    Mat3d h, hp, hpp; // these matrices are to be initialized to 0,
    Mat3d G, Gp;      // this is done in the default constructor of Mat3d

    // derived quantities, updated in updateMembers
    Mat3d hi, ht, Gi, Giht, GiGp, hpt, hpthp;

    // Restart support. h is taken from the domain at each step, and first_push_parrinellorahman
    // resets hp, hpp and m_gammaNVTp at each step: m_gammaNVT is the only value carried from one step
    // to the next. hp, hpp and m_gammaNVTp are stored as well, so that the state stays complete if this changes.
    static inline const std::string restart_entry_name = "parrinello_rahman";
    static constexpr uint32_t restart_version = 1;

    inline std::vector<uint8_t> pack_restart_state() const
    {
      RestartExtraState::Packer p;
      p.put( restart_version );
      p.put( m_gammaNVT ); p.put( m_gammaNVTp );
      p.put( hp ); p.put( hpp );
      return std::move( p.m_data );
    }

    // returns an empty string on success, otherwise why the state was not restored (this context is then unchanged)
    inline std::string unpack_restart_state( const std::vector<uint8_t>& data )
    {
      RestartExtraState::Unpacker u { data };
      const auto version = u.get<uint32_t>();
      if( version != restart_version ) return "unsupported version "+std::to_string(version);
      const double r_gammaNVT = u.get<double>(); const double r_gammaNVTp = u.get<double>();
      const Mat3d r_hp = u.get<Mat3d>(); const Mat3d r_hpp = u.get<Mat3d>();
      if( ! u.ok() ) return "corrupted data";
      m_gammaNVT = r_gammaNVT; m_gammaNVTp = r_gammaNVTp; hp = r_hp; hpp = r_hpp;
      updateMembers();
      return {};
    }

    template<class StreamT>
    inline void print(StreamT& out)
    {
      out << onika::default_stream_format;
      out << "Text        = " << this->m_config.m_Text << std::endl;
      out << "masseNVT    = " << this->m_config.m_masseNVT << std::endl;
      out << "Pext        = " << this->m_config.m_Pext << std::endl;
      out << "m_masseB    = " << this->m_config.m_masseB << std::endl;
      out << "m_gammaNVT  = " << this->m_gammaNVT << std::endl;
      out << "m_gammaNVTp = " << this->m_gammaNVTp << std::endl;
      out << "m_hmask     = " << this->m_config.m_hmask << std::endl;
      out << "m_hblend    = " << this->m_config.m_hblend << std::endl;
      out << "h           = " << this->h << std::endl;
      out << "hp          = " << this->hp << std::endl;
      out << "hpp         = " << this->hpp << std::endl;
      out << "hi          = " << this->hi << std::endl;
      out << "ht          = " << this->ht << std::endl;
      out << "hpt         = " << this->hpt << std::endl;
      out << "hpthp       = " << this->hpthp << std::endl;
      out << "G           = " << this->G << std::endl;
      out << "Gi          = " << this->Gi << std::endl;
      out << "Giht        = " << this->Giht << std::endl;
      out << "Gp          = " << this->Gp << std::endl;
      out << "GiGp        = " << this->GiGp << std::endl;
    }

    inline void updateMembers()
    {
      using namespace exanb;

      // h = xform * diag_matrix(domain.extent());
      hi = inverse(h);
      ht = transpose(h);
      hpt = transpose(hp);
      hpthp = hpt * hp;
      
      G = ht * h;
      Gi = inverse(G);
      Giht = Gi * ht;
      Gp = onika::math::diag_matrix({0.,0.,0.}); // this is in stamp and yes it's strange
      GiGp = Gi * Gp;
    }

    inline void apply_mask()
    {
      using namespace exanb;

      hp = comp_multiply( hp, m_config.m_hmask );
      hpp = comp_multiply( hpp , m_config.m_hmask );
      if( ! is_identity(m_config.m_hblend) )
      {
        if( is_diagonal(hp) && is_diagonal(hpp) )
        {
          hp = onika::math::diag_matrix( m_config.m_hblend * Vec3d{ hp.m11 , hp.m22 , hp.m33 } );
          hpp = onika::math::diag_matrix( m_config.m_hblend * Vec3d{ hpp.m11 , hpp.m22 , hpp.m33 } );
        }
        else
        {
          lerr<<"Cannot apply Hp/Hpp diagonal blending matrix because Hp or Hpp is not diagonal"<<std::endl;
          lerr<<"Hp = "<< hp<<std::endl;
          lerr<<"Hpp = "<< hpp<<std::endl;
          lerr<<"Hblend = "<< m_config.m_hblend<<std::endl;
          std::abort();
        }
      }
    }

  };

}


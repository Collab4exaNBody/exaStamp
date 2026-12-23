/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements.  See the NOTICE file
distributed with this work for additional information
regarding copyright ownership.  The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License.  You may obtain a copy of the License at

  http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied.  See the License for the
specific language governing permissions and limitations
under the License.
*/

// ZBL term of a pair with the constants of the pair of types computed once (option zbl_in_force of
// snap_force_optim). zbl_compute_energy_t (pair_potentials/zbl/potential.h) computes, for every pair, the screening
// lengths (2 pow) and the coefficients of the switching polynomial (the function and its two derivatives at rc):
// they depend only on the two atomic numbers. Here they are in a table filled on the host by zbl_pair_table
// (snap_optim_zbl_force.h) with the functions of potential.h, and the term of a pair is 1 division, 4 exponentials and
// two polynomials. Same formulas, in the same order, as zbl_compute_energy_t in double precision.

#pragma once

#include <onika/cuda/cuda.h>
#include <cmath>

namespace exaStamp
{
  namespace snap_optim
  {
    // constants of a pair of types (atomic numbers za, zb)
    struct ZblPairConst
    {
      double c1 = 0.0 , c2 = 0.0 , c3 = 0.0 , c4 = 0.0;       // ZBLParms::c1..c4
      double d1a = 0.0 , d2a = 0.0 , d3a = 0.0 , d4a = 0.0;   // ZBLParms::d1..d4 / screening length
      double zze = 0.0;
      double sw1 = 0.0 , sw2 = 0.0 , sw3 = 0.0 , sw4 = 0.0 , sw5 = 0.0;   // switching polynomial between r1 and rc
    };

    static inline constexpr int ZblPairTableTypes = 2;

    // at most ZblPairTableTypes particle types: the pairs (0,0), (1,1), (0,1)
    struct ZblPairTable
    {
      bool on = false;
      int ntypes = 1;
      double r1 = 0.0;
      double rc = 0.0;
      double scale = 1.0;   // eV to internal energy units
      ZblPairConst c[3] = {};
    };

    // energy e and derivative de (internal units) of the pair at distance r, 0 outside the cutoff:
    // what zbl_multi_force gets from zbl_compute_energy_t<double> and the unit factor
    ONIKA_HOST_DEVICE_FUNC inline void zbl_pair_eval( const ZblPairTable& t, int itype, int jtype, double r, double& e, double& de )
    {
      e = 0.0; de = 0.0;
      if( ! ( r <= t.rc ) ) return;
      const double rsq = r * r;
      if( ! ( rsq < t.rc * t.rc ) ) return;
      const ZblPairConst c = t.c[ ( itype == jtype ) ? itype : 2 ];
      const double rinv = 1.0 / r;
      const double e1 = exp( - c.d1a * r );
      const double e2 = exp( - c.d2a * r );
      const double e3 = exp( - c.d3a * r );
      const double e4 = exp( - c.d4a * r );
      double sum = c.c1 * e1;
      sum += c.c2 * e2;
      sum += c.c3 * e3;
      sum += c.c4 * e4;
      double sum_p = - c.c1 * c.d1a * e1;
      sum_p -= c.c2 * c.d2a * e2;
      sum_p -= c.c3 * c.d3a * e3;
      sum_p -= c.c4 * c.d4a * e4;
      double de_ = c.zze * ( sum_p - sum * rinv ) * rinv;
      double e_ = c.zze * sum * rinv;
      e_ += c.sw5;
      if( rsq > t.r1 * t.r1 )
      {
        const double s = r - t.r1;
        de_ += s*s * ( c.sw1 + c.sw2 * s );
        e_ += s*s*s * ( c.sw3 + c.sw4 * s );
      }
      e = e_ * t.scale;
      de = de_ * t.scale;
    }

  }
}

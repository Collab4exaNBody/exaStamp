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

// Splined radial functions: every output column of a radial op tabulated in r as piecewise cubic Hermite polynomials
// built from the exact values and r derivatives at the knots (mace_spline_build.h). [0, r_max] is split into kSeg equal
// segments, each with its own power-of-two number of uniform intervals, doubled until the sampled error at the quarter
// points of every interval (value error, and derivative error times 0.1 Angstrom) is below tol times the column's
// largest magnitude; below rmin the accuracy is not enforced. One table per (sender, receiver) element pair when the
// radial functions depend on the pair (pair inputs, transformed distance), else one table. The scheme (segments with
// power-of-two intervals, value and 0.1 Angstrom derivative errors relative to the column maximum, rmin) is the one of
// TurboMACE's radial tables (MIT License, Copyright (c) 2026 TurboMACE contributors); the code is written anew.

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace exaStamp
{
  namespace mlip_mace
  {

    struct MaceSplineTable
    {
      static constexpr int kSeg = 32;
      int op = -1;                        // radial op of the program
      int ncol = 0;                       // its output width
      int n_el = 0;
      int ntab = 0;
      std::vector<int> tab_of;            // [n_el][n_el] table of a (sender, receiver) element pair, -1: not built
      double seg_len = 0.0, inv_seg_len = 0.0;
      int64_t seg_start[kSeg+1] = {};     // first interval of each segment
      int seg_n[kSeg] = {};               // intervals of each segment (power of two)
      double seg_inv_h[kSeg] = {};
      int64_t n_int = 0;                  // intervals per table
      std::vector<double> coef;           // [ntab][n_int][4][ncol]: A + t ( B + t ( C + t D ) ), t in [0,1) on the interval
      double err = 0.0;                   // largest sampled error, relative to the column's largest magnitude (r >= rmin)

      inline size_t bytes() const { return coef.size() * sizeof(double); }

      // interval row of r and its local coordinate t, inverse width ih
      inline const double* row( int tab, double r, double& t, double& ih ) const
      {
        int s = int( r * inv_seg_len );
        if( s < 0 ) s = 0;
        if( s >= kSeg ) s = kSeg - 1;
        ih = seg_inv_h[s];
        const double u = ( r - s * seg_len ) * ih;
        int64_t i = int64_t( u );
        if( i < 0 ) i = 0;
        if( i >= seg_n[s] ) i = seg_n[s] - 1;
        t = u - double(i);
        return coef.data() + ( size_t(tab) * n_int + seg_start[s] + i ) * 4 * size_t(ncol);
      }
    };

    // Hermite coefficients of one interval of width h from the values / r derivatives at its ends
    static inline void mace_hermite( double y0, double y1, double d0, double d1, double h, double* A, double* B, double* C, double* D )
    {
      *A = y0; *B = h * d0;
      *C = 3.0 * ( y1 - y0 ) - h * ( 2.0 * d0 + d1 );
      *D = 2.0 * ( y0 - y1 ) + h * ( d0 + d1 );
    }

    // splines of every radial op of the program (table index per op, -1: exact)
    struct MaceSpline
    {
      std::vector<int> table_of_op;
      std::vector<MaceSplineTable> tables;
      inline const MaceSplineTable* of( int o ) const { return ( o >= 0 && o < int( table_of_op.size() ) && table_of_op[o] >= 0 ) ? &tables[ table_of_op[o] ] : nullptr; }
      inline size_t bytes() const { size_t b = 0; for(const auto& t : tables) b += t.bytes(); return b; }
    };

  }
}

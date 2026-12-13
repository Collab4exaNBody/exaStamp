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

// Construction of the radial tables of mace_spline.h: exact values and r derivatives of the radial MLPs (forward
// mode), adaptive knots per segment, Hermite coefficients.

#pragma once

#include <exaStamp/mlip_mace/mace_driver.h>
#include <exaStamp/mlip_mace/mace_spline.h>

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace exaStamp
{
  namespace mlip_mace
  {

    // value R and r derivative dR of every output column of radial op `op` at distance r (sender type ts, receiver type
    // tr): forward mode through the basis, each MLP group and its post-processing, as mace_radial_tile computes R
    static inline void mace_radial_jvp( const MaceOp& op, double r, int ts, int tr, double* R, double* dR )
    {
      const int nb = op.rb.nbasis;
      std::vector<double> b( nb ), db( nb ), x, dx, z, dz;
      double cut, dcut;
      mace_radial_basis( op.rb, r, ts, tr, b.data(), db.data(), cut, dcut );
      if( op.rb.apply_cutoff ) for(int k=0;k<nb;k++) { db[k] = db[k] * cut + b[k] * dcut; b[k] *= cut; }
      for(const auto& G : op.groups)
      {
        const int w0 = nb + ( G.pair ? G.src_w + G.tgt_w : 0 );
        x.assign( w0, 0.0 ); dx.assign( w0, 0.0 );
        for(int k=0;k<nb;k++) { x[k] = b[k]; dx[k] = db[k]; }
        if( G.pair )
        {
          for(int k=0;k<G.src_w;k++) x[nb+k] = G.src[ size_t(ts) * G.src_w + k ];
          for(int k=0;k<G.tgt_w;k++) x[nb+G.src_w+k] = G.tgt[ size_t(tr) * G.tgt_w + k ];
        }
        for(const auto& L : G.layers)
        {
          const int n = L.nout;
          z.assign( n, 0.0 ); dz.assign( n, 0.0 );
          if( !L.b.empty() ) for(int o=0;o<n;o++) z[o] = L.b[o];
          for(int i=0;i<L.nin;i++)
          {
            const double xi = x[i], dxi = dx[i];
            const double* w = L.w.data() + size_t(i) * n;
            for(int o=0;o<n;o++) { z[o] += xi * w[o]; dz[o] += dxi * w[o]; }
          }
          if( !L.lng.empty() )
          {
            double m = 0.0, v = 0.0, dm = 0.0;
            for(int o=0;o<n;o++) { m += z[o]; dm += dz[o]; }
            m /= n; dm /= n;
            for(int o=0;o<n;o++) v += ( z[o] - m ) * ( z[o] - m );
            v /= n;
            const double s = 1.0 / std::sqrt( v + L.ln_eps );
            double mnd = 0.0;
            for(int o=0;o<n;o++) mnd += ( z[o] - m ) * s * dz[o];
            mnd /= n;
            for(int o=0;o<n;o++)
            {
              const double nv = ( z[o] - m ) * s;
              const double dn = s * ( dz[o] - dm - nv * mnd );
              z[o] = nv * L.lng[o] + L.lnb[o];
              dz[o] = dn * L.lng[o];
            }
          }
          if( L.act >= 0 ) for(int o=0;o<n;o++) { dz[o] *= L.cst * mace_dact( L.act, z[o] ); z[o] = L.cst * mace_act( L.act, z[o] ); }
          x.swap( z ); dx.swap( dz );
        }
        for(int c=0;c<G.ncol;c++)
        {
          double v = x[c], dv = dx[c];
          if( G.tanh_sq ) { const double t = std::tanh( v * v ); dv *= ( 1.0 - t * t ) * 2.0 * v; v = t; }
          if( !op.rb.apply_cutoff ) { dv = dv * cut + v * dcut; v *= cut; }
          R[ G.col + c ] = v; dR[ G.col + c ] = dv;
        }
      }
    }

    // tables of radial op o for the model elements in `present`; empty error string on success. Fails (and builds
    // nothing) when the tables would exceed max_bytes
    static inline std::string mace_build_spline( const MaceProgram& P, int o, const std::vector<int>& present, double tol, double rmin,
                                                 size_t max_bytes, MaceSplineTable& T )
    {
      const MaceOp& op = P.ops[o];
      const int ncol = P.values[op.out].width, nel = P.n_el();
      bool pair_dep = op.rb.transform != 0;
      for(const auto& G : op.groups) if( G.pair ) pair_dep = true;
      T = MaceSplineTable{};
      T.op = o; T.ncol = ncol; T.n_el = nel;
      T.tab_of.assign( size_t(nel) * nel, -1 );
      std::vector< std::pair<int,int> > pairs;
      if( present.empty() ) return "no element";
      if( pair_dep ) { for(int a : present) for(int b : present) { T.tab_of[ size_t(a) * nel + b ] = int( pairs.size() ); pairs.push_back( {a, b} ); } }
      else { for(int a : present) for(int b : present) T.tab_of[ size_t(a) * nel + b ] = 0; pairs.push_back( { present[0], present[0] } ); }
      T.ntab = int( pairs.size() );
      const int ntab = T.ntab;
      const double rmax = P.r_max;
      T.seg_len = rmax / T.kSeg; T.inv_seg_len = 1.0 / T.seg_len;
      const double rfloor = 1e-6;     // no basis evaluation at r = 0

      // exact values (and derivatives) of every table at a list of distances
      auto exact = [&](const std::vector<double>& rs, std::vector<double>& V, std::vector<double>& dV)
      {
        const size_t n = rs.size();
        V.resize( size_t(ntab) * n * ncol ); dV.resize( size_t(ntab) * n * ncol );
#       pragma omp parallel for schedule(dynamic, 4) collapse(2)
        for(int tb=0;tb<ntab;tb++) for(size_t k=0;k<n;k++)
        {
          const size_t at = ( size_t(tb) * n + k ) * ncol;
          mace_radial_jvp( op, std::max( rs[k], rfloor ), pairs[tb].first, pairs[tb].second, V.data() + at, dV.data() + at );
        }
      };

      // error measure of a sample: value error and derivative error over 0.1 Angstrom, relative to the column's largest
      // magnitude (r >= rmin)
      std::vector<double> cmax( size_t(ntab) * ncol, 0.0 );
      {
        const int ns = 1024;
        std::vector<double> rs, V, dV;
        for(int k=0;k<=ns;k++) { const double r = rmin + ( rmax - rmin ) * k / ns; if( r <= rmax ) rs.push_back( r ); }
        exact( rs, V, dV );
        for(int tb=0;tb<ntab;tb++) for(size_t k=0;k<rs.size();k++) for(int c=0;c<ncol;c++)
          cmax[ size_t(tb) * ncol + c ] = std::max( cmax[ size_t(tb) * ncol + c ], std::abs( V[ ( size_t(tb) * rs.size() + k ) * ncol + c ] ) );
        double gmax = 0.0;
        for(double v : cmax) gmax = std::max( gmax, v );
        for(double& v : cmax) v = std::max( v, 1e-6 * gmax );   // columns that are all but zero: not resolved further
      }

      // per segment: intervals doubled until the sampled error is within tol
      const int nmax = 1 << 14;
      std::vector< std::vector<double> > kv( T.kSeg ), kd( T.kSeg );   // knot values / derivatives [ntab][n+1][ncol]
      for(int s=0;s<T.kSeg;s++)
      {
        const double r0 = s * T.seg_len, r1 = ( s + 1 ) * T.seg_len;
        int n = 1;
        for(;;)
        {
          const double h = ( r1 - r0 ) / n;
          std::vector<double> rk( n + 1 );
          for(int k=0;k<=n;k++) rk[k] = r0 + k * h;
          exact( rk, kv[s], kd[s] );
          double e = 0.0;
          if( r1 > rmin && n < nmax )
          {
            std::vector<double> rt; std::vector<int> it; std::vector<double> tt;
            for(int k=0;k<n;k++) for(int q=1;q<=3;q++) { const double r = rk[k] + 0.25 * q * h; if( r >= rmin ) { rt.push_back( r ); it.push_back( k ); tt.push_back( 0.25 * q ); } }
            if( !rt.empty() )
            {
              std::vector<double> V, dV;
              exact( rt, V, dV );
              const size_t m = rt.size(), n1 = size_t(n) + 1;
              for(int tb=0;tb<ntab;tb++) for(size_t j=0;j<m;j++)
              {
                const int k = it[j]; const double t = tt[j];
                const double* y0 = kv[s].data() + ( size_t(tb) * n1 + k ) * ncol;
                const double* y1 = y0 + ncol;
                const double* d0 = kd[s].data() + ( size_t(tb) * n1 + k ) * ncol;
                const double* d1 = d0 + ncol;
                const double* ve = V.data() + ( size_t(tb) * m + j ) * ncol;
                const double* de = dV.data() + ( size_t(tb) * m + j ) * ncol;
                for(int c=0;c<ncol;c++)
                {
                  const double cm = cmax[ size_t(tb) * ncol + c ];
                  if( cm <= 0.0 ) continue;
                  double A, B, C, D;
                  mace_hermite( y0[c], y1[c], d0[c], d1[c], h, &A, &B, &C, &D );
                  const double ev = std::abs( A + t * ( B + t * ( C + t * D ) ) - ve[c] );
                  const double ed = 0.1 * std::abs( ( B + t * ( 2.0 * C + 3.0 * t * D ) ) / h - de[c] );
                  e = std::max( e, std::max( ev, ed ) / cm );
                }
              }
            }
          }
          if( e <= tol || n >= nmax || r1 <= rmin ) { T.err = std::max( T.err, e ); break; }
          n *= 2;
        }
        T.seg_n[s] = n; T.seg_inv_h[s] = n / ( r1 - r0 );
        T.seg_start[s+1] = T.seg_start[s] + n;
        const size_t need = size_t( T.seg_start[s+1] ) * ntab * 4 * ncol * sizeof(double);
        if( need > max_bytes )
        {
          std::ostringstream m;
          m << "radial tables need more than " << max_bytes / 1e6 << " MB (" << ntab << " table(s) of " << ncol << " columns, segment " << s << " of " << T.kSeg << ")";
          T = MaceSplineTable{};
          return m.str();
        }
      }
      T.n_int = T.seg_start[T.kSeg];

      // coefficients
      T.coef.resize( size_t(ntab) * T.n_int * 4 * ncol );
      for(int s=0;s<T.kSeg;s++)
      {
        const int n = T.seg_n[s]; const size_t n1 = size_t(n) + 1;
        const double h = T.seg_len / n;
#       pragma omp parallel for schedule(static) collapse(2)
        for(int tb=0;tb<ntab;tb++) for(int k=0;k<n;k++)
        {
          const double* y0 = kv[s].data() + ( size_t(tb) * n1 + k ) * ncol;
          const double* d0 = kd[s].data() + ( size_t(tb) * n1 + k ) * ncol;
          double* row = T.coef.data() + ( size_t(tb) * T.n_int + T.seg_start[s] + k ) * 4 * size_t(ncol);
          for(int c=0;c<ncol;c++) mace_hermite( y0[c], y0[ncol+c], d0[c], d0[ncol+c], h, row + c, row + ncol + c, row + 2 * ncol + c, row + 3 * ncol + c );
        }
      }
      return std::string();
    }

    static inline std::string mace_build_splines( const MaceProgram& P, const std::vector<int>& present, double tol, double rmin, size_t max_bytes, MaceSpline& S )
    {
      S = MaceSpline{};
      S.table_of_op.assign( P.ops.size(), -1 );
      size_t used = 0;
      for(size_t o=0;o<P.ops.size();o++)
      {
        if( P.ops[o].kind != MACE_RADIAL ) continue;
        MaceSplineTable T;
        const std::string e = mace_build_spline( P, int(o), present, tol, rmin, max_bytes > used ? max_bytes - used : 0, T );
        if( !e.empty() ) { S = MaceSpline{}; return e; }
        used += T.bytes();
        S.table_of_op[o] = int( S.tables.size() );
        S.tables.push_back( std::move( T ) );
      }
      return std::string();
    }

  }
}

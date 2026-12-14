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

// Non-negative matrix factorisation X (m x n) ~ W (m x k) H (k x n): random initialisation and coordinate descent
// (Frobenius loss, no regularisation), identical to scikit-learn NMF(init='random', solver='cd') with numpy's legacy
// RandomState(seed), so that results match the 3_nmf_concentrations.py analysis script.
// nnls(): Lawson-Hanson non-negative least squares for small k (projection on a fixed basis), host and device.

#include <onika/cuda/cuda.h>

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

namespace exaStamp
{
  namespace nmf
  {
    // numpy.random.RandomState(seed).standard_normal()
    struct NumpyLegacyNormal
    {
      std::mt19937 mt;
      bool has_gauss = false;
      double gauss = 0.0;
      explicit NumpyLegacyNormal( uint32_t seed ) : mt( seed ) {}
      inline double next_double()
      {
        const uint32_t a = mt() >> 5, b = mt() >> 6;
        return ( a * 67108864.0 + b ) / 9007199254740992.0;
      }
      inline double operator () ()
      {
        if( has_gauss ) { has_gauss = false; const double t = gauss; gauss = 0.0; return t; }
        double x1, x2, r2;
        do
        {
          x1 = 2.0 * next_double() - 1.0;
          x2 = 2.0 * next_double() - 1.0;
          r2 = x1 * x1 + x2 * x2;
        } while( r2 >= 1.0 || r2 == 0.0 );
        const double f = std::sqrt( -2.0 * std::log( r2 ) / r2 );
        gauss = f * x1; has_gauss = true;
        return f * x2;
      }
    };

    // row major dense matrix
    struct Matrix
    {
      size_t rows = 0, cols = 0;
      std::vector<double> a;
      Matrix() = default;
      Matrix( size_t r, size_t c, double v = 0.0 ) : rows(r), cols(c), a( r * c, v ) {}
      inline double& operator () ( size_t i, size_t j ) { return a[ i * cols + j ]; }
      inline double operator () ( size_t i, size_t j ) const { return a[ i * cols + j ]; }
    };

    struct NMFResult
    {
      Matrix W;          // m x k
      Matrix H;          // k x n
      int n_iter = 0;
    };

    // sklearn _initialize_nmf(init='random')
    static inline void random_init( const Matrix& X, int k, uint32_t seed, Matrix& W, Matrix& H )
    {
      double mean = 0.0;
      for(double v : X.a) mean += v;
      mean /= double( X.a.size() );
      const double avg = std::sqrt( mean / k );
      NumpyLegacyNormal rng( seed );
      H = Matrix( k, X.cols );
      for(auto& v : H.a) v = std::fabs( avg * rng() );
      W = Matrix( X.rows, k );
      for(auto& v : W.a) v = std::fabs( avg * rng() );
    }

    // sklearn _update_coordinate_descent(X, W, Ht): one pass over the coordinates of W, returns the violation
    // X: m x n, W: m x k, Ht: n x k
    static inline double update_cd( const Matrix& X, Matrix& W, const Matrix& Ht )
    {
      const size_t m = X.rows, n = X.cols, k = W.cols;
      std::vector<double> HHt( k * k, 0.0 ), XHt( m * k, 0.0 );
      for(size_t a=0;a<k;a++) for(size_t b=0;b<k;b++) { double s = 0.0; for(size_t j=0;j<n;j++) s += Ht(j,a) * Ht(j,b); HHt[a*k+b] = s; }
      for(size_t i=0;i<m;i++) for(size_t t=0;t<k;t++) { double s = 0.0; for(size_t j=0;j<n;j++) s += X(i,j) * Ht(j,t); XHt[i*k+t] = s; }
      double violation = 0.0;
      for(size_t t=0;t<k;t++)
      {
        const double hess = HHt[t*k+t];
        for(size_t i=0;i<m;i++)
        {
          double grad = -XHt[i*k+t];
          for(size_t r=0;r<k;r++) grad += HHt[t*k+r] * W(i,r);
          const double pg = ( W(i,t) == 0.0 ) ? std::min( 0.0, grad ) : grad;
          violation += std::fabs( pg );
          if( hess != 0.0 ) W(i,t) = std::max( W(i,t) - grad / hess, 0.0 );
        }
      }
      return violation;
    }

    static inline Matrix transpose( const Matrix& A )
    {
      Matrix T( A.cols, A.rows );
      for(size_t i=0;i<A.rows;i++) for(size_t j=0;j<A.cols;j++) T(j,i) = A(i,j);
      return T;
    }

    // sklearn _fit_coordinate_descent
    static inline NMFResult fit( const Matrix& X, int k, uint32_t seed = 0, int max_iter = 200, double tol = 1e-4 )
    {
      NMFResult res;
      Matrix H;
      random_init( X, k, seed, res.W, H );
      Matrix Ht = transpose( H );
      const Matrix Xt = transpose( X );
      double violation_init = 0.0;
      int it = 1;
      for(it=1; it<=max_iter; it++)
      {
        double violation = update_cd( X, res.W, Ht );
        violation += update_cd( Xt, Ht, res.W );
        if( it == 1 ) violation_init = violation;
        if( violation_init == 0.0 ) break;
        if( violation / violation_init <= tol ) break;
      }
      res.n_iter = std::min( it, max_iter );
      res.H = transpose( Ht );
      return res;
    }

    // 3_nmf_concentrations.py nmf_concentrations(): W * rowsum(H), normalised per frame, components sorted by the
    // frame of their maximum (stable). Also returns the matching basis, rows of H normalised to 1, same order.
    static inline void concentrations( const NMFResult& r, Matrix& C, Matrix& basis )
    {
      const size_t m = r.W.rows, k = r.W.cols, n = r.H.cols;
      std::vector<double> sumcomp( k, 0.0 );
      for(size_t c=0;c<k;c++) for(size_t j=0;j<n;j++) sumcomp[c] += r.H(c,j);
      Matrix Wn( m, k );
      for(size_t i=0;i<m;i++)
      {
        double s = 0.0;
        for(size_t c=0;c<k;c++) { Wn(i,c) = r.W(i,c) * sumcomp[c]; s += Wn(i,c); }
        for(size_t c=0;c<k;c++) Wn(i,c) = ( s > 0.0 ) ? Wn(i,c) / s : 0.0;
      }
      std::vector<size_t> amax( k, 0 ), order( k );
      for(size_t c=0;c<k;c++) for(size_t i=1;i<m;i++) if( Wn(i,c) > Wn(amax[c],c) ) amax[c] = i;
      for(size_t c=0;c<k;c++) order[c] = c;
      std::stable_sort( order.begin(), order.end(), [&](size_t a, size_t b){ return amax[a] < amax[b]; } );
      C = Matrix( m, k );
      basis = Matrix( k, n );
      for(size_t c=0;c<k;c++)
      {
        const size_t o = order[c];
        for(size_t i=0;i<m;i++) C(i,c) = Wn(i,o);
        for(size_t j=0;j<n;j++) basis(c,j) = ( sumcomp[o] > 0.0 ) ? r.H(o,j) / sumcomp[o] : 0.0;
      }
    }

    // basis file: "env C1 .. Ck" header, then one line per environment "label b_1 .. b_k" (rows of H normalised to 1)
    static inline void write_basis_file( const std::string& fname, const std::vector<std::string>& labels, const Matrix& basis )
    {
      FILE* fp = std::fopen( fname.c_str(), "w" );
      if( fp == nullptr ) return;
      std::fprintf( fp, "env" );
      for(size_t c=0;c<basis.rows;c++) std::fprintf( fp, " C%zu", c+1 );
      std::fprintf( fp, "\n" );
      for(size_t j=0;j<basis.cols;j++)
      {
        std::fprintf( fp, "%s", labels[j].c_str() );
        for(size_t c=0;c<basis.rows;c++) std::fprintf( fp, " %.17g", basis(c,j) );
        std::fprintf( fp, "\n" );
      }
      std::fclose( fp );
    }

    static inline bool read_basis_file( const std::string& fname, std::vector<std::string>& labels, Matrix& basis )
    {
      std::ifstream in( fname );
      if( ! in ) return false;
      std::string line, w;
      if( ! std::getline( in, line ) ) return false;
      std::istringstream hs( line );
      hs >> w;
      if( w != "env" ) return false;
      size_t k = 0;
      while( hs >> w ) ++ k;
      labels.clear();
      std::vector<double> v;
      while( std::getline( in, line ) )
      {
        std::istringstream ls( line );
        if( ! ( ls >> w ) ) continue;
        labels.push_back( w );
        for(size_t c=0;c<k;c++) { double x = 0.0; ls >> x; v.push_back( x ); }
      }
      basis = Matrix( k, labels.size() );
      for(size_t j=0;j<labels.size();j++) for(size_t c=0;c<k;c++) basis(c,j) = v[j*k+c];
      return true;
    }

    // ---------------- non-negative least squares on a small basis (host and device) ----------------

    static constexpr int kMaxComp = 8;

    // solves G_PP z_P = c_P (P = active indices, np of them) by Gaussian elimination with partial pivoting
    ONIKA_HOST_DEVICE_FUNC inline void nnls_solve_passive( const double* G, const double* c, int k, const int* P, int np, double* z )
    {
      double A[kMaxComp][kMaxComp+1];
      for(int a=0;a<np;a++) { for(int b=0;b<np;b++) A[a][b] = G[ P[a]*k + P[b] ]; A[a][np] = c[ P[a] ]; }
      for(int col=0;col<np;col++)
      {
        int piv = col;
        for(int r=col+1;r<np;r++) if( fabs( A[r][col] ) > fabs( A[piv][col] ) ) piv = r;
        if( piv != col ) for(int b=0;b<=np;b++) { const double t = A[col][b]; A[col][b] = A[piv][b]; A[piv][b] = t; }
        const double d = A[col][col];
        if( d == 0.0 ) continue;
        for(int r=col+1;r<np;r++) { const double f = A[r][col] / d; for(int b=col;b<=np;b++) A[r][b] -= f * A[col][b]; }
      }
      for(int r=np-1;r>=0;r--)
      {
        double s = A[r][np];
        for(int b=r+1;b<np;b++) s -= A[r][b] * z[ P[b] ];
        z[ P[r] ] = ( A[r][r] != 0.0 ) ? s / A[r][r] : 0.0;
      }
    }

    // min |A w - x|^2, w >= 0, given G = A^T A (k x k) and c = A^T x (Lawson-Hanson, Gram form). w: k values.
    ONIKA_HOST_DEVICE_FUNC inline void nnls( const double* G, const double* c, int k, double* w )
    {
      bool inP[kMaxComp]; int P[kMaxComp]; int np = 0;
      double z[kMaxComp], grad[kMaxComp];
      double cmax = 0.0;
      for(int j=0;j<k;j++) { w[j] = 0.0; inP[j] = false; cmax = fmax( cmax, fabs( c[j] ) ); }
      const double eps = 1e-12 * ( cmax > 0.0 ? cmax : 1.0 );
      for(int outer=0; outer<3*kMaxComp; outer++)
      {
        for(int j=0;j<k;j++) { double s = c[j]; for(int l=0;l<k;l++) s -= G[j*k+l] * w[l]; grad[j] = s; }
        int jmax = -1; double gmax = eps;
        for(int j=0;j<k;j++) if( !inP[j] && grad[j] > gmax ) { gmax = grad[j]; jmax = j; }
        if( jmax < 0 ) break;
        inP[jmax] = true; P[np++] = jmax;
        for(int inner=0; inner<3*kMaxComp; inner++)
        {
          for(int j=0;j<k;j++) z[j] = 0.0;
          nnls_solve_passive( G, c, k, P, np, z );
          bool feasible = true;
          for(int a=0;a<np;a++) if( z[P[a]] <= 0.0 ) { feasible = false; break; }
          if( feasible ) break;
          double alpha = 1.0;
          for(int a=0;a<np;a++) { const int j = P[a]; if( z[j] <= 0.0 ) { const double d = w[j] - z[j]; if( d > 0.0 ) alpha = fmin( alpha, w[j] / d ); } }
          for(int a=0;a<np;a++) { const int j = P[a]; w[j] += alpha * ( z[j] - w[j] ); }
          int np2 = 0;
          for(int a=0;a<np;a++) { const int j = P[a]; if( w[j] > eps * 1e-6 && z[j] > 0.0 ) P[np2++] = j; else { inP[j] = false; w[j] = 0.0; } }
          np = np2;
          if( np == 0 ) break;
        }
        for(int j=0;j<k;j++) w[j] = inP[j] ? z[j] : 0.0;
      }
    }
  }
}

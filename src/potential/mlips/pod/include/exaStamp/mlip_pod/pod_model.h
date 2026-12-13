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

// Reader of POD models (parameter and coefficient files of the POD fitting code) into the flat tables of the native kernels (pod_kernels.h).
//   parameter file  : "keyword value" lines ("species A B ...", "pbc x y z"), '#' starts a comment
//   coefficient file: a header "label ncoeff nproj ncent", then the ncoeff coefficients, the nproj entries of the
//                     projection matrices and the ncent centroid coordinates, whitespace separated
// The tables built here:
//   Phi       the orthogonal radial basis: principal directions of the raw radial functions sampled on 2000 evenly
//             spaced distances in [rin, rcut], by decreasing variance, each scaled to a unit L2 norm (trapezoids) on
//             the samples, oriented so that its diagonal entry is positive
//   monomials u^a v^b w^c by degree n = a+b+c, then c ascending, then b ascending; weight n! / (a! b! c!)
//   4-body    for each degree D, the full contractions of three symmetric tensors of ranks l1 >= l2 >= l3,
//             l1+l2+l3 = 2D, l1 <= l2+l3, ordered by l3 ascending then l1 descending; a contraction is a sum of
//             products of three monomials with integer multiplicities
//   products  pairs (left, right) of 3- or 4-body descriptors with right >= left in their angular-radial index and
//             element combination, angular degrees summing to at most P, radial indices summing below nrbf

#include <exaStamp/mlip_pod/pod_kernels.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace exaStamp
{
  namespace mlip_pod
  {
    struct PodModel
    {
      std::vector<std::string> species;
      double rin = 0.5, rcut = 5.0, fade_mu = 0.0, fade_delta = 0.0;
      bool scaled_lj = false;
      int n_clusters = 1, n_components = 1;
      int n_bessel = 4, n_inverse = 8, onebody = 1;
      int n_radial_2b = 8, n_radial_3b = 6, n_radial_4b = 4, n_radial_33 = 0, n_radial_34 = 0, n_radial_44 = 0;
      int degree_3b = 4, degree_4b = 3, degree_33 = 0, degree_34 = 0, degree_44 = 0;
      std::vector<std::string> unknown;   // keywords of the parameter file this reader does not use
      std::vector<double> coeff, pca_proj, cluster_centroids;
    };

    namespace pod_reader
    {
      inline std::vector<std::string> words( const std::string& line )
      {
        std::istringstream is( line.substr( 0, line.find('#') ) );
        std::vector<std::string> w;
        for(std::string s; is >> s; ) w.push_back( s );
        return w;
      }

      inline int to_int( const std::string& key, const std::string& s )
      {
        size_t n = 0;
        int v = 0;
        try { v = std::stoi( s, &n ); } catch( ... ) { n = 0; }
        if( n != s.size() ) throw std::runtime_error( "POD parameter file: '" + key + "' expects an integer, got '" + s + "'" );
        return v;
      }

      inline double to_double( const std::string& key, const std::string& s )
      {
        size_t n = 0;
        double v = 0.0;
        try { v = std::stod( s, &n ); } catch( ... ) { n = 0; }
        if( n != s.size() ) throw std::runtime_error( "POD file: '" + key + "' expects a number, got '" + s + "'" );
        return v;
      }

      inline long factorial( int n ) { long f = 1; for(int k=2;k<=n;k++) f *= k; return f; }

      // symmetric eigendecomposition by cyclic Jacobi rotations: a (n x n, row-major) is destroyed, w the
      // eigenvalues, v[i*n+k] component i of eigenvector k
      inline void jacobi_eigen( int n, std::vector<double>& a, std::vector<double>& w, std::vector<double>& v )
      {
        v.assign( size_t(n) * n, 0.0 );
        for(int i=0;i<n;i++) v[i*n+i] = 1.0;
        double norm = 0.0;
        for(double x : a) norm += x * x;
        for(int sweep=0;sweep<100;sweep++)
        {
          double off = 0.0;
          for(int p=0;p<n;p++) for(int q=p+1;q<n;q++) off += a[p*n+q] * a[p*n+q];
          if( off <= 1e-34 * norm ) break;
          for(int p=0;p<n;p++) for(int q=p+1;q<n;q++)
          {
            const double apq = a[p*n+q];
            if( apq == 0.0 ) continue;
            const double theta = ( a[q*n+q] - a[p*n+p] ) / ( 2.0 * apq );
            const double tn = ( theta >= 0.0 ? 1.0 : -1.0 ) / ( std::fabs( theta ) + std::sqrt( theta * theta + 1.0 ) );
            const double c = 1.0 / std::sqrt( tn * tn + 1.0 ), s = tn * c;
            for(int k=0;k<n;k++)
            {
              const double akp = a[k*n+p], akq = a[k*n+q];
              a[k*n+p] = c * akp - s * akq;
              a[k*n+q] = s * akp + c * akq;
            }
            for(int k=0;k<n;k++)
            {
              const double apk = a[p*n+k], aqk = a[q*n+k];
              a[p*n+k] = c * apk - s * aqk;
              a[q*n+k] = s * apk + c * aqk;
            }
            for(int k=0;k<n;k++)
            {
              const double vkp = v[k*n+p], vkq = v[k*n+q];
              v[k*n+p] = c * vkp - s * vkq;
              v[k*n+q] = s * vkp + c * vkq;
            }
          }
        }
        w.resize( n );
        for(int i=0;i<n;i++) w[i] = a[i*n+i];
      }

      // the selected products of two descriptor families (see the header comment); dabf: angular degree of each
      // angular function
      inline std::vector<int> products( const std::vector<int>& dabf1, int nabf1, int nrbf1, int nebf1,
                                        const std::vector<int>& dabf2, int nabf2, int n_radial_2b, int nebf2, int pmax, int nrbf_max )
      {
        std::vector<int> x;
        for(int i1=0;i1<nebf1;i1++) for(int j1=0;j1<nrbf1;j1++) for(int k1=0;k1<nabf1;k1++)
        {
          const int m1 = k1 + j1 * nabf1;
          for(int i2=0;i2<nebf2;i2++) for(int j2=0;j2<n_radial_2b;j2++) for(int k2=0;k2<nabf2;k2++)
          {
            const int m2 = k2 + j2 * nabf2;
            if( m2 >= m1 && i2 >= i1 && dabf1[k1] + dabf2[k2] <= pmax && j1 + j2 < nrbf_max )
            {
              x.push_back( m1 + i1 * nabf1 * nrbf1 );
              x.push_back( m2 + i2 * nabf2 * n_radial_2b );
            }
          }
        }
        return x;
      }
    }

    inline PodModel read_pod_param( const std::string& path )
    {
      using namespace pod_reader;
      std::ifstream in( path );
      if( !in ) throw std::runtime_error( "cannot open POD parameter file '" + path + "'" );
      PodModel M;
      const std::map<std::string, int*> ints = {
        { "number_of_environment_clusters", &M.n_clusters }, { "number_of_principal_components", &M.n_components },
        { "bessel_polynomial_degree", &M.n_bessel }, { "inverse_polynomial_degree", &M.n_inverse }, { "onebody", &M.onebody },
        { "twobody_number_radial_basis_functions", &M.n_radial_2b }, { "threebody_number_radial_basis_functions", &M.n_radial_3b },
        { "fourbody_number_radial_basis_functions", &M.n_radial_4b }, { "fivebody_number_radial_basis_functions", &M.n_radial_33 },
        { "sixbody_number_radial_basis_functions", &M.n_radial_34 }, { "sevenbody_number_radial_basis_functions", &M.n_radial_44 },
        { "threebody_angular_degree", &M.degree_3b }, { "fourbody_angular_degree", &M.degree_4b }, { "fivebody_angular_degree", &M.degree_33 },
        { "sixbody_angular_degree", &M.degree_34 }, { "sevenbody_angular_degree", &M.degree_44 } };
      const std::map<std::string, double*> reals = { { "rin", &M.rin }, { "rcut", &M.rcut }, { "fadein_mu", &M.fade_mu }, { "fadein_delta", &M.fade_delta } };
      for(std::string line; std::getline( in, line ); )
      {
        const std::vector<std::string> w = words( line );
        if( w.empty() ) continue;
        const std::string& key = w[0];
        if( key == "species" ) { M.species.assign( w.begin() + 1, w.end() ); continue; }
        if( key == "pbc" )
        {
          if( w.size() != 4 ) throw std::runtime_error( "POD parameter file: 'pbc' expects 3 values" );
          continue;   // periodicity comes from the domain
        }
        if( w.size() != 2 ) throw std::runtime_error( "POD parameter file: '" + key + "' expects 1 value" );
        if( auto it = ints.find( key ); it != ints.end() ) *it->second = to_int( key, w[1] );
        else if( auto it = reals.find( key ); it != reals.end() ) *it->second = to_double( key, w[1] );
        else if( key == "use_scaled_lj" ) M.scaled_lj = to_int( key, w[1] ) != 0;
        else M.unknown.push_back( key );
      }
      if( M.species.empty() ) throw std::runtime_error( "POD parameter file '" + path + "': no species line" );
      return M;
    }

    // coefficient file: header label ncoeff nproj ncent, then the values
    inline void read_pod_coeff( const std::string& path, PodModel& M )
    {
      using namespace pod_reader;
      std::ifstream in( path );
      if( !in ) throw std::runtime_error( "cannot open POD coefficient file '" + path + "'" );
      std::vector<std::string> header;
      for(std::string line; header.empty() && std::getline( in, line ); ) header = words( line );
      if( header.size() != 4 ) throw std::runtime_error( "POD coefficient file '" + path + "': the first line must be 'label ncoeff nproj ncent'" );
      const int n[3] = { to_int( "ncoeff", header[1] ), to_int( "nproj", header[2] ), to_int( "ncent", header[3] ) };
      std::vector<double>* dst[3] = { &M.coeff, &M.pca_proj, &M.cluster_centroids };
      const char* what[3] = { "coefficients", "projection matrix", "centroids" };
      std::string tok;
      for(int b=0;b<3;b++)
      {
        dst[b]->resize( std::max( n[b], 0 ) );
        for(int k=0;k<n[b];k++)
        {
          if( !( in >> tok ) ) throw std::runtime_error( std::string("POD coefficient file '") + path + "': end of file in the " + what[b] );
          (*dst[b])[k] = to_double( what[b], tok );
        }
      }
    }

    // flat tables of the kernels; checks the parameters and the coefficient counts
    inline void build_pod_tables( const PodModel& M, PodTables& T )
    {
      using namespace pod_reader;
      auto fail = []( const std::string& s ) { throw std::runtime_error( "POD: " + s ); };
      const int ne = int( M.species.size() );
      if( M.n_radial_3b < M.n_radial_4b ) fail( "fourbody_number_radial_basis_functions must be <= threebody_number_radial_basis_functions" );
      if( M.n_radial_4b < M.n_radial_33 || M.n_radial_4b < M.n_radial_34 || M.n_radial_4b < M.n_radial_44 ) fail( "five/six/sevenbody_number_radial_basis_functions must be <= fourbody_number_radial_basis_functions" );
      if( M.degree_3b < M.degree_4b ) fail( "fourbody_angular_degree must be <= threebody_angular_degree" );
      if( M.degree_4b < M.degree_33 || M.degree_4b < M.degree_34 || M.degree_4b < M.degree_44 ) fail( "five/six/sevenbody_angular_degree must be <= fourbody_angular_degree" );
      if( M.degree_3b > 12 ) fail( "threebody_angular_degree must be <= 12" );
      if( M.degree_4b > 6 ) fail( "fourbody_angular_degree must be <= 6" );
      if( M.degree_3b < 0 || M.degree_4b < 0 || M.degree_33 < 0 || M.degree_34 < 0 || M.degree_44 < 0 ) fail( "negative angular degree" );
      if( M.n_radial_2b < 0 || M.n_radial_33 < 0 || M.n_radial_34 < 0 || M.n_radial_44 < 0 ) fail( "negative number of radial basis functions" );
      if( M.n_bessel < 0 || M.n_inverse < 0 ) fail( "negative Bessel or inverse polynomial degree" );
      if( !( M.rcut > M.rin ) ) fail( "rcut must be > rin" );
      if( M.n_clusters < 1 ) fail( "number_of_environment_clusters must be >= 1" );
      if( M.n_clusters > kPodMaxClusters ) fail( "number_of_environment_clusters must be <= " + std::to_string( kPodMaxClusters ) );
      if( M.n_clusters > 1 && ( M.n_components < 1 || M.n_components > kPodMaxComponents ) ) fail( "number_of_principal_components must be in [1, " + std::to_string( kPodMaxComponents ) + "]" );
      const int n_raw = kPodNumBessel * M.n_bessel + M.n_inverse;
      if( n_raw < 1 || n_raw > kPodMaxRaw ) fail( "Bessel and inverse polynomial degrees give " + std::to_string( n_raw ) + " raw radial functions, at most " + std::to_string( kPodMaxRaw ) );
      const int n_radial_max = std::max( { M.n_radial_2b, M.n_radial_3b, M.n_radial_4b, M.n_radial_33, M.n_radial_34, M.n_radial_44 } );
      if( n_radial_max > n_raw ) fail( "more radial basis functions (" + std::to_string( n_radial_max ) + ") than raw radial functions (" + std::to_string( n_raw ) + ")" );
      if( n_radial_max > kPodMaxRadial ) fail( "at most " + std::to_string( kPodMaxRadial ) + " radial basis functions" );

      T.ne = ne;
      T.n_bessel = M.n_bessel;
      T.n_inverse = M.n_inverse;
      T.n_raw = n_raw;
      T.n_radial_max = n_radial_max;
      T.n_radial_2b = M.n_radial_2b;
      T.n_radial_3b = M.n_radial_3b;
      T.n_radial_4b = M.n_radial_4b;
      T.rin = M.rin;
      T.rcut = M.rcut;
      T.scale_lj = M.scaled_lj ? M.rin : 1.0;
      T.fade_mu = M.fade_mu;
      T.fade_delta = M.fade_delta;

      // Phi
      {
        const int N = 2000;
        std::vector<double> x( N ), S( size_t(N) * n_raw ), g( n_raw );
        PodView v{};
        v.n_bessel = M.n_bessel; v.n_inverse = M.n_inverse; v.rin = M.rin; v.rcut = M.rcut;
        v.scale_lj = T.scale_lj; v.fade_mu = M.fade_mu; v.fade_delta = M.fade_delta;
        for(int j=0;j<kPodNumBessel;j++) v.alpha[j] = T.alpha[j];
        for(int i=0;i<N;i++)
        {
          x[i] = ( M.rin + 1e-6 ) + ( M.rcut - M.rin - 1e-6 ) * ( i * 1.0 / ( N - 1 ) );
          pod_onika::raw_radial<false>( v, x[i], g.data(), nullptr );
          for(int s=0;s<n_raw;s++) S[ size_t(i) * n_raw + s ] = g[s];
        }
        std::vector<double> a( size_t(n_raw) * n_raw, 0.0 ), w, V;
        for(int p=0;p<n_raw;p++) for(int q=0;q<n_raw;q++)
        {
          double sum = 0.0;
          for(int i=0;i<N;i++) sum += S[ size_t(i) * n_raw + p ] * S[ size_t(i) * n_raw + q ];
          a[p*n_raw+q] = sum / N;
        }
        jacobi_eigen( n_raw, a, w, V );
        std::vector<int> order( n_raw );
        for(int k=0;k<n_raw;k++) order[k] = k;
        std::stable_sort( order.begin(), order.end(), [&]( int l, int r ) { return w[l] > w[r]; } );
        T.radial_eigvec.assign( size_t(n_radial_max) * n_raw, 0.0 );
        for(int m=0;m<n_radial_max;m++)
        {
          std::vector<double> col( n_raw );
          for(int s=0;s<n_raw;s++) col[s] = V[ s * n_raw + order[m] ];
          double area = 0.0, qprev = 0.0;
          for(int i=0;i<N;i++)
          {
            double q = 0.0;
            for(int s=0;s<n_raw;s++) q += S[ size_t(i) * n_raw + s ] * col[s];
            if( i > 0 ) area += 0.5 * ( x[i] - x[i-1] ) * ( qprev * qprev + q * q );
            qprev = q;
          }
          const double sc = ( col[m] < 0.0 ? -1.0 : 1.0 ) / std::sqrt( area );
          for(int s=0;s<n_raw;s++) T.radial_eigvec[ size_t(m) * n_raw + s ] = col[s] * sc;
        }
      }

      // monomials of degree <= degree_3b (the 4-body functions use those of degree <= P4 <= degree_3b)
      const int n_degree_3b = M.degree_3b + 1;
      T.n_degree_3b = M.n_radial_3b > 0 ? n_degree_3b : 0;
      std::map<std::vector<int>, int> mono_index;
      T.mono.clear(); T.mono_weight.clear(); T.degree_mono_first.clear();
      for(int n=0;n<=M.degree_3b;n++)
      {
        T.degree_mono_first.push_back( int( T.mono_weight.size() ) );
        for(int c=0;c<=n;c++) for(int b=0;b<=n-c;b++)
        {
          const int a = n - b - c;
          mono_index[ { a, b, c } ] = int( T.mono_weight.size() );
          T.mono.push_back( a ); T.mono.push_back( b ); T.mono.push_back( c );
          T.mono_weight.push_back( double( factorial( n ) / ( factorial( a ) * factorial( b ) * factorial( c ) ) ) );
        }
      }
      T.degree_mono_first.push_back( int( T.mono_weight.size() ) );
      T.n_mono = int( T.mono_weight.size() );

      // 4-body: contractions of three symmetric tensors; ranks l1 >= l2 >= l3, k12 = (l1+l2-l3)/2 indices shared
      // by tensors 1 and 2, etc. Enumerating the shared index values gives the monomials of the three tensors.
      std::vector<int> dabf4;
      T.func4_term_first.clear(); T.term4_monos.clear(); T.term4_weight.clear();
      if( M.n_radial_4b > 0 )
      {
        for(int D=0;D<=M.degree_4b;D++)
        {
          std::vector<std::vector<int>> ls;
          for(int l1=2*D;l1>=0;l1--) for(int l2=l1;l2>=0;l2--)
          {
            const int l3 = 2 * D - l1 - l2;
            if( l3 < 0 || l3 > l2 || l1 > l2 + l3 ) continue;
            ls.push_back( { l1, l2, l3 } );
          }
          std::stable_sort( ls.begin(), ls.end(), []( const std::vector<int>& l, const std::vector<int>& r ) { return l[2] != r[2] ? l[2] < r[2] : l[0] > r[0]; } );
          for(const auto& l : ls)
          {
            const int k12 = ( l[0] + l[1] - l[2] ) / 2, k13 = ( l[0] + l[2] - l[1] ) / 2, k23 = ( l[1] + l[2] - l[0] ) / 2;
            const int ksum = k12 + k13 + k23;
            std::map<std::vector<int>, long> terms;
            long ncomb = 1;
            for(int k=0;k<ksum;k++) ncomb *= 3;
            for(long code=0;code<ncomb;code++)
            {
              int e[3][3] = { { 0, 0, 0 }, { 0, 0, 0 }, { 0, 0, 0 } };
              long cc = code;
              for(int k=0;k<ksum;k++, cc/=3)
              {
                const int ax = int( cc % 3 );
                const int t1 = k < k12 ? 0 : ( k < k12 + k13 ? 0 : 1 );
                const int t2 = k < k12 ? 1 : 2;
                e[t1][ax]++; e[t2][ax]++;
              }
              std::vector<int> key( 3 );
              for(int t=0;t<3;t++) key[t] = mono_index.at( { e[t][0], e[t][1], e[t][2] } );
              terms[key]++;
            }
            T.func4_term_first.push_back( int( T.term4_weight.size() ) );
            for(const auto& [key, cnt] : terms)
            {
              for(int t=0;t<3;t++) T.term4_monos.push_back( key[t] );
              T.term4_weight.push_back( double( cnt ) );
            }
            dabf4.push_back( D );
          }
        }
        T.func4_term_first.push_back( int( T.term4_weight.size() ) );
      }
      T.n_angular_4b = int( dabf4.size() );
      T.n_term4 = int( T.term4_weight.size() );

      // descriptor counts and products
      const int e3 = ne * ( ne + 1 ) / 2, e4 = ne * ( ne + 1 ) * ( ne + 2 ) / 6;
      T.n_desc_1b = M.onebody != 0 ? 1 : 0;
      T.n_desc_2b = M.n_radial_2b * ne;
      T.n_desc_3b = T.n_degree_3b * M.n_radial_3b * e3;
      T.n_desc_4b = T.n_angular_4b * M.n_radial_4b * e4;
      std::vector<int> dabf3( n_degree_3b );
      for(int k=0;k<n_degree_3b;k++) dabf3[k] = k;
      auto set_products = [&]( onika::memory::CudaMMVector<int>& dst, int& nl, const std::vector<int>& x ) { dst.assign( x.begin(), x.end() ); nl = int( x.size() / 2 ); };
      std::vector<int> none;
      set_products( T.prod_33, T.n_desc_33, M.n_radial_33 > 0 && T.n_desc_3b > 0 ? products( dabf3, T.n_degree_3b, M.n_radial_3b, e3, dabf3, T.n_degree_3b, M.n_radial_3b, e3, M.degree_33, M.n_radial_33 ) : none );
      set_products( T.prod_34, T.n_desc_34, M.n_radial_34 > 0 && T.n_desc_3b > 0 && T.n_desc_4b > 0 ? products( dabf3, T.n_degree_3b, M.n_radial_3b, e3, dabf4, T.n_angular_4b, M.n_radial_4b, e4, M.degree_34, M.n_radial_34 ) : none );
      set_products( T.prod_44, T.n_desc_44, M.n_radial_44 > 0 && T.n_desc_4b > 0 ? products( dabf4, T.n_angular_4b, M.n_radial_4b, e4, dabf4, T.n_angular_4b, M.n_radial_4b, e4, M.degree_44, M.n_radial_44 ) : none );
      T.n_desc = T.n_desc_2b + T.n_desc_3b + T.n_desc_4b + T.n_desc_33 + T.n_desc_34 + T.n_desc_44;
      T.n_clusters = M.n_clusters;
      T.n_components = M.n_clusters > 1 ? M.n_components : 0;
      T.n_coeff_elem = T.n_desc_1b + T.n_desc * M.n_clusters;

      // coefficients
      if( long( M.coeff.size() ) != long( T.n_coeff_elem ) * ne )
        fail( "the coefficient file has " + std::to_string( M.coeff.size() ) + " coefficients, the parameter file gives " + std::to_string( long( T.n_coeff_elem ) * ne )
              + " (" + std::to_string( T.n_coeff_elem ) + " per element)" );
      T.coeff.assign( M.coeff.begin(), M.coeff.end() );
      if( M.n_clusters > 1 )
      {
        if( long( M.pca_proj.size() ) != long( T.n_components ) * T.n_desc * ne ) fail( "projection matrix size " + std::to_string( M.pca_proj.size() ) + ", expected " + std::to_string( long( T.n_components ) * T.n_desc * ne ) );
        if( long( M.cluster_centroids.size() ) != long( T.n_components ) * M.n_clusters * ne ) fail( "centroids size " + std::to_string( M.cluster_centroids.size() ) + ", expected " + std::to_string( long( T.n_components ) * M.n_clusters * ne ) );
        T.pca_proj.assign( M.pca_proj.begin(), M.pca_proj.end() );
        T.cluster_centroids.assign( M.cluster_centroids.begin(), M.cluster_centroids.end() );
      }
      else { T.pca_proj.clear(); T.cluster_centroids.clear(); }
    }
  }
}

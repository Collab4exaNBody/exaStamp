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
      int ncl = 1, ncomp = 1;
      int nbessel = 4, ninverse = 8, onebody = 1;
      int nrbf2 = 8, nrbf3 = 6, nrbf4 = 4, nrbf33 = 0, nrbf34 = 0, nrbf44 = 0;
      int p3 = 4, p4 = 3, p33 = 0, p34 = 0, p44 = 0;
      std::vector<std::string> unknown;   // keywords of the parameter file this reader does not use
      std::vector<double> coeff, proj, cent;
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
                                        const std::vector<int>& dabf2, int nabf2, int nrbf2, int nebf2, int pmax, int nrbf_max )
      {
        std::vector<int> x;
        for(int i1=0;i1<nebf1;i1++) for(int j1=0;j1<nrbf1;j1++) for(int k1=0;k1<nabf1;k1++)
        {
          const int m1 = k1 + j1 * nabf1;
          for(int i2=0;i2<nebf2;i2++) for(int j2=0;j2<nrbf2;j2++) for(int k2=0;k2<nabf2;k2++)
          {
            const int m2 = k2 + j2 * nabf2;
            if( m2 >= m1 && i2 >= i1 && dabf1[k1] + dabf2[k2] <= pmax && j1 + j2 < nrbf_max )
            {
              x.push_back( m1 + i1 * nabf1 * nrbf1 );
              x.push_back( m2 + i2 * nabf2 * nrbf2 );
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
        { "number_of_environment_clusters", &M.ncl }, { "number_of_principal_components", &M.ncomp },
        { "bessel_polynomial_degree", &M.nbessel }, { "inverse_polynomial_degree", &M.ninverse }, { "onebody", &M.onebody },
        { "twobody_number_radial_basis_functions", &M.nrbf2 }, { "threebody_number_radial_basis_functions", &M.nrbf3 },
        { "fourbody_number_radial_basis_functions", &M.nrbf4 }, { "fivebody_number_radial_basis_functions", &M.nrbf33 },
        { "sixbody_number_radial_basis_functions", &M.nrbf34 }, { "sevenbody_number_radial_basis_functions", &M.nrbf44 },
        { "threebody_angular_degree", &M.p3 }, { "fourbody_angular_degree", &M.p4 }, { "fivebody_angular_degree", &M.p33 },
        { "sixbody_angular_degree", &M.p34 }, { "sevenbody_angular_degree", &M.p44 } };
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
      std::vector<double>* dst[3] = { &M.coeff, &M.proj, &M.cent };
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
      if( M.nrbf3 < M.nrbf4 ) fail( "fourbody_number_radial_basis_functions must be <= threebody_number_radial_basis_functions" );
      if( M.nrbf4 < M.nrbf33 || M.nrbf4 < M.nrbf34 || M.nrbf4 < M.nrbf44 ) fail( "five/six/sevenbody_number_radial_basis_functions must be <= fourbody_number_radial_basis_functions" );
      if( M.p3 < M.p4 ) fail( "fourbody_angular_degree must be <= threebody_angular_degree" );
      if( M.p4 < M.p33 || M.p4 < M.p34 || M.p4 < M.p44 ) fail( "five/six/sevenbody_angular_degree must be <= fourbody_angular_degree" );
      if( M.p3 > 12 ) fail( "threebody_angular_degree must be <= 12" );
      if( M.p4 > 6 ) fail( "fourbody_angular_degree must be <= 6" );
      if( M.p3 < 0 || M.p4 < 0 || M.p33 < 0 || M.p34 < 0 || M.p44 < 0 ) fail( "negative angular degree" );
      if( M.nrbf2 < 0 || M.nrbf33 < 0 || M.nrbf34 < 0 || M.nrbf44 < 0 ) fail( "negative number of radial basis functions" );
      if( M.nbessel < 0 || M.ninverse < 0 ) fail( "negative Bessel or inverse polynomial degree" );
      if( !( M.rcut > M.rin ) ) fail( "rcut must be > rin" );
      if( M.ncl < 1 ) fail( "number_of_environment_clusters must be >= 1" );
      if( M.ncl > kPodMaxClusters ) fail( "number_of_environment_clusters must be <= " + std::to_string( kPodMaxClusters ) );
      if( M.ncl > 1 && ( M.ncomp < 1 || M.ncomp > kPodMaxComponents ) ) fail( "number_of_principal_components must be in [1, " + std::to_string( kPodMaxComponents ) + "]" );
      const int ns = kPodNumBessel * M.nbessel + M.ninverse;
      if( ns < 1 || ns > kPodMaxRaw ) fail( "Bessel and inverse polynomial degrees give " + std::to_string( ns ) + " raw radial functions, at most " + std::to_string( kPodMaxRaw ) );
      const int nrbfmax = std::max( { M.nrbf2, M.nrbf3, M.nrbf4, M.nrbf33, M.nrbf34, M.nrbf44 } );
      if( nrbfmax > ns ) fail( "more radial basis functions (" + std::to_string( nrbfmax ) + ") than raw radial functions (" + std::to_string( ns ) + ")" );
      if( nrbfmax > kPodMaxRadial ) fail( "at most " + std::to_string( kPodMaxRadial ) + " radial basis functions" );

      T.ne = ne;
      T.nbessel = M.nbessel;
      T.ninverse = M.ninverse;
      T.ns = ns;
      T.nrbfmax = nrbfmax;
      T.nrbf2 = M.nrbf2;
      T.nrbf3 = M.nrbf3;
      T.nrbf4 = M.nrbf4;
      T.rin = M.rin;
      T.rcut = M.rcut;
      T.scale_lj = M.scaled_lj ? M.rin : 1.0;
      T.fade_mu = M.fade_mu;
      T.fade_delta = M.fade_delta;

      // Phi
      {
        const int N = 2000;
        std::vector<double> x( N ), S( size_t(N) * ns ), g( ns );
        PodView v{};
        v.nbessel = M.nbessel; v.ninverse = M.ninverse; v.rin = M.rin; v.rcut = M.rcut;
        v.scale_lj = T.scale_lj; v.fade_mu = M.fade_mu; v.fade_delta = M.fade_delta;
        for(int j=0;j<kPodNumBessel;j++) v.alpha[j] = T.alpha[j];
        for(int i=0;i<N;i++)
        {
          x[i] = ( M.rin + 1e-6 ) + ( M.rcut - M.rin - 1e-6 ) * ( i * 1.0 / ( N - 1 ) );
          pod_onika::raw_radial<false>( v, x[i], g.data(), nullptr );
          for(int s=0;s<ns;s++) S[ size_t(i) * ns + s ] = g[s];
        }
        std::vector<double> a( size_t(ns) * ns, 0.0 ), w, V;
        for(int p=0;p<ns;p++) for(int q=0;q<ns;q++)
        {
          double sum = 0.0;
          for(int i=0;i<N;i++) sum += S[ size_t(i) * ns + p ] * S[ size_t(i) * ns + q ];
          a[p*ns+q] = sum / N;
        }
        jacobi_eigen( ns, a, w, V );
        std::vector<int> order( ns );
        for(int k=0;k<ns;k++) order[k] = k;
        std::stable_sort( order.begin(), order.end(), [&]( int l, int r ) { return w[l] > w[r]; } );
        T.phi.assign( size_t(nrbfmax) * ns, 0.0 );
        for(int m=0;m<nrbfmax;m++)
        {
          std::vector<double> col( ns );
          for(int s=0;s<ns;s++) col[s] = V[ s * ns + order[m] ];
          double area = 0.0, qprev = 0.0;
          for(int i=0;i<N;i++)
          {
            double q = 0.0;
            for(int s=0;s<ns;s++) q += S[ size_t(i) * ns + s ] * col[s];
            if( i > 0 ) area += 0.5 * ( x[i] - x[i-1] ) * ( qprev * qprev + q * q );
            qprev = q;
          }
          const double sc = ( col[m] < 0.0 ? -1.0 : 1.0 ) / std::sqrt( area );
          for(int s=0;s<ns;s++) T.phi[ size_t(m) * ns + s ] = col[s] * sc;
        }
      }

      // monomials of degree <= P3 (the 4-body functions use those of degree <= P4 <= P3)
      const int nabf3 = M.p3 + 1;
      T.nabf3 = M.nrbf3 > 0 ? nabf3 : 0;
      std::map<std::vector<int>, int> mono_index;
      T.mono.clear(); T.pc3.clear(); T.pn3.clear();
      for(int n=0;n<=M.p3;n++)
      {
        T.pn3.push_back( int( T.pc3.size() ) );
        for(int c=0;c<=n;c++) for(int b=0;b<=n-c;b++)
        {
          const int a = n - b - c;
          mono_index[ { a, b, c } ] = int( T.pc3.size() );
          T.mono.push_back( a ); T.mono.push_back( b ); T.mono.push_back( c );
          T.pc3.push_back( double( factorial( n ) / ( factorial( a ) * factorial( b ) * factorial( c ) ) ) );
        }
      }
      T.pn3.push_back( int( T.pc3.size() ) );
      T.k3 = int( T.pc3.size() );

      // 4-body: contractions of three symmetric tensors; ranks l1 >= l2 >= l3, k12 = (l1+l2-l3)/2 indices shared
      // by tensors 1 and 2, etc. Enumerating the shared index values gives the monomials of the three tensors.
      std::vector<int> dabf4;
      T.pa4.clear(); T.pb4.clear(); T.pc4.clear();
      if( M.nrbf4 > 0 )
      {
        for(int D=0;D<=M.p4;D++)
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
            T.pa4.push_back( int( T.pc4.size() ) );
            for(const auto& [key, cnt] : terms)
            {
              for(int t=0;t<3;t++) T.pb4.push_back( key[t] );
              T.pc4.push_back( double( cnt ) );
            }
            dabf4.push_back( D );
          }
        }
        T.pa4.push_back( int( T.pc4.size() ) );
      }
      T.nabf4 = int( dabf4.size() );
      T.q4 = int( T.pc4.size() );

      // descriptor counts and products
      const int e3 = ne * ( ne + 1 ) / 2, e4 = ne * ( ne + 1 ) * ( ne + 2 ) / 6;
      T.nl1 = M.onebody != 0 ? 1 : 0;
      T.nl2 = M.nrbf2 * ne;
      T.nl3 = T.nabf3 * M.nrbf3 * e3;
      T.nl4 = T.nabf4 * M.nrbf4 * e4;
      std::vector<int> dabf3( nabf3 );
      for(int k=0;k<nabf3;k++) dabf3[k] = k;
      auto set_products = [&]( onika::memory::CudaMMVector<int>& dst, int& nl, const std::vector<int>& x ) { dst.assign( x.begin(), x.end() ); nl = int( x.size() / 2 ); };
      std::vector<int> none;
      set_products( T.x33, T.nl33, M.nrbf33 > 0 && T.nl3 > 0 ? products( dabf3, T.nabf3, M.nrbf3, e3, dabf3, T.nabf3, M.nrbf3, e3, M.p33, M.nrbf33 ) : none );
      set_products( T.x34, T.nl34, M.nrbf34 > 0 && T.nl3 > 0 && T.nl4 > 0 ? products( dabf3, T.nabf3, M.nrbf3, e3, dabf4, T.nabf4, M.nrbf4, e4, M.p34, M.nrbf34 ) : none );
      set_products( T.x44, T.nl44, M.nrbf44 > 0 && T.nl4 > 0 ? products( dabf4, T.nabf4, M.nrbf4, e4, dabf4, T.nabf4, M.nrbf4, e4, M.p44, M.nrbf44 ) : none );
      T.mdesc = T.nl2 + T.nl3 + T.nl4 + T.nl33 + T.nl34 + T.nl44;
      T.ncl = M.ncl;
      T.ncomp = M.ncl > 1 ? M.ncomp : 0;
      T.ncpe = T.nl1 + T.mdesc * M.ncl;

      // coefficients
      if( long( M.coeff.size() ) != long( T.ncpe ) * ne )
        fail( "the coefficient file has " + std::to_string( M.coeff.size() ) + " coefficients, the parameter file gives " + std::to_string( long( T.ncpe ) * ne )
              + " (" + std::to_string( T.ncpe ) + " per element)" );
      T.coeff.assign( M.coeff.begin(), M.coeff.end() );
      if( M.ncl > 1 )
      {
        if( long( M.proj.size() ) != long( T.ncomp ) * T.mdesc * ne ) fail( "projection matrix size " + std::to_string( M.proj.size() ) + ", expected " + std::to_string( long( T.ncomp ) * T.mdesc * ne ) );
        if( long( M.cent.size() ) != long( T.ncomp ) * M.ncl * ne ) fail( "centroids size " + std::to_string( M.cent.size() ) + ", expected " + std::to_string( long( T.ncomp ) * M.ncl * ne ) );
        T.proj.assign( M.proj.begin(), M.proj.end() );
        T.cent.assign( M.cent.begin(), M.cent.end() );
      }
      else { T.proj.clear(); T.cent.clear(); }
    }
  }
}

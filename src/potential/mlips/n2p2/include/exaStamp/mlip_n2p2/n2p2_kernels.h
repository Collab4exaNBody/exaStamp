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

// High-dimensional neural network potential (Behler-Parrinello, n2p2 model files), staged onika kernels on the flat
// bonds of mlip-utils. Per chunk of central atoms:
//   symfunc : symmetry functions G_s of the atom, one block per atom, a thread per function (bonds or bond pairs in
//             order)
//   network : scaling, element network forward pass, energy, backward pass -> dE/dG_s, a thread per atom
//   forces  : dE_i / dr_ij = sum_s dE/dG_s dG_s / dr_ij, one block per atom, a thread per bond j; the angular terms of a
//             pair of bonds (j, k) are differentiated with respect to r_ij by the thread of j and to r_ik by the thread
//             of k, so no atomic within an atom
// The host path runs the same functors one atom per OpenMP thread; the sums keep the same order on host and device.
// Lengths in the units of the model (exaStamp lengths times cflength), energies converted back to eV at the end.

#include <exaStamp/mlip_utils/mlip_flat_bonds.h>

#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/parallel_for.h>
#include <onika/parallel/block_parallel_for.h>

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace exaStamp
{
  namespace mlip_n2p2
  {
    static constexpr int kN2p2MaxLayers = 8;      // weight layers per element network

    // cutoff function types (input.nn cutoff_type)
    enum N2p2Cutoff : int { CUT_HARD = 0, CUT_COS = 1, CUT_TANHU = 2, CUT_TANH = 3, CUT_EXP = 4, CUT_POLY1 = 5, CUT_POLY2 = 6, CUT_POLY3 = 7, CUT_POLY4 = 8 };
    // core functions of the compact symmetry functions
    enum N2p2Core : int { CORE_POLY1 = 1, CORE_POLY2 = 2, CORE_POLY3 = 3, CORE_POLY4 = 4, CORE_EXP = 5 };
    // activation functions (input.nn letters)
    enum N2p2Act : int { ACT_LINEAR = 0, ACT_TANH, ACT_LOGISTIC, ACT_SOFTPLUS, ACT_RELU, ACT_GAUSSIAN, ACT_COS, ACT_REVLOGISTIC, ACT_EXP, ACT_HARMONIC };

    // one symmetry function of a central element; G_scaled = sa * G + sb
    struct N2p2Sf
    {
      int type = 0;               // 2, 3, 9, 12, 13 (cutoff function) or 20..25 (compact)
      int e1 = 0, e2 = -1;        // neighbour elements (e2 for the angular functions), -1 for the weighted types
      int cut = CUT_COS;          // cutoff function (2, 3, 9)
      int core = CORE_POLY2;      // core function (20, 21, 22)
      int asym = 0;               // asymmetric radial polynomial (compact types)
      double rc = 0.0, eta = 0.0, rs = 0.0, zeta = 1.0, lambda = 1.0, alpha = 0.0;
      double rl = 0.0, al = 0.0, ar = 0.0;   // compact: low radius, angular support (radians)
      double sa = 1.0, sb = 0.0;
    };

    // network of one element: layer sizes (size[0] = number of symmetry functions, last = 1)
    struct N2p2Net
    {
      int nl = 0;                          // weight layers
      int size[kN2p2MaxLayers+1] = {};
      int act[kN2p2MaxLayers] = {};
      long woff[kN2p2MaxLayers] = {};      // W[k_out * size[l] + k_in]
      long boff[kN2p2MaxLayers] = {};
      int nhidden = 0;                     // sum of the sizes of the layers after the input
    };

    struct N2p2Tables
    {
      int ne = 0, nsf_max = 0, nhid_max = 0, normalize_nodes = 0;
      double rcut = 0.0;                   // model units
      double len = 1.0;                    // model length per exaStamp length (cflength)
      double e_scale = 1.0;                // eV per network output unit: 1 / (conv_energy * cfenergy)
      onika::memory::CudaMMVector<double> e0;   // [ne] eV per atom: (mean_energy + atom_energy) / cfenergy
      onika::memory::CudaMMVector<double> z;    // [ne] atomic numbers, neighbour weights of the weighted types
      onika::memory::CudaMMVector<N2p2Sf> sf;   // all elements, sorted
      onika::memory::CudaMMVector<int> sf0;     // [ne+1]
      onika::memory::CudaMMVector<N2p2Net> net; // [ne]
      onika::memory::CudaMMVector<double> w;    // weights and biases
    };

    struct N2p2View
    {
      int ne, nsf_max, nhid_max, normalize_nodes;
      double rcut, len, e_scale;
      const double* e0;
      const double* z;
      const N2p2Sf* sf;
      const int* sf0;
      const N2p2Net* net;
      const double* w;
    };

    inline N2p2View make_view( const N2p2Tables& T )
    {
      return N2p2View{ T.ne, T.nsf_max, T.nhid_max, T.normalize_nodes, T.rcut, T.len, T.e_scale,
                       T.e0.data(), T.z.data(), T.sf.data(), T.sf0.data(), T.net.data(), T.w.data() };
    }

    struct N2p2Buffers
    {
      onika::memory::CudaMMVector<double> G;   // [chunk][nsf_max] symmetry functions, then dE/dG
      onika::memory::CudaMMVector<double> H;   // [chunk][2*nhid_max] activations and their derivatives
    };

    struct N2p2Chunk
    {
      const int* order = nullptr;
      double* G = nullptr;
      double* H = nullptr;
      int c0 = 0;
    };

    namespace n2p2_onika
    {
      using mlip_utils::BondsView;
      using mlip_utils::OutputsView;

      ONIKA_HOST_DEVICE_FUNC inline void core_fdf( int core, double x, double& f, double& df )
      {
        switch( core )
        {
          case CORE_POLY1: f = ( 2.0 * x - 3.0 ) * x * x + 1.0; df = x * ( 6.0 * x - 6.0 ); break;
          case CORE_POLY2: f = ( ( 15.0 - 6.0 * x ) * x - 10.0 ) * x * x * x + 1.0; df = x * x * ( ( 60.0 - 30.0 * x ) * x - 30.0 ); break;
          case CORE_POLY3: f = ( x * ( x * ( 20.0 * x - 70.0 ) + 84.0 ) - 35.0 ) * x * x * x * x + 1.0;
                           df = x * x * x * ( x * ( x * ( 140.0 * x - 420.0 ) + 420.0 ) - 140.0 ); break;
          case CORE_POLY4: f = ( x * ( x * ( ( 315.0 - 70.0 * x ) * x - 540.0 ) + 420.0 ) - 126.0 ) * x * x * x * x * x + 1.0;
                           df = x * x * x * x * ( x * ( x * ( ( 2520.0 - 630.0 * x ) * x - 3780.0 ) + 2520.0 ) - 630.0 ); break;
          default:
          {
            // exp(1 - 1 / (1 - x^2))
            const double y = 1.0 - x * x;
            if( y <= 0.0 ) { f = 0.0; df = 0.0; break; }
            f = exp( 1.0 - 1.0 / y );
            df = -2.0 * x * f / ( y * y );
          }
        }
      }

      // cutoff function of the exponential symmetry functions and its r derivative, r < rc
      ONIKA_HOST_DEVICE_FUNC inline void cutoff_fdf( int cut, double alpha, double rc, double r, double& f, double& df )
      {
        if( cut == CUT_HARD ) { f = 1.0; df = 0.0; return; }
        if( cut == CUT_TANHU || cut == CUT_TANH )
        {
          const double t = tanh( 1.0 - r / rc );
          const double c = ( cut == CUT_TANH ) ? 1.0 / ( tanh( 1.0 ) * tanh( 1.0 ) * tanh( 1.0 ) ) : 1.0;
          f = c * t * t * t;
          df = -c * 3.0 * t * t * ( 1.0 - t * t ) / rc;
          return;
        }
        const double rci = rc * alpha;
        if( r < rci ) { f = 1.0; df = 0.0; return; }
        const double iw = 1.0 / ( rc - rci );
        const double x = ( r - rci ) * iw;
        if( cut == CUT_COS )
        {
          f = 0.5 * ( cos( M_PI * x ) + 1.0 );
          df = -0.5 * M_PI * sin( M_PI * x ) * iw;
          return;
        }
        const int core = ( cut == CUT_EXP ) ? CORE_EXP : cut - CUT_POLY1 + CORE_POLY1;
        core_fdf( core, x, f, df );
        df *= iw;
      }

      // compact function of support [l, r] (center c, half width w): core(|x - c| / w)
      ONIKA_HOST_DEVICE_FUNC inline void compact_fdf( int core, bool asym, double l, double r, double x, double& f, double& df )
      {
        const double c = 0.5 * ( l + r ), s = 2.0 / ( r - l );
        const double a = ( x - c ) * s;
        double y = fabs( a ), dy = 1.0;
        if( asym ) { dy = 2.0 - 2.0 * y; y = ( 2.0 - y ) * y; }
        double g, dg;
        core_fdf( core, y, g, dg );
        f = g;
        df = ( a < 0.0 ? -1.0 : 1.0 ) * s * dg * dy;
      }

      ONIKA_HOST_DEVICE_FUNC inline bool bond_ok( const BondsView& bv, int64_t b, double len, double rc2, double* d, double& dist )
      {
        if( bv.type[ bv.j[b] ] < 0 ) return false;
        const double* s = bv.rij + 3 * b;
        d[0] = s[0] * len; d[1] = s[1] * len; d[2] = s[2] * len;
        const double r2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
        if( r2 >= rc2 || r2 == 0.0 ) return false;
        dist = sqrt( r2 );
        return true;
      }

      // function families: radial 2, 12, 20, 23; weighted (neighbours of every element, weight Z) 12, 13, 23, 24, 25;
      // narrow angular (r_jk term) 3, 13, 21, 24; cutoff-function based 2, 3, 9, 12, 13
      ONIKA_HOST_DEVICE_FUNC inline bool is_radial( int type ) { return type == 2 || type == 12 || type == 20 || type == 23; }
      ONIKA_HOST_DEVICE_FUNC inline bool is_weighted( int type ) { return type == 12 || type == 13 || type >= 23; }
      ONIKA_HOST_DEVICE_FUNC inline bool is_narrow( int type ) { return type == 3 || type == 13 || type == 21 || type == 24; }
      ONIKA_HOST_DEVICE_FUNC inline bool is_exp( int type ) { return type < 20; }

      // neighbour weight of a radial function (0: the neighbour does not contribute)
      ONIKA_HOST_DEVICE_FUNC inline double radial_weight( const N2p2Sf& f, const double* z, int ej )
      {
        if( is_weighted( f.type ) ) return z[ej];
        return ej == f.e1 ? 1.0 : 0.0;
      }

      // pair weight of an angular function
      ONIKA_HOST_DEVICE_FUNC inline double pair_weight( const N2p2Sf& f, const double* z, int ej, int ek )
      {
        if( is_weighted( f.type ) ) return z[ej] * z[ek];
        return ( ( ej == f.e1 && ek == f.e2 ) || ( ej == f.e2 && ek == f.e1 ) ) ? 1.0 : 0.0;
      }

      // radial term of one bond and its r derivative (types 2, 12, 20, 23, unweighted); false outside the support
      ONIKA_HOST_DEVICE_FUNC inline bool radial_term( const N2p2Sf& f, double r, double& v, double& dv )
      {
        if( is_exp( f.type ) )
        {
          if( r >= f.rc ) return false;
          double fc, dfc;
          cutoff_fdf( f.cut, f.alpha, f.rc, r, fc, dfc );
          const double x = r - f.rs;
          const double e = exp( -f.eta * x * x );
          v = e * fc;
          dv = e * ( dfc - 2.0 * f.eta * x * fc );
          return true;
        }
        if( r <= f.rl || r >= f.rc ) return false;
        compact_fdf( f.core, f.asym != 0, f.rl, f.rc, r, v, dv );
        return true;
      }

      // angular term of the bond pair (j, k) and its gradients with respect to r_ij and r_ik (if gj / gk). Geometry:
      // dij, dik vectors, rij, rik lengths. False if the pair does not contribute.
      ONIKA_HOST_DEVICE_FUNC inline bool angular_term( const N2p2Sf& f, const double* dij, double rij, const double* dik, double rik,
                                                       double& v, double* gj, double* gk )
      {
        if( rij >= f.rc || rik >= f.rc ) return false;
        const bool narrow = is_narrow( f.type );
        double djk[3] = { dik[0] - dij[0], dik[1] - dij[1], dik[2] - dij[2] };
        double rjk = 0.0;
        if( narrow )
        {
          rjk = sqrt( djk[0]*djk[0] + djk[1]*djk[1] + djk[2]*djk[2] );
          if( rjk >= f.rc ) return false;
        }
        const double cs = ( dij[0]*dik[0] + dij[1]*dik[1] + dij[2]*dik[2] ) / ( rij * rik );
        // pieces: v = A(cos) * Rij * Rik * Rjk, with d/d r_ij and d/d r_ik of each
        double A, dA, Rj, dRj, Rk, dRk, Rjk = 1.0, dRjk = 0.0;
        if( is_exp( f.type ) )
        {
          const double P = 1.0 + f.lambda * cs;
          if( P <= 0.0 ) return false;
          const double pz = pow( P, f.zeta );
          A = pow( 2.0, 1.0 - f.zeta ) * pz;
          dA = A * f.zeta * f.lambda / P;
          double fc, dfc;
          const double xj = rij - f.rs, xk = rik - f.rs;
          cutoff_fdf( f.cut, f.alpha, f.rc, rij, fc, dfc );
          const double ej = exp( -f.eta * xj * xj );
          Rj = ej * fc; dRj = ej * ( dfc - 2.0 * f.eta * xj * fc );
          cutoff_fdf( f.cut, f.alpha, f.rc, rik, fc, dfc );
          const double ek = exp( -f.eta * xk * xk );
          Rk = ek * fc; dRk = ek * ( dfc - 2.0 * f.eta * xk * fc );
          if( narrow )
          {
            const double xjk = rjk - f.rs;
            cutoff_fdf( f.cut, f.alpha, f.rc, rjk, fc, dfc );
            const double ejk = exp( -f.eta * xjk * xjk );
            Rjk = ejk * fc; dRjk = ejk * ( dfc - 2.0 * f.eta * xjk * fc );
          }
        }
        else
        {
          if( rij <= f.rl || rik <= f.rl ) return false;
          if( narrow && rjk <= f.rl ) return false;
          if( cs <= -1.0 || cs >= 1.0 ) return false;
          const double th = acos( cs );
          if( th < f.al || th > f.ar ) return false;
          double dth;
          compact_fdf( f.core, false, f.al, f.ar, th, A, dth );
          dA = -dth / sqrt( 1.0 - cs * cs );
          compact_fdf( f.core, f.asym != 0, f.rl, f.rc, rij, Rj, dRj );
          compact_fdf( f.core, f.asym != 0, f.rl, f.rc, rik, Rk, dRk );
          if( narrow ) compact_fdf( f.core, f.asym != 0, f.rl, f.rc, rjk, Rjk, dRjk );
        }
        const double R = Rj * Rk * Rjk;
        v = A * R;
        // d cos / d r_ij = (u_ik - cos u_ij) / rij ; d r_jk / d r_ij = -u_jk ; d r_jk / d r_ik = u_jk
        const double cA = dA * R;
        const double cj = A * dRj * Rk * Rjk, ck = A * Rj * dRk * Rjk;
        const double cjk = narrow ? A * Rj * Rk * dRjk / rjk : 0.0;
        for(int c=0;c<3;c++)
        {
          const double uj = dij[c] / rij, uk = dik[c] / rik;
          if( gj != nullptr ) gj[c] = cA * ( uk - cs * uj ) / rij + cj * uj - cjk * djk[c];
          if( gk != nullptr ) gk[c] = cA * ( uj - cs * uk ) / rik + ck * uk + cjk * djk[c];
        }
        return true;
      }

      // symmetry functions of central atom a. host: one thread does every function; device: a thread per function.
      template<bool host>
      struct SymFuncFunctor
      {
        N2p2View t;
        BondsView bv;
        N2p2Chunk ch;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int Bs = host ? 1 : ONIKA_CU_BLOCK_SIZE, tid = host ? 0 : ONIKA_CU_THREAD_IDX;
          const int i = ch.order[ch.c0+a], ti = bv.type[i];
          const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
          const double rc2 = t.rcut * t.rcut;
          double* G = ch.G + a * size_t(t.nsf_max);
          const int s0 = t.sf0[ti], s1 = t.sf0[ti+1];
          for(int s=s0+tid;s<s1;s+=Bs)
          {
            const N2p2Sf& f = t.sf[s];
            double g = 0.0;
            double dj[3], dk[3], rj, rk;
            for(int64_t bj=b0;bj<b1;bj++)
            {
              if( !bond_ok( bv, bj, t.len, rc2, dj, rj ) ) continue;
              const int ej = bv.type[ bv.j[bj] ];
              if( is_radial( f.type ) )
              {
                const double wj = radial_weight( f, t.z, ej );
                double v, dv;
                if( wj != 0.0 && radial_term( f, rj, v, dv ) ) g += wj * v;
                continue;
              }
              if( !is_weighted( f.type ) && ej != f.e1 && ej != f.e2 ) continue;
              if( rj >= f.rc ) continue;
              for(int64_t bk=bj+1;bk<b1;bk++)
              {
                if( !bond_ok( bv, bk, t.len, rc2, dk, rk ) ) continue;
                const double wjk = pair_weight( f, t.z, ej, bv.type[ bv.j[bk] ] );
                if( wjk == 0.0 ) continue;
                double v;
                if( angular_term( f, dj, rj, dk, rk, v, nullptr, nullptr ) ) g += wjk * v;
              }
            }
            G[s-s0] = g;
          }
        }
      };

      ONIKA_HOST_DEVICE_FUNC inline void activation( int act, double x, double& f, double& df )
      {
        switch( act )
        {
          case ACT_TANH: f = tanh( x ); df = 1.0 - f * f; break;
          case ACT_LOGISTIC: f = 1.0 / ( 1.0 + exp( -x ) ); df = f * ( 1.0 - f ); break;
          case ACT_SOFTPLUS: f = x > 0.0 ? x + log1p( exp( -x ) ) : log1p( exp( x ) ); df = 1.0 / ( 1.0 + exp( -x ) ); break;
          case ACT_RELU: f = x > 0.0 ? x : 0.0; df = x > 0.0 ? 1.0 : 0.0; break;
          case ACT_GAUSSIAN: f = exp( -0.5 * x * x ); df = -x * f; break;
          case ACT_COS: f = cos( x ); df = -sin( x ); break;
          case ACT_REVLOGISTIC: { const double l = 1.0 / ( 1.0 + exp( -x ) ); f = 1.0 - l; df = -l * ( 1.0 - l ); break; }
          case ACT_EXP: f = exp( -x ); df = -f; break;
          case ACT_HARMONIC: f = x * x; df = 2.0 * x; break;
          default: f = x; df = 1.0;
        }
      }

      // scaling, network forward and backward pass: energy into out.eatom (eV) and G overwritten with dE/dG (eV per
      // unit of G). A thread per central atom.
      struct NetworkFunctor
      {
        N2p2View t;
        BondsView bv;
        N2p2Chunk ch;
        OutputsView out;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int i = ch.order[ch.c0+a], ti = bv.type[i];
          double* G = ch.G + a * size_t(t.nsf_max);
          double* H = ch.H + a * size_t( 2 * t.nhid_max );
          const N2p2Net& n = t.net[ti];
          const N2p2Sf* sf = t.sf + t.sf0[ti];
          const int nin = n.size[0];
          for(int s=0;s<nin;s++) G[s] = sf[s].sa * G[s] + sf[s].sb;
          // forward: layer l output values at H[off], derivatives at H[nhid_max + off]
          int off = 0, prev_off = -1;
          for(int l=0;l<n.nl;l++)
          {
            const int ni = n.size[l], no = n.size[l+1];
            const double* W = t.w + n.woff[l];
            const double* b = t.w + n.boff[l];
            const double* x = ( l == 0 ) ? G : H + prev_off;
            for(int k=0;k<no;k++)
            {
              double y = b[k];
              const double* wk = W + size_t(k) * ni;
              for(int q=0;q<ni;q++) y += wk[q] * x[q];
              if( t.normalize_nodes ) y /= ni;
              activation( n.act[l], y, H[off+k], H[t.nhid_max+off+k] );
            }
            prev_off = off;
            off += no;
          }
          const double e_nn = H[prev_off];
          out.eatom[i] += t.e0[ti] + t.e_scale * e_nn;
          // backward: delta of the output layer, then down; H derivative slots become deltas
          double* D = H + t.nhid_max;
          D[prev_off] *= t.e_scale;
          int cur = prev_off;
          for(int l=n.nl-1;l>=0;l--)
          {
            const int ni = n.size[l], no = n.size[l+1];
            const double* W = t.w + n.woff[l];
            const double norm = t.normalize_nodes ? 1.0 / ni : 1.0;
            const int below = ( l == 0 ) ? 0 : cur - ni;
            if( l == 0 )
            {
              for(int q=0;q<ni;q++)
              {
                double v = 0.0;
                for(int k=0;k<no;k++) v += W[ size_t(k) * ni + q ] * D[cur+k];
                G[q] = v * norm * sf[q].sa;
              }
            }
            else
            {
              for(int q=0;q<ni;q++)
              {
                double v = 0.0;
                for(int k=0;k<no;k++) v += W[ size_t(k) * ni + q ] * D[cur+k];
                D[below+q] *= v * norm;
              }
            }
            cur = below;
          }
        }
      };

      // forces: dE_i / dr_ij (model units, then exaStamp units) added to j (-) and i (+), per-atom virial on i. host:
      // one thread loops over the bonds; device: a thread per bond
      template<bool host>
      struct ForcesFunctor
      {
        N2p2View t;
        BondsView bv;
        N2p2Chunk ch;
        OutputsView out;

        ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t a ) const
        {
          const int Bs = host ? 1 : ONIKA_CU_BLOCK_SIZE, tid = host ? 0 : ONIKA_CU_THREAD_IDX;
          const int i = ch.order[ch.c0+a], ti = bv.type[i];
          const int64_t b0 = bv.offset[i], b1 = bv.offset[i+1];
          const double rc2 = t.rcut * t.rcut;
          const double* dE = ch.G + a * size_t(t.nsf_max);
          const int s0 = t.sf0[ti], s1 = t.sf0[ti+1];
          double fi[3] = { 0.0, 0.0, 0.0 }, vi[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
          for(int64_t bj=b0+tid;bj<b1;bj+=Bs)
          {
            double dj[3], rj;
            if( !bond_ok( bv, bj, t.len, rc2, dj, rj ) ) continue;
            const int j = bv.j[bj], ej = bv.type[j];
            double fv[3] = { 0.0, 0.0, 0.0 };
            // radial functions
            for(int s=s0;s<s1;s++)
            {
              const N2p2Sf& f = t.sf[s];
              if( !is_radial( f.type ) ) continue;
              const double wj = radial_weight( f, t.z, ej );
              double v, dv;
              if( wj == 0.0 || !radial_term( f, rj, v, dv ) ) continue;
              const double c = wj * dE[s-s0] * dv / rj;
              for(int q=0;q<3;q++) fv[q] += c * dj[q];
            }
            // angular functions: every other bond k
            for(int64_t bk=b0;bk<b1;bk++)
            {
              if( bk == bj ) continue;
              double dk[3], rk;
              if( !bond_ok( bv, bk, t.len, rc2, dk, rk ) ) continue;
              const int ek = bv.type[ bv.j[bk] ];
              for(int s=s0;s<s1;s++)
              {
                const N2p2Sf& f = t.sf[s];
                if( is_radial( f.type ) ) continue;
                const double wjk = pair_weight( f, t.z, ej, ek );
                if( wjk == 0.0 ) continue;
                double v, g[3];
                if( !angular_term( f, dj, rj, dk, rk, v, g, nullptr ) ) continue;
                const double c = wjk * dE[s-s0];
                for(int q=0;q<3;q++) fv[q] += c * g[q];
              }
            }
            // model length units -> exaStamp: d/dr = len d/dr_model
            for(int q=0;q<3;q++) fv[q] *= t.len;
            const double* d = bv.rij + 3*bj;
            for(int q=0;q<3;q++) ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(j) + q ] , -fv[q] );
            for(int q=0;q<3;q++) fi[q] += fv[q];
            vi[0] -= d[0] * fv[0]; vi[1] -= d[1] * fv[1]; vi[2] -= d[2] * fv[2];
            vi[3] -= d[0] * fv[1]; vi[4] -= d[0] * fv[2]; vi[5] -= d[1] * fv[2];
          }
          for(int q=0;q<3;q++) ONIKA_CU_ATOMIC_ADD( out.f[ 3 * size_t(i) + q ] , fi[q] );
          if( out.vatom != nullptr ) for(int q=0;q<6;q++) ONIKA_CU_ATOMIC_ADD( out.vatom[ 6 * size_t(i) + q ] , vi[q] );
        }
      };
    }
  }
}

namespace onika
{
  namespace parallel
  {
    template<> struct BlockParallelForFunctorTraits< exaStamp::mlip_n2p2::n2p2_onika::SymFuncFunctor<false> > { static inline constexpr bool CudaCompatible = true; };
    template<> struct BlockParallelForFunctorTraits< exaStamp::mlip_n2p2::n2p2_onika::ForcesFunctor<false> > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::mlip_n2p2::n2p2_onika::NetworkFunctor > { static inline constexpr bool CudaCompatible = true; };
  }
}

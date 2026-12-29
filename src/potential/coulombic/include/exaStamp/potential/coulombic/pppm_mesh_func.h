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
#pragma once

// PPPM, kernels on the mesh points (parallel_for, one thread per mesh point on GPU) : influence function applied to the
// density, meshes sent through the backward FFTs, total virial, exchanges of the distributed mesh. Work arrays and MPI buffers.

#include <exaStamp/potential/coulombic/pppm.h>
#include <exaStamp/potential/coulombic/pppm_influence.h>
#include <exaStamp/ell_neighbors.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_context.h>
#include <onika/parallel/parallel_for.h>
#include <vector>

namespace exaStamp
{
inline namespace coulombic_ewald
{
  using namespace exanb;

  struct PPPMSumThreadMeshesFunc
  {
    const double * __restrict__ m_thread_density = nullptr;
    double * __restrict__ m_density = nullptr;
    int m_nthreads = 0;
    size_t m_mesh_size = 0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const
    {
      double s = 0.0;
      for( int t = 0 ; t < m_nthreads ; t++ ) s += m_thread_density[ t * m_mesh_size + i ];
      m_density[i] = s;
    }
  };

  struct PPPMZeroFunc
  {
    double * __restrict__ a = nullptr;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const { a[i] = 0.0; }
  };

  // w = density (real) , then w *= scale * G(k) once transformed
  struct PPPMLoadDensityFunc
  {
    const double * __restrict__ density = nullptr;
    Complexd * __restrict__ w = nullptr;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const { w[i] = Complexd{ density[i] , 0.0 }; }
  };

  struct PPPMApplyInfluenceFunc
  {
    Complexd * __restrict__ w = nullptr;
    const double * __restrict__ influence = nullptr;
    double scale = 1.0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const
    {
      const double s = scale * influence[i];
      w[i].r *= s;
      w[i].i *= s;
    }
  };

  // Two real meshes A and B from one backward FFT : out = H(A(k)) + i.H(B(k)), where H(X)(k) = ( X(k) + conj(X(-k)) )/2
  // is the hermitian part. The backward FFT of a hermitian array is real, so the result holds A in its real part and
  // B in its imaginary part. The real part of the backward FFT of X is exactly the transform of its
  // hermitian part : results are the same as with one backward FFT per mesh, keeping its real part, including at Nyquist frequencies where i.k.V(k) is not hermitian.
  // FIELD  : (A,B) = (i.kx.V , i.ky.V) into out[0] and (i.kz.V , V or 0) into out[1]
  // VIRIAL : (f_xx.V , f_yy.V) , (f_zz.V , f_xy.V) , (f_xz.V , f_yz.V) into out[0..2], f = pppm_virial_factors
  ONIKA_HOST_DEVICE_FUNC inline Complexd pppm_hermitian_pair( const Complexd& a , const Complexd& am , const Complexd& b , const Complexd& bm )
  {
    const Complexd ha = { 0.5 * ( a.r + am.r ) , 0.5 * ( a.i - am.i ) };
    const Complexd hb = { 0.5 * ( b.r + bm.r ) , 0.5 * ( b.i - bm.i ) };
    return Complexd{ ha.r - hb.i , ha.i + hb.r };
  }
  ONIKA_HOST_DEVICE_FUNC inline Complexd pppm_ik( double k , const Complexd& c ) { return Complexd{ - k * c.i , k * c.r }; }
  ONIKA_HOST_DEVICE_FUNC inline Complexd pppm_scale( double s , const Complexd& c ) { return Complexd{ s * c.r , s * c.i }; }

  // POTENTIAL : V into the real part of out[0]
  enum class PPPMBackwardKind { FIELD , VIRIAL , POTENTIAL };

  // Work item = one mesh point (m_rows false, GPU), or one x row of the mesh (m_rows true, CPU : no index division).
  struct PPPMPairFactorFunc
  {
    const Complexd * __restrict__ potential = nullptr;     // V(k)
    Complexd * __restrict__ out[3] = { nullptr , nullptr , nullptr };
    const double * __restrict__ kvec_x = nullptr;
    const double * __restrict__ kvec_y = nullptr;
    const double * __restrict__ kvec_z = nullptr;
    double g_ewald = 0.0;
    PPPMBackwardKind kind = PPPMBackwardKind::FIELD;
    bool with_potential = false; // FIELD : potential mesh in the imaginary part of out[1]
    int nx = 0, ny = 0, nz = 0;
    bool m_rows = false;
    const int * __restrict__ krow_partner = nullptr; // distributed layout (l*nx+ix)*nz+iz : local row of -y for each local row

    ONIKA_HOST_DEVICE_FUNC inline void point( size_t i , size_t im ) const
    {
      const Complexd c = potential[i], cm = potential[im];
      if( kind == PPPMBackwardKind::POTENTIAL )
      {
        const Complexd zero = { 0.0 , 0.0 };
        out[0][i] = pppm_hermitian_pair( c , cm , zero , zero );
      }
      else if( kind == PPPMBackwardKind::FIELD )
      {
        out[0][i] = pppm_hermitian_pair( pppm_ik( kvec_x[i] , c ) , pppm_ik( kvec_x[im] , cm ) , pppm_ik( kvec_y[i] , c ) , pppm_ik( kvec_y[im] , cm ) );
        const Complexd zero = { 0.0 , 0.0 };
        out[1][i] = pppm_hermitian_pair( pppm_ik( kvec_z[i] , c ) , pppm_ik( kvec_z[im] , cm ) , with_potential ? c : zero , with_potential ? cm : zero );
      }
      else
      {
        double v[6], vm[6];
        pppm_virial_factors( kvec_x[i] , kvec_y[i] , kvec_z[i] , g_ewald , v );
        pppm_virial_factors( kvec_x[im] , kvec_y[im] , kvec_z[im] , g_ewald , vm );
        for( int q = 0 ; q < 3 ; q++ )
        {
          out[q][i] = pppm_hermitian_pair( pppm_scale( v[2*q] , c ) , pppm_scale( vm[2*q] , cm ) , pppm_scale( v[2*q+1] , c ) , pppm_scale( vm[2*q+1] , cm ) );
        }
      }
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const
    {
      if( krow_partner != nullptr )
      {
        // distributed layout : work item = one z column (CPU, m_rows) or one point (GPU)
        if( m_rows )
        {
          const int li = i / nx;
          const int ix = i % nx;
          const size_t col = size_t(i) * nz;
          const size_t colm = ( size_t( krow_partner[li] ) * nx + ( ix ? nx - ix : 0 ) ) * nz;
          point( col , colm );
          for( int iz = 1 ; iz < nz ; iz++ ) point( col + iz , colm + nz - iz );
        }
        else
        {
          const unsigned int ui = i;
          const unsigned int iz = ui % nz;
          const unsigned int c = ui / nz;
          const unsigned int ix = c % nx;
          const unsigned int li = c / nx;
          point( i , ( size_t( krow_partner[li] ) * nx + ( ix ? nx - ix : 0 ) ) * nz + ( iz ? nz - iz : 0 ) );
        }
        return;
      }
      if( m_rows )
      {
        const int iy = i % ny;
        const int iz = i / ny;
        const size_t row = size_t(i) * nx;
        const size_t rowm = ( size_t( iz ? nz - iz : 0 ) * ny + ( iy ? ny - iy : 0 ) ) * nx; // row of -k
        point( row , rowm );
        for( int ix = 1 ; ix < nx ; ix++ ) point( row + ix , rowm + nx - ix );
      }
      else
      {
        const unsigned int ui = i;
        const unsigned int ix = ui % nx;
        const unsigned int iy = ( ui / nx ) % ny;
        const unsigned int iz = ui / ( unsigned(nx) * ny );
        point( i , ( size_t( iz ? nz - iz : 0 ) * ny + ( iy ? ny - iy : 0 ) ) * nx + ( ix ? nx - ix : 0 ) ); // -k
      }
    }
  };

  // Total reciprocal virial : sum over the k points of pppm_virial_factors(k) . s.G(k).|rho(k)|^2, called with rho(k) before G is applied
  // (the same sum as the per particle virials, without their 3 backward FFTs).
  // Two levels of partial sums, CHUNK terms per thread, then the host adds the last ones.
  struct PPPMVirialSumFunc
  {
    static constexpr size_t CHUNK = 256;
    const Complexd * __restrict__ rho = nullptr;        // null : second level, sums of src
    const double * __restrict__ influence = nullptr;
    const double * __restrict__ kvec_x = nullptr;
    const double * __restrict__ kvec_y = nullptr;
    const double * __restrict__ kvec_z = nullptr;
    const double * __restrict__ src = nullptr;          // [6]
    double * __restrict__ dst = nullptr;                // [6] per thread
    double g_ewald = 0.0;
    size_t n = 0;                                       // number of terms
    bool strided = false;                               // GPU : consecutive threads read consecutive terms
    static inline size_t threads( size_t n ) { return ( n + CHUNK - 1 ) / CHUNK; }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t t ) const
    {
      const size_t nt = ( n + CHUNK - 1 ) / CHUNK;
      double v[6] = { 0.,0.,0.,0.,0.,0. };
      for( size_t c = 0 ; c < CHUNK ; c++ )
      {
        const size_t i = strided ? size_t(t) + c * nt : size_t(t) * CHUNK + c;
        if( i >= n ) break;
        if( rho != nullptr )
        {
          double factors[6];
          pppm_virial_factors( kvec_x[i] , kvec_y[i] , kvec_z[i] , g_ewald , factors );
          const double w = influence[i] * ( rho[i].r * rho[i].r + rho[i].i * rho[i].i );
          for( int q = 0 ; q < 6 ; q++ ) v[q] += w * factors[q];
        }
        else for( int q = 0 ; q < 6 ; q++ ) v[q] += src[ 6*i + q ];
      }
      for( int q = 0 ; q < 6 ; q++ ) dst[ 6*t + q ] = v[q];
    }
  };

  // ------------- distributed mesh : pack / unpack through index maps -------------

  // pack / unpack loops skip this rank's own segment [skip_lo, skip_lo+skip_n) of the index map, copied directly
  // (PPPMCopyAddRealFunc, PPPMCopyComplexFunc) : loop index i < total - skip_n
  ONIKA_HOST_DEVICE_FUNC inline size_t pppm_skip_own( size_t i, size_t skip_lo, size_t skip_n ) { return i < skip_lo ? i : i + skip_n; }

  struct PPPMPackRealFunc
  {
    const double * __restrict__ src = nullptr;
    const size_t * __restrict__ idx = nullptr;
    double * __restrict__ buf = nullptr;
    size_t skip_lo = 0, skip_n = 0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const { const size_t j = pppm_skip_own( i , skip_lo , skip_n ); buf[j] = src[ idx[j] ]; }
  };

  // several sources may map to the same destination point (several bricks) : atomic adds
  struct PPPMUnpackAddRealFunc
  {
    double * __restrict__ dst = nullptr;
    const size_t * __restrict__ idx = nullptr;
    const double * __restrict__ buf = nullptr;
    size_t skip_lo = 0, skip_n = 0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const { const size_t j = pppm_skip_own( i , skip_lo , skip_n ); ONIKA_CU_ATOMIC_ADD( dst[ idx[j] ] , buf[j] ); }
  };

  // own points, from the send map to the receive map (both list them in the same order)
  struct PPPMCopyAddRealFunc
  {
    const double * __restrict__ src = nullptr;
    const size_t * __restrict__ sidx = nullptr;
    double * __restrict__ dst = nullptr;
    const size_t * __restrict__ didx = nullptr;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const { ONIKA_CU_ATOMIC_ADD( dst[ didx[i] ] , src[ sidx[i] ] ); }
  };

  static constexpr int PPPM_MAX_PACK_MESHES = 3;

  // K complex meshes packed point by point : buf[i*K+k] = src[k][idx[i]]
  struct PPPMPackComplexFunc
  {
    const Complexd * src[PPPM_MAX_PACK_MESHES] = { nullptr , nullptr , nullptr };
    int K = 1;
    const size_t * __restrict__ idx = nullptr;
    Complexd * __restrict__ buf = nullptr;
    size_t skip_lo = 0, skip_n = 0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const
    {
      const size_t ii = pppm_skip_own( i , skip_lo , skip_n );
      const size_t j = idx[ii];
      for( int k = 0 ; k < K ; k++ ) buf[ ii*K + k ] = src[k][j];
    }
  };

  struct PPPMUnpackComplexFunc
  {
    Complexd * dst[PPPM_MAX_PACK_MESHES] = { nullptr , nullptr , nullptr };
    int K = 1;
    const size_t * __restrict__ idx = nullptr;
    const Complexd * __restrict__ buf = nullptr;
    size_t skip_lo = 0, skip_n = 0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const
    {
      const size_t ii = pppm_skip_own( i , skip_lo , skip_n );
      const size_t j = idx[ii];
      for( int k = 0 ; k < K ; k++ ) dst[k][j] = buf[ ii*K + k ];
    }
  };

  struct PPPMCopyComplexFunc
  {
    const Complexd * src[PPPM_MAX_PACK_MESHES] = { nullptr , nullptr , nullptr };
    Complexd * dst[PPPM_MAX_PACK_MESHES] = { nullptr , nullptr , nullptr };
    int K = 1;
    const size_t * __restrict__ sidx = nullptr;
    const size_t * __restrict__ didx = nullptr;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ssize_t i ) const
    {
      const size_t a = sidx[i], b = didx[i];
      for( int k = 0 ; k < K ; k++ ) dst[k][b] = src[k][a];
    }
  };

  // Work array : device memory when the kernels run on a GPU (not accessible from the host), else host memory.
  // Contents are lost when it grows.
  template<class T>
  struct PPPMArray
  {
    EllBuffer<T> m_buf;
    size_t m_size = 0;
    bool m_gpu = false;
    inline void resize( size_t n , bool gpu )
    {
      if( gpu != m_gpu ) m_buf.release();
      m_gpu = gpu;
      if( n > 0 ) m_buf.reserve( n , gpu );
      m_size = n;
    }
    inline size_t size() const { return m_size; }
    inline T* data() const { return m_buf.data(); }
    inline void copy_from_host( const T* src ) const { copy( m_buf.data() , src ); }
    inline void copy_to_host( T* dst ) const { copy( dst , m_buf.data() ); }
  private:
    inline void copy( T* dst , const T* src ) const
    {
      if( m_size == 0 ) return;
#     ifdef ONIKA_CUDA_VERSION
      if( m_buf.m_device ) { ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( dst , src , m_size * sizeof(T) ) ); ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() ); return; }
#     endif
      std::copy( src , src + m_size , dst );
    }
  };

  // Message buffer : data() is read and written by the kernels, mpi_data() is given to MPI.
  // - GPU-aware MPI : the same device memory for both.
  // - discrete GPU without it : device memory for the kernels, pinned host memory for MPI, copied by copy_to_mpi / copy_from_mpi.
  //   Kernels working directly in pinned host memory reach only 0.5 GB/s through PCIe (A100).
  // - AMD APU (MI300A) without it : pinned host memory for both, the GPU reads it at full speed.
  // - no GPU : host memory for both.
  // Never managed memory : Cray MPICH fails on it between two ranks of a node.
  struct PPPMMessageBuffer
  {
    EllBuffer<double> m_dev;
    EllPinnedBytes m_pin;
    std::vector<double> m_host;
    double * m_ptr = nullptr;
    double * m_mpi_ptr = nullptr;
    inline void resize( size_t n , bool gpu , bool aware )
    {
      if( n == 0 ) return; // e.g. a rank whose mesh points are all in the vacuum of a slab
#     ifdef ONIKA_HIP_VERSION
      const bool device = gpu && ( aware || ! integrated_gpu() );
#     else
      const bool device = gpu;
#     endif
      const bool pinned = gpu && ! aware;
      if( device )
      {
        m_dev.reserve( n , true );
        if( ! m_dev.m_device ) fatal_error() << "coulombic_pppm : no device memory for the MPI buffers" << std::endl;
      }
      if( pinned ) m_pin.reserve( n * sizeof(double) );
      if( ! gpu && m_host.size() < n ) m_host.resize( n );
      m_mpi_ptr = pinned ? reinterpret_cast<double*>( m_pin.m_ptr ) : ( gpu ? m_dev.data() : m_host.data() );
      m_ptr = device ? m_dev.data() : m_mpi_ptr;
    }
    inline double* data() const { return m_ptr; }
    inline double* mpi_data() const { return m_mpi_ptr; }

    // the n first values, except [skip_lo, skip_lo+skip_n) (this rank's own points, never sent)
    inline void copy_to_mpi( size_t n , size_t skip_lo , size_t skip_n ) const { copy( m_mpi_ptr , m_ptr , n , skip_lo , skip_n ); }
    inline void copy_from_mpi( size_t n , size_t skip_lo , size_t skip_n ) const { copy( m_ptr , m_mpi_ptr , n , skip_lo , skip_n ); }
  private:
#   ifdef ONIKA_HIP_VERSION
    static inline bool integrated_gpu()
    {
      static const bool integrated = [] { int i = 0; ONIKA_CU_CHECK_ERRORS( ONIKA_CU_GET_DEVICE_ATTRIBUTE( &i , onikaDevAttrIntegrated , 0 ) ); return i != 0; }();
      return integrated;
    }
#   endif
    static inline void copy( double* dst , const double* src , size_t n , size_t skip_lo , size_t skip_n )
    {
      if( dst == src ) return;
#     ifdef ONIKA_CUDA_VERSION
      const size_t after = skip_lo + skip_n;
      if( skip_lo > 0 ) { ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( dst , src , skip_lo * sizeof(double) ) ); }
      if( n > after ) { ONIKA_CU_CHECK_ERRORS( ONIKA_CU_MEMCPY( dst + after , src + after , ( n - after ) * sizeof(double) ) ); }
      ONIKA_CU_CHECK_ERRORS( ONIKA_CU_DEVICE_SYNCHRONIZE() );
#     endif
    }
  };

}
}

namespace onika
{
  namespace parallel
  {
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMInfluenceFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMVirialSumFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMZeroFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMSumThreadMeshesFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMLoadDensityFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMApplyInfluenceFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMPairFactorFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMPackRealFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMUnpackAddRealFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMPackComplexFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMUnpackComplexFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMCopyAddRealFunc > { static inline constexpr bool CudaCompatible = true; };
    template<> struct ParallelForFunctorTraits< exaStamp::PPPMCopyComplexFunc > { static inline constexpr bool CudaCompatible = true; };
  }
}

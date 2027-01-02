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

// PPPM, particle <-> mesh kernels : charge assignment and interpolation of the field on order^3 mesh points per particle,
// slab correction, self energy. Particle functors for compute_cell_particles.

#include <exaStamp/potential/coulombic/pppm.h>
#include <exaStamp/potential/coulombic/species_charges.h>
#include <exanb/core/grid.h>
#include <exanb/compute/compute_cell_particles.h>
#include <onika/cuda/cuda.h>
#include <omp.h>

namespace exaStamp
{
inline namespace coulombic_ewald
{
  using namespace exanb;

  // mesh points and 1D weights of one particle
  struct PPPMStencil
  {
    int first_x, first_y, first_z; // first mesh point, unwrapped global mesh indices
    int ix, iy, iz;                // the same point in the mesh view (see ReadOnlyPPPMParameters::set_brick)
    double tx, ty, tz;             // argument of the weight polynomials, in [-1/2,1/2]
    double wx[pppm_constants::MAX_ORDER];
    double wy[pppm_constants::MAX_ORDER];
    double wz[pppm_constants::MAX_ORDER];
  };

  ONIKA_HOST_DEVICE_FUNC inline int pppm_wrap( int i, int n ) { i %= n; return i < 0 ? i + n : i; }

  // one direction, particle at u (mesh units) : central mesh point and distance t to the center of the stencil.
  // odd order : stencil centered on the nearest mesh point, even order : on the middle of the mesh interval holding u
  ONIKA_HOST_DEVICE_FUNC inline int pppm_stencil_center( int order, double u, double& t )
  {
    const double to_nearest = ( order % 2 ) ? 0.5 : 0.0;
    const int center = static_cast<int>( floor( u + to_nearest ) );
    t = center + ( 0.5 - to_nearest ) - u;
    return center;
  }

  // r is the particle position in grid space (real position = xform . r)
  ONIKA_HOST_DEVICE_FUNC inline void pppm_stencil( const ReadOnlyPPPMParameters& p, const Vec3d& r, PPPMStencil& st )
  {
    const int before = ( p.order - 1 ) / 2; // mesh points before the central one
    st.first_x = pppm_stencil_center( p.order , ( r.x - p.origin.x ) * p.mesh_per_length.x , st.tx ) - before;
    st.first_y = pppm_stencil_center( p.order , ( r.y - p.origin.y ) * p.mesh_per_length.y , st.ty ) - before;
    st.first_z = pppm_stencil_center( p.order , ( r.z - p.origin.z ) * p.mesh_per_length.z , st.tz ) - before;
    st.ix = p.wrap_x ? pppm_wrap( st.first_x , p.nx ) : st.first_x - p.brick_x0;
    st.iy = p.wrap_y ? pppm_wrap( st.first_y , p.ny ) : st.first_y - p.brick_y0;
    st.iz = p.wrap_z ? pppm_wrap( st.first_z , p.nz ) : st.first_z - p.brick_z0;
    for( int i = 0 ; i < p.order ; i++ )
    {
      double x = 0.0, y = 0.0, z = 0.0;
      for( int l = p.order-1 ; l >= 0 ; l-- )
      {
        const double c = p.weight_poly[l][i];
        x = c + x * st.tx;
        y = c + y * st.ty;
        z = c + z * st.tz;
      }
      st.wx[i] = x; st.wy[i] = y; st.wz[i] = z;
    }
  }

  // derivatives of the 1D weights with respect to tx, ty, tz
  ONIKA_HOST_DEVICE_FUNC inline void pppm_stencil_derivative( const ReadOnlyPPPMParameters& p, const PPPMStencil& st,
                                                             double dwx[pppm_constants::MAX_ORDER], double dwy[pppm_constants::MAX_ORDER], double dwz[pppm_constants::MAX_ORDER] )
  {
    for( int i = 0 ; i < p.order ; i++ )
    {
      double x = 0.0, y = 0.0, z = 0.0;
      for( int l = p.order-1 ; l >= 1 ; l-- )
      {
        const double c = l * p.weight_poly[l][i];
        x = c + x * st.tx;
        y = c + y * st.ty;
        z = c + z * st.tz;
      }
      dwx[i] = x; dwy[i] = y; dwz[i] = z;
    }
  }

  // index of the first point of the mesh row holding the stencil points (j,k) along y and z
  ONIKA_HOST_DEVICE_FUNC inline size_t pppm_stencil_row( const ReadOnlyPPPMParameters& p, const PPPMStencil& st, int j, int k )
  {
    int iy = st.iy + j; if( iy >= p.brick_ny ) iy -= p.brick_ny;
    int iz = st.iz + k; if( iz >= p.brick_nz ) iz -= p.brick_nz;
    return ( size_t(iz) * p.brick_ny + iy ) * p.brick_nx;
  }

  // position in this row of the stencil point i along x
  ONIKA_HOST_DEVICE_FUNC inline int pppm_stencil_column( const ReadOnlyPPPMParameters& p, const PPPMStencil& st, int i )
  {
    const int ix = st.ix + i;
    return ix >= p.brick_nx ? ix - p.brick_nx : ix;
  }

  // slab correction (EW3DC) for one particle at real height z : force along z and per particle energy, internal units
  ONIKA_HOST_DEVICE_FUNC inline double pppm_slab_force_z( const ReadOnlyPPPMParameters& p, double q, double z )
  {
    return COULOMB_CONSTANT * ( -4.0*M_PI / p.volume ) * q * ( p.dipole - p.qsum * z );
  }
  ONIKA_HOST_DEVICE_FUNC inline double pppm_slab_energy( const ReadOnlyPPPMParameters& p, double q, double z )
  {
    return COULOMB_CONSTANT * (2.0*M_PI) / p.volume * q * ( z * p.dipole - 0.5 * ( p.dipole_z2 + p.qsum * z * z ) - p.qsum * p.slab_height * p.slab_height / 12.0 );
  }

  // self energy + neutralizing background energy of one particle with charge q, internal units
  ONIKA_HOST_DEVICE_FUNC inline double pppm_self_energy( const ReadOnlyPPPMParameters& p, double q )
  {
    return - COULOMB_CONSTANT * ( p.g_ewald / sqrt(M_PI) * q * q + 0.5 * M_PI * q * p.qsum / ( p.g_ewald * p.g_ewald * p.volume ) );
  }

  using PPPMCharges = SpeciesChargesTmpl<4>; // read once per particle ; kernel objects are limited to 1 KB

  template<bool PerAtomCharge, class ChargeOrTypeT>
  ONIKA_HOST_DEVICE_FUNC inline double pppm_particle_charge( const PPPMCharges& type_charge, ChargeOrTypeT ct )
  {
    if constexpr ( PerAtomCharge ) return ct;
    else return type_charge[ct];
  }

  // charge assignment : charge density on the mesh.
  // GPU : atomic adds into m_density. CPU with several OpenMP threads (m_thread_density set) : each thread adds into
  // its own mesh (m_nthreads meshes, m_mesh_size apart), summed afterwards by PPPMSumThreadMeshesFunc. CPU with one thread :
  // plain adds into m_density.
  template<bool PerAtomCharge>
  struct PPPMSpreadFunc
  {
    ReadOnlyPPPMParameters p;
    PPPMCharges m_type_charge;
    double * __restrict__ m_density = nullptr;
    double * __restrict__ m_thread_density = nullptr;
    int m_nthreads = 0;
    size_t m_mesh_size = 0;

    template<bool Atomic>
    ONIKA_HOST_DEVICE_FUNC inline void spread( double * __restrict__ mesh, double density, const PPPMStencil& st ) const
    {
      for( int k = 0 ; k < p.order ; k++ )
      {
        const double density_z = density * st.wz[k];
        for( int j = 0 ; j < p.order ; j++ )
        {
          const double density_yz = density_z * st.wy[j];
          double * __restrict__ row = mesh + pppm_stencil_row( p , st , j , k );
          for( int i = 0 ; i < p.order ; i++ )
          {
            const int column = pppm_stencil_column( p , st , i );
            if constexpr ( Atomic ) { ONIKA_CU_ATOMIC_ADD( row[column] , density_yz * st.wx[i] ); }
            else row[column] += density_yz * st.wx[i];
          }
        }
      }
    }

    template<class ChargeOrTypeT>
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double rx, double ry, double rz, ChargeOrTypeT ct ) const
    {
      const double q = pppm_particle_charge<PerAtomCharge>( m_type_charge , ct );
      if( q == 0.0 ) return;
      PPPMStencil st;
      pppm_stencil( p , Vec3d{rx,ry,rz} , st );
      const double density = q * p.inv_mesh_volume;
#     ifndef ONIKA_GPU_DEVICE_COMPILE
      if( m_nthreads == 1 || m_thread_density != nullptr )
      {
        double * mesh = m_density;
        if( m_thread_density != nullptr )
        {
          const int t = omp_get_thread_num();
          if( t >= m_nthreads ) onika::fatal_error() << "PPPMSpreadFunc : thread "<<t<<" out of "<<m_nthreads<<" thread meshes"<<std::endl;
          mesh = m_thread_density + size_t(t) * m_mesh_size;
        }
        spread<false>( mesh , density , st );
        return;
      }
#     endif
      spread<true>( m_density , density , st );
    }
  };

  // slab correction : sum of q.z and q.z^2 over local particles, z = real height
  template<bool PerAtomCharge>
  struct PPPMSlabDipoleFunc
  {
    PPPMCharges m_type_charge;
    double * __restrict__ m_sum = nullptr; // [ sum q.z , sum q.z^2 ]
    double m_z_scale = 1.0;
    template<class ChargeOrTypeT>
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double rz, ChargeOrTypeT ct ) const
    {
      const double q = pppm_particle_charge<PerAtomCharge>( m_type_charge , ct );
      const double z = m_z_scale * rz;
      ONIKA_CU_ATOMIC_ADD( m_sum[0] , q * z );
      ONIKA_CU_ATOMIC_ADD( m_sum[1] , q * z * z );
    }
  };

  // distributed mesh : bounds of the local particles' stencils, unwrapped mesh indices : [xmin,ymin,zmin,xmax,ymax,zmax] (inclusive)
  struct PPPMBrickBoundsFunc
  {
    ReadOnlyPPPMParameters p;
    int * __restrict__ m_bounds = nullptr;
    template<class ChargeOrTypeT>
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double rx, double ry, double rz, ChargeOrTypeT ) const
    {
      PPPMStencil st;
      pppm_stencil( p , Vec3d{rx,ry,rz} , st );
      // most particles do not move the bounds: no atomic operation then
      const int lo[3] = { st.first_x , st.first_y , st.first_z };
      for( int d = 0 ; d < 3 ; d++ )
      {
        const int hi = lo[d] + p.order - 1;
        if( lo[d] < m_bounds[d] ) { ONIKA_CU_ATOMIC_MIN( m_bounds[d] , lo[d] ); }
        if( hi > m_bounds[3+d] ) { ONIKA_CU_ATOMIC_MAX( m_bounds[3+d] , hi ); }
      }
    }
  };

  // real space meshes interpolated back to particles. Two real meshes are stored in one complex mesh (real and
  // imaginary parts), as they come out of one backward FFT (see PPPMPairFactorFunc).
  struct PPPMMeshes
  {
    const Complexd * __restrict__ grad_xy = nullptr;     // ik : gradient of the potential along x (real) , y (imaginary)
    const Complexd * __restrict__ grad_z_pot = nullptr;  // ik : gradient along z (real) , potential for per particle energy (imaginary)
    const Complexd * __restrict__ potential = nullptr;   // ad : potential (real)
    const Complexd * __restrict__ virial[3] = { nullptr , nullptr , nullptr }; // (xx,yy) , (zz,xy) , (xz,yz)
  };

  // force on the particles from the gradient meshes (ik) or from the potential mesh (ad), per particle energy and virial with
  // the self and background corrections
  template<bool PerAtomCharge, bool ComputeEnergy, bool ComputeVirial>
  struct PPPMForceFunc
  {
    ReadOnlyPPPMParameters p;
    PPPMCharges m_type_charge;
    PPPMMeshes m_mesh;
    Mat3d m_virial_share = {0.,0.,0.,0.,0.,0.,0.,0.,0.}; // energy without per particle virial : total virial / number of particles

    // values interpolated at the position of the particle
    struct Interpolated
    {
      Vec3d field = {0.,0.,0.};
      double potential = 0.0;
      double virial[6] = {0.,0.,0.,0.,0.,0.}; // xx,yy,zz,xy,xz,yz
    };

    ONIKA_HOST_DEVICE_FUNC inline void add_virial( Interpolated& s, double w, size_t point ) const
    {
      for( int c = 0 ; c < 3 ; c++ )
      {
        const Complexd v = m_mesh.virial[c][point];
        s.virial[2*c]   += w * v.r;
        s.virial[2*c+1] += w * v.i;
      }
    }

    // field = - gradient meshes
    ONIKA_HOST_DEVICE_FUNC inline void interpolate_ik( const PPPMStencil& st, Interpolated& s ) const
    {
      for( int k = 0 ; k < p.order ; k++ )
        for( int j = 0 ; j < p.order ; j++ )
        {
          const double wyz = st.wz[k] * st.wy[j];
          const size_t row = pppm_stencil_row( p , st , j , k );
          for( int i = 0 ; i < p.order ; i++ )
          {
            const size_t point = row + pppm_stencil_column( p , st , i );
            const double w = wyz * st.wx[i];
            const Complexd grad_xy = m_mesh.grad_xy[point];
            const Complexd grad_z_pot = m_mesh.grad_z_pot[point];
            s.field.x -= w * grad_xy.r;
            s.field.y -= w * grad_xy.i;
            s.field.z -= w * grad_z_pot.r;
            if constexpr ( ComputeEnergy ) s.potential += w * grad_z_pot.i;
            if constexpr ( ComputeVirial ) add_virial( s , w , point );
          }
        }
    }

    // field = - gradient of the interpolated potential, through the derivatives of the weights (d/dt = - d/du)
    ONIKA_HOST_DEVICE_FUNC inline void interpolate_ad( const PPPMStencil& st, Interpolated& s ) const
    {
      double dwx[pppm_constants::MAX_ORDER], dwy[pppm_constants::MAX_ORDER], dwz[pppm_constants::MAX_ORDER];
      pppm_stencil_derivative( p , st , dwx , dwy , dwz );
      for( int k = 0 ; k < p.order ; k++ )
        for( int j = 0 ; j < p.order ; j++ )
        {
          const double wyz = st.wy[j] * st.wz[k], dwy_wz = dwy[j] * st.wz[k], wy_dwz = st.wy[j] * dwz[k];
          const size_t row = pppm_stencil_row( p , st , j , k );
          for( int i = 0 ; i < p.order ; i++ )
          {
            const size_t point = row + pppm_stencil_column( p , st , i );
            const double potential = m_mesh.potential[point].r;
            s.field.x += dwx[i] * wyz * potential;
            s.field.y += st.wx[i] * dwy_wz * potential;
            s.field.z += st.wx[i] * wy_dwz * potential;
            if constexpr ( ComputeEnergy ) s.potential += st.wx[i] * wyz * potential;
            if constexpr ( ComputeVirial ) add_virial( s , st.wx[i] * wyz , point );
          }
        }
      s.field.x *= p.mesh_per_real_length.x;
      s.field.y *= p.mesh_per_real_length.y;
      s.field.z *= p.mesh_per_real_length.z;
    }

    // diff ad : force of a particle on itself through the mesh, along direction d. u = distance to the first mesh point, in mesh units
    ONIKA_HOST_DEVICE_FUNC inline double self_force( double q, int d, double u ) const
    {
      return 2.0*q*q * ( p.self_force[2*d]*sin(2.0*M_PI*u) + p.self_force[2*d+1]*sin(4.0*M_PI*u) );
    }

    ONIKA_HOST_DEVICE_FUNC inline void compute( double q, double rx, double ry, double rz, Vec3d& f, double& ep, Mat3d& vir ) const
    {
      if( q == 0.0 ) return;
      PPPMStencil st;
      pppm_stencil( p , Vec3d{rx,ry,rz} , st );
      Interpolated s;
      const double qc = COULOMB_CONSTANT * q;
      if( p.diff_ad )
      {
        interpolate_ad( st , s );
        f.x -= COULOMB_CONSTANT * self_force( q , 0 , ( rx - p.origin.x ) * p.mesh_per_length.x );
        f.y -= COULOMB_CONSTANT * self_force( q , 1 , ( ry - p.origin.y ) * p.mesh_per_length.y );
        f.z -= COULOMB_CONSTANT * self_force( q , 2 , ( rz - p.origin.z ) * p.mesh_per_length.z );
      }
      else interpolate_ik( st , s );
      f.x += qc * s.field.x;
      f.y += qc * s.field.y;
      f.z += qc * s.field.z;
      if( p.slab )
      {
        const double z = p.slab_z_scale * rz;
        f.z += pppm_slab_force_z( p , q , z );
        if constexpr ( ComputeEnergy ) ep += pppm_slab_energy( p , q , z );
      }
      if constexpr ( ComputeEnergy ) ep += 0.5 * qc * s.potential + pppm_self_energy( p , q );
      if constexpr ( ComputeVirial )
      {
        const double h = 0.5 * qc;
        const double xy = h * s.virial[3], xz = h * s.virial[4], yz = h * s.virial[5];
        vir.m11 += h * s.virial[0]; vir.m12 += xy;              vir.m13 += xz;
        vir.m21 += xy;              vir.m22 += h * s.virial[1]; vir.m23 += yz;
        vir.m31 += xz;              vir.m32 += yz;              vir.m33 += h * s.virial[2];
      }
    }

    template<class ChargeOrTypeT>
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double & fx, double & fy, double & fz, double rx, double ry, double rz, ChargeOrTypeT ct ) const
    {
      static_assert( ! ComputeEnergy && ! ComputeVirial );
      Vec3d f = {0.,0.,0.}; double ep = 0.0; Mat3d vir;
      compute( pppm_particle_charge<PerAtomCharge>( m_type_charge , ct ) , rx, ry, rz, f, ep, vir );
      fx += f.x; fy += f.y; fz += f.z;
    }

    template<class ChargeOrTypeT>
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double & fx, double & fy, double & fz, double & ep, double rx, double ry, double rz, ChargeOrTypeT ct ) const
    {
      static_assert( ComputeEnergy && ! ComputeVirial );
      Vec3d f = {0.,0.,0.}; double e = 0.0; Mat3d vir;
      compute( pppm_particle_charge<PerAtomCharge>( m_type_charge , ct ) , rx, ry, rz, f, e, vir );
      fx += f.x; fy += f.y; fz += f.z; ep += e;
    }

    template<class ChargeOrTypeT>
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( double & fx, double & fy, double & fz, double & ep, Mat3d & virial, double rx, double ry, double rz, ChargeOrTypeT ct ) const
    {
      static_assert( ComputeEnergy );
      Vec3d f = {0.,0.,0.}; double e = 0.0; Mat3d vir = m_virial_share;
      compute( pppm_particle_charge<PerAtomCharge>( m_type_charge , ct ) , rx, ry, rz, f, e, vir );
      fx += f.x; fy += f.y; fz += f.z; ep += e; virial += vir;
    }
  };

}
}

namespace exanb
{
  template<bool PerAtomCharge> struct ComputeCellParticlesTraits< exaStamp::PPPMSpreadFunc<PerAtomCharge> >
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };

  template<> struct ComputeCellParticlesTraits< exaStamp::PPPMBrickBoundsFunc >
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };

  template<bool PerAtomCharge> struct ComputeCellParticlesTraits< exaStamp::PPPMSlabDipoleFunc<PerAtomCharge> >
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };

  template<bool PerAtomCharge, bool ComputeEnergy, bool ComputeVirial>
  struct ComputeCellParticlesTraits< exaStamp::PPPMForceFunc<PerAtomCharge,ComputeEnergy,ComputeVirial> >
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };
}

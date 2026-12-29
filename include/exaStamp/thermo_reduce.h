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

// Per-particle sums behind the thermodynamic state (mass, momentum, kinetic tensor, virial, potential energy,
// particle count, and for rigid molecules rotational energy and rotational degrees of freedom), computed with
// reduce_cell_particles (GPU when available) over the particles of the local sub-domain (no ghosts).
// A filter selects a subset of the particles: one particle type, members of a particle group, particles inside a
// region (see particle_regions), and/or particles that do not belong to excluded groups.
// One pass can also sum up to THERMO_MAX_TYPE_SLOTS consecutive particle types separately (per-species states).
//
// Shared by simulation_thermodynamic_state, simulation_thermodynamic_state_rigidmol, thermodynamic_state_subsets,
// avg_v_m, check_temperature and the init_temperature operators.

#include <exanb/compute/reduce_cell_particles.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/domain.h>
#include <exanb/grid_cell_particles/particle_region.h>
#include <onika/cuda/cuda.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/parallel_execution_context.h>
#include <onika/log.h>

#include <exaStamp/particle_group.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/thermo_state/thermodynamic_state.h>

#include <mpi.h>
#include <algorithm>
#include <string>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  // ---------------------------------------------------------------------------------------------------------
  // Sums. Entries [0,ATOM_COUNT) are used by atomic systems, [0,COUNT) by rigid molecules.
  // ---------------------------------------------------------------------------------------------------------
  struct ThermoSums
  {
    enum Index
    {
      MASS = 0 ,
      PX , PY , PZ ,                        // sum m v
      KXX , KYY , KZZ , KXY , KXZ , KYZ ,   // sum m v (x) v  (kinetic tensor x2, symmetric)
      V11 , V12 , V13 , V21 , V22 , V23 , V31 , V32 , V33 , // sum of per-particle virial
      EP ,                                  // sum of per-particle potential energy
      NPART ,                               // particle count
      ATOM_COUNT ,
      RX = ATOM_COUNT , RY , RZ ,           // rigid molecules: sum L_body^2 / I (rotational energy x2)
      NDX , NDY , NDZ ,                     // rigid molecules: rotational degrees of freedom
      COUNT
    };
    double s[COUNT] = {};
  };

  template<int N>
  ONIKA_HOST_DEVICE_FUNC inline void thermo_sums_atomic_add( ThermoSums& global , const ThermoSums& local )
  {
    for(int i=0;i<N;i++) { ONIKA_CU_ATOMIC_ADD( global.s[i] , local.s[i] ); }
  }

  // NT independent sums, one per particle type slot (NT=1: no split by type).
  // NT*sizeof(ThermoSums) must fit in the GPU kernel return buffer (onika GPUKernelExecutionScratch::MAX_RETURN_SIZE),
  // and the reduction functor, which holds a copy of the initial value, in onika's kernel functor size limit (1016 bytes):
  // NT=4 exceeds it.
  static inline constexpr int THERMO_MAX_TYPE_SLOTS = 3;

  template<int NT>
  struct ThermoSumsSlots
  {
    ThermoSums v[NT];
  };

  static_assert( sizeof(ThermoSumsSlots<THERMO_MAX_TYPE_SLOTS>) <= onika::parallel::GPUKernelExecutionScratch::MAX_RETURN_SIZE ,
                 "THERMO_MAX_TYPE_SLOTS too large for the GPU reduction return buffer" );

  // ---------------------------------------------------------------------------------------------------------
  // Particle filter
  // ---------------------------------------------------------------------------------------------------------
  struct ThermoParticleFilter
  {
    int m_type = -1;                 // keep only this particle type (-1: any)
    bool m_use_include = false;      // keep only members of m_include
    bool m_use_exclude = false;      // drop members of m_exclude
    bool m_use_region = false;       // keep only particles inside m_region
    ParticleGroupView m_include = {};
    ParticleGroupView m_exclude = {};
    ParticleRegionCSGShallowCopy m_region = {};

    inline bool is_active() const { return m_type >= 0 || m_use_include || m_use_exclude || m_use_region; }
    inline bool needs_id() const { return m_use_include || m_use_exclude; }

    ONIKA_HOST_DEVICE_FUNC inline bool accept( int type , uint64_t id ) const
    {
      if( m_type >= 0 && type != m_type ) return false;
      if( m_use_include && ! m_include.contains(id) ) return false;
      if( m_use_exclude && m_exclude.contains(id) ) return false;
      return true;
    }

    ONIKA_HOST_DEVICE_FUNC inline bool accept( int type , uint64_t id , const Vec3d& r ) const
    {
      if( ! accept( type , id ) ) return false;
      if( m_use_region && ! m_region.contains( r , id ) ) return false;
      return true;
    }
  };

  // Region filter from a region expression (see particle_regions). Builds the expression on first use; the
  // returned view points into region and regions, which must outlive the reduction.
  inline ParticleRegionCSGShallowCopy thermo_region_view( ParticleRegionCSG& region , const ParticleRegions* regions , const char* caller )
  {
    if( regions == nullptr )
    {
      fatal_error() << caller << ": region '" << region.m_user_expr << "' is set, but particle_regions has no value" << std::endl;
    }
    if( region.m_nb_operands == 0 ) { region.build_from_expression_string( regions->data() , regions->size() ); }
    return ParticleRegionCSGShallowCopy{ region };
  }

  // ---------------------------------------------------------------------------------------------------------
  // Reduction functor. Fields are read from the cells, depending on the grid's fields (compile time).
  // ---------------------------------------------------------------------------------------------------------
  enum class ThermoReduceMode
  {
    MOMENTUM ,  // mass and momentum only (entries MASS, PX, PY, PZ)
    ATOMS ,     // entries [0,ATOM_COUNT)
    RIGIDMOL    // all entries
  };

  // number of ThermoSums entries filled in a mode
  template<ThermoReduceMode Mode>
  static inline constexpr int thermo_reduce_nsums = ( Mode == ThermoReduceMode::RIGIDMOL ) ? int(ThermoSums::COUNT)
                                                  : ( ( Mode == ThermoReduceMode::ATOMS ) ? int(ThermoSums::ATOM_COUNT) : int(ThermoSums::PZ) + 1 );

  template<class CellsT, bool HasType, bool HasEp, bool HasVirial, bool HasId, ThermoReduceMode Mode, int NT = 1>
  struct ThermoReduceFunctor
  {
    static_assert( NT >= 1 && NT <= THERMO_MAX_TYPE_SLOTS );
    static inline constexpr bool Rigid = ( Mode == ThermoReduceMode::RIGIDMOL );
    static inline constexpr bool Full = ( Mode != ThermoReduceMode::MOMENTUM );
    static inline constexpr int NSUMS = thermo_reduce_nsums<Mode>;
    using ResultT = ThermoSumsSlots<NT>;

    CellsT m_cells;
    const double * __restrict__ m_type_mass = nullptr;
    const Vec3d * __restrict__ m_type_minert = nullptr; // rigid molecules only
    ThermoParticleFilter m_filter = {};
    bool m_use_filter = false;
    int m_type_base = 0; // NT>1: slot i sums the particles of type m_type_base+i, other types are skipped

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ResultT& ls, IJK, size_t cell, unsigned int p, reduce_thread_local_t={} ) const
    {
      const auto & c = m_cells[cell];
      int t = 0;
      if constexpr ( HasType ) { t = c[field::type][p]; }
      int slot = 0;
      if constexpr ( NT > 1 )
      {
        slot = t - m_type_base;
        if( slot < 0 || slot >= NT ) return;
      }
      if( m_use_filter )
      {
        uint64_t id = 0;
        if constexpr ( HasId ) { id = c[field::id][p]; }
        if( m_filter.m_use_region )
        {
          if( ! m_filter.accept( t , id , Vec3d{ c[field::rx][p] , c[field::ry][p] , c[field::rz][p] } ) ) return;
        }
        else if( ! m_filter.accept( t , id ) ) return;
      }
      ThermoSums& l = ls.v[slot];

      const double m = m_type_mass[t];
      const double vx = c[field::vx][p];
      const double vy = c[field::vy][p];
      const double vz = c[field::vz][p];

      l.s[ThermoSums::MASS] += m;
      l.s[ThermoSums::PX] += m * vx;
      l.s[ThermoSums::PY] += m * vy;
      l.s[ThermoSums::PZ] += m * vz;
      if constexpr ( ! Full ) { return; }
      l.s[ThermoSums::KXX] += m * vx * vx;
      l.s[ThermoSums::KYY] += m * vy * vy;
      l.s[ThermoSums::KZZ] += m * vz * vz;
      l.s[ThermoSums::KXY] += m * vx * vy;
      l.s[ThermoSums::KXZ] += m * vx * vz;
      l.s[ThermoSums::KYZ] += m * vy * vz;
      if constexpr ( HasVirial )
      {
        const Mat3d& v = c[field::virial][p];
        l.s[ThermoSums::V11] += v.m11; l.s[ThermoSums::V12] += v.m12; l.s[ThermoSums::V13] += v.m13;
        l.s[ThermoSums::V21] += v.m21; l.s[ThermoSums::V22] += v.m22; l.s[ThermoSums::V23] += v.m23;
        l.s[ThermoSums::V31] += v.m31; l.s[ThermoSums::V32] += v.m32; l.s[ThermoSums::V33] += v.m33;
      }
      if constexpr ( HasEp ) { l.s[ThermoSums::EP] += c[field::ep][p]; }
      l.s[ThermoSums::NPART] += 1.0;

      if constexpr ( Rigid )
      {
        // angular momentum in the body frame (omega=angmom/minert, Er=omega*omega*minert)
        const auto& q = c[field::orient][p];
        Mat3d r;
        r.m11 = q.w*q.w + q.x*q.x - q.y*q.y - q.z*q.z;
        r.m22 = q.w*q.w - q.x*q.x + q.y*q.y - q.z*q.z;
        r.m33 = q.w*q.w - q.x*q.x - q.y*q.y + q.z*q.z;
        r.m12 = 2.0 * ( q.x*q.y + q.w*q.z );
        r.m21 = 2.0 * ( q.x*q.y - q.w*q.z );
        r.m13 = 2.0 * ( q.x*q.z - q.w*q.y );
        r.m31 = 2.0 * ( q.x*q.z + q.w*q.y );
        r.m23 = 2.0 * ( q.y*q.z + q.w*q.x );
        r.m32 = 2.0 * ( q.y*q.z - q.w*q.x );
        const Vec3d L = r * c[field::angmom][p];
        const Vec3d I = m_type_minert[t];
        if( I.x > 0. ) { l.s[ThermoSums::RX] += L.x*L.x/I.x; l.s[ThermoSums::NDX] += 1.; }
        if( I.y > 0. ) { l.s[ThermoSums::RY] += L.y*L.y/I.y; l.s[ThermoSums::NDY] += 1.; }
        if( I.z > 0. ) { l.s[ThermoSums::RZ] += L.z*L.z/I.z; l.s[ThermoSums::NDZ] += 1.; }
      }
    }

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ResultT& g, const ResultT& l, reduce_thread_block_t ) const
    {
      for(int i=0;i<NT;i++) thermo_sums_atomic_add<NSUMS>( g.v[i] , l.v[i] );
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ResultT& g, const ResultT& l, reduce_global_t ) const
    {
      for(int i=0;i<NT;i++) thermo_sums_atomic_add<NSUMS>( g.v[i] , l.v[i] );
    }
  };

}

namespace exanb
{
  template<class CellsT, bool HasType, bool HasEp, bool HasVirial, bool HasId, exaStamp::ThermoReduceMode Mode, int NT>
  struct ReduceCellParticlesTraits< exaStamp::ThermoReduceFunctor<CellsT,HasType,HasEp,HasVirial,HasId,Mode,NT> >
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool RequiresCellParticleIndex = true;
    static inline constexpr bool CudaCompatible = true;
  };
}

namespace exaStamp
{

  // ---------------------------------------------------------------------------------------------------------
  // Per-type tables (device accessible), refreshed only when the species change
  // ---------------------------------------------------------------------------------------------------------
  struct ThermoTypeTables
  {
    onika::memory::CudaMMVector<double> m_mass;
    onika::memory::CudaMMVector<Vec3d> m_minert;

    inline void update( const ParticleSpecies& species )
    {
      const size_t n = std::max( species.size() , size_t(1) );
      bool changed = ( m_mass.size() != n );
      for(size_t i=0; !changed && i<species.size(); i++)
      {
        changed = ( m_mass[i] != species[i].m_mass ) || ( m_minert[i].x != species[i].m_minert.x )
               || ( m_minert[i].y != species[i].m_minert.y ) || ( m_minert[i].z != species[i].m_minert.z );
      }
      if( ! changed ) return;
      m_mass.assign( n , 0.0 );
      m_minert.assign( n , Vec3d{0.,0.,0.} );
      for(size_t i=0;i<species.size();i++) { m_mass[i] = species[i].m_mass; m_minert[i] = species[i].m_minert; }
    }
  };

  // Membership view of one or several particle groups. A single group is used as is; several groups are merged
  // into a sorted id list, rebuilt only when the group names or the groups' id lists change.
  struct ThermoGroupIdCache
  {
    onika::memory::CudaMMVector<uint64_t> m_ids;
    std::vector<std::string> m_names;
    std::vector< std::pair<const uint64_t*,size_t> > m_signature;

    inline ParticleGroupView view( const ParticleGroups* groups , const std::vector<std::string>& names , const char* caller )
    {
      std::vector< std::pair<const uint64_t*,size_t> > signature;
      for(const auto& name : names)
      {
        if( groups == nullptr || groups->find(name) == groups->end() )
        {
          fatal_error() << caller << ": particle group '" << name << "' is not defined (see particle_group)" << std::endl;
        }
        const auto& g = groups->at(name).m_ids;
        signature.push_back( { g.data() , g.size() } );
      }
      if( names.size() == 1 ) { return make_particle_group_view( groups->at(names[0]) ); }
      if( names != m_names || signature != m_signature )
      {
        m_ids.clear();
        for(const auto& name : names) { const auto& g = groups->at(name).m_ids; m_ids.insert( m_ids.end() , g.begin() , g.end() ); }
        std::sort( m_ids.begin() , m_ids.end() );
        m_ids.erase( std::unique( m_ids.begin() , m_ids.end() ) , m_ids.end() );
        m_names = names;
        m_signature = signature;
      }
      return ParticleGroupView{ m_ids.data() , m_ids.size() };
    }
  };

  // Filter shared by the whole-system operators: keep only the members of include_groups (if not empty; a particle
  // in any of them is kept), drop the members of exclude_groups, keep only particles inside region (if not null).
  // groups and regions may be null when unused.
  inline ThermoParticleFilter thermo_make_filter( ThermoGroupIdCache& include_cache , const std::vector<std::string>& include_groups ,
                                                  ThermoGroupIdCache& exclude_cache , const ParticleGroups* groups , const std::vector<std::string>& exclude_groups ,
                                                  ParticleRegionCSG* region , const ParticleRegions* regions , const char* caller )
  {
    ThermoParticleFilter filter = {};
    if( ! include_groups.empty() )
    {
      filter.m_use_include = true;
      filter.m_include = include_cache.view( groups , include_groups , caller );
    }
    if( ! exclude_groups.empty() )
    {
      filter.m_use_exclude = true;
      filter.m_exclude = exclude_cache.view( groups , exclude_groups , caller );
    }
    if( region != nullptr )
    {
      filter.m_use_region = true;
      filter.m_region = thermo_region_view( *region , regions , caller );
    }
    return filter;
  }

  // Tells if reduce_cell_particles runs functor type FuncT on the GPU with this execution context, i.e. if a cells
  // pointer stored in the functor has to come from Grid::kernel_cells(true) (device side of the mirrored arrays).
  template<class FuncT>
  inline bool reduce_on_gpu( const onika::parallel::ParallelExecutionContext* exec_ctx )
  {
    return ReduceCellParticlesTraits<FuncT>::CudaCompatible && exec_ctx != nullptr
        && exec_ctx->has_gpu_context() && exec_ctx->gpu_context()->has_devices();
  }

  // ---------------------------------------------------------------------------------------------------------
  // Local (sub-domain) reduction. RIGIDMOL adds rotational energy and rotational degrees of freedom.
  // ---------------------------------------------------------------------------------------------------------
  template<ThermoReduceMode Mode, int NT, class GridT>
  inline ThermoSumsSlots<NT> thermo_reduce_local_slots( const GridT& grid , const ThermoTypeTables& tables , const ThermoParticleFilter& filter ,
                                                       int type_base , onika::parallel::ParallelExecutionContext* exec_ctx , const char* caller )
  {
    using CellParticles = typename GridT::CellParticles;
    static constexpr bool has_type   = CellParticles::template HasField<field::_type>::value;
    static constexpr bool has_ep     = CellParticles::template HasField<field::_ep>::value;
    static constexpr bool has_virial = CellParticles::template HasField<field::_virial>::value;
    static constexpr bool has_id     = CellParticles::template HasField<field::_id>::value;
    using CellsT = decltype( grid.cells() );
    using FuncT = ThermoReduceFunctor<CellsT,has_type,has_ep,has_virial,has_id,Mode,NT>;

    if( filter.needs_id() && ! has_id )
    {
      fatal_error() << caller << ": particle groups need the particle id field, this grid has none" << std::endl;
    }
    if( filter.m_type >= 0 && ! has_type && filter.m_type != 0 )
    {
      fatal_error() << caller << ": particle type filter on a grid without type field" << std::endl;
    }

    ThermoSumsSlots<NT> sums = {};
    if( grid.number_of_cells() == 0 ) return sums;

    FuncT func = { grid.kernel_cells( reduce_on_gpu<FuncT>( exec_ctx ) ) , tables.m_mass.data() , tables.m_minert.data() , filter , filter.is_active() , type_base };
    reduce_cell_particles( grid , false , func , sums , FieldSet<>{} , exec_ctx );
    return sums;
  }

  template<ThermoReduceMode Mode, class GridT>
  inline ThermoSums thermo_reduce_local( const GridT& grid , const ThermoTypeTables& tables , const ThermoParticleFilter& filter ,
                                         onika::parallel::ParallelExecutionContext* exec_ctx , const char* caller )
  {
    return thermo_reduce_local_slots<Mode,1>( grid , tables , filter , 0 , exec_ctx , caller ).v[0];
  }

  // Per-type sums of types [0,ntypes), THERMO_MAX_TYPE_SLOTS types per pass. out must hold ntypes entries.
  // new_exec_ctx() returns a new execution context for each pass (an operator's parallel_execution_context()):
  // a context schedules a single parallel operation.
  template<ThermoReduceMode Mode, class GridT, class ExecCtxFuncT>
  inline void thermo_reduce_local_per_type( const GridT& grid , const ThermoTypeTables& tables , const ThermoParticleFilter& filter ,
                                            size_t ntypes , ThermoSums* out , ExecCtxFuncT new_exec_ctx , const char* caller )
  {
    static constexpr int NT = THERMO_MAX_TYPE_SLOTS;
    for(size_t base=0; base<ntypes; base+=NT)
    {
      const auto slots = thermo_reduce_local_slots<Mode,NT>( grid , tables , filter , int(base) , new_exec_ctx() , caller );
      for(size_t i=0; i<size_t(NT) && base+i<ntypes; i++) { out[base+i] = slots.v[i]; }
    }
  }

  // MPI sum (in place) of count ThermoSums, only the entries filled in Mode are exchanged
  template<ThermoReduceMode Mode>
  inline void thermo_sums_allreduce( ThermoSums* sums , size_t count , MPI_Comm comm )
  {
    static constexpr int N = thermo_reduce_nsums<Mode>;
    static_assert( sizeof(ThermoSums) == ThermoSums::COUNT * sizeof(double) );
    if( count == 0 ) return;
    if constexpr ( N == ThermoSums::COUNT )
    {
      MPI_Allreduce( MPI_IN_PLACE , sums , int(count * N) , MPI_DOUBLE , MPI_SUM , comm );
    }
    else
    {
      std::vector<double> buf( count * N );
      for(size_t i=0;i<count;i++) for(int j=0;j<N;j++) buf[i*N+j] = sums[i].s[j];
      MPI_Allreduce( MPI_IN_PLACE , buf.data() , int(buf.size()) , MPI_DOUBLE , MPI_SUM , comm );
      for(size_t i=0;i<count;i++) for(int j=0;j<N;j++) sums[i].s[j] = buf[i*N+j];
    }
  }

  inline double thermo_domain_volume( const Domain& domain )
  {
    double volume = 1.0;
    if( ! domain.xform_is_identity() )
    {
      Mat3d mat = domain.xform();
      Vec3d a { mat.m11, mat.m21, mat.m31 };
      Vec3d b { mat.m12, mat.m22, mat.m32 };
      Vec3d c { mat.m13, mat.m23, mat.m33 };
      volume = dot( cross(a,b) , c );
    }
    return volume * bounds_volume( domain.bounds() );
  }

  // ---------------------------------------------------------------------------------------------------------
  // Global sums -> ThermodynamicState (atomic systems)
  // ---------------------------------------------------------------------------------------------------------
  inline void thermo_sums_to_state( const ThermoSums& t , double volume , double potential_energy_shift , ThermodynamicState& st )
  {
    const double* s = t.s;
    const double mass = s[ThermoSums::MASS];
    const Vec3d momentum = { s[ThermoSums::PX] , s[ThermoSums::PY] , s[ThermoSums::PZ] };
    const Mat3d virial = { s[ThermoSums::V11] , s[ThermoSums::V12] , s[ThermoSums::V13] ,
                           s[ThermoSums::V21] , s[ThermoSums::V22] , s[ThermoSums::V23] ,
                           s[ThermoSums::V31] , s[ThermoSums::V32] , s[ThermoSums::V33] };
    const Mat3d ke_tensor = 0.5 * Mat3d{ s[ThermoSums::KXX] , s[ThermoSums::KXY] , s[ThermoSums::KXZ] ,
                                         s[ThermoSums::KXY] , s[ThermoSums::KYY] , s[ThermoSums::KYZ] ,
                                         s[ThermoSums::KXZ] , s[ThermoSums::KYZ] , s[ThermoSums::KZZ] };
    const Vec3d kinetic_energy = { ke_tensor.m11 , ke_tensor.m22 , ke_tensor.m33 };
    const size_t total_particles = static_cast<size_t>( s[ThermoSums::NPART] );

    // kinetic energy and kinetic tensor in the center of mass frame
    Vec3d temperature = { 0., 0., 0. };
    Mat3d ke_com = {};
    if( mass > 0. )
    {
      temperature = 2. * ( kinetic_energy - 0.5 * momentum * momentum / mass );
      ke_com      = 2. * ( ke_tensor      - 0.5 * tensor(momentum,momentum) / mass );
    }

    const Vec3d virdiag = { virial.m11 , virial.m22, virial.m33 };
    const Vec3d virdev  = { virial.m12 , virial.m13, virial.m23 };
    const Vec3d ke_diag = { ke_com.m11 , ke_com.m22, ke_com.m33 };
    const Vec3d ke_dev  = { ke_com.m12 , ke_com.m13, ke_com.m23 };

    st.set_virial( virial );
    st.set_ke_tensor( ke_com );
    st.set_pressure( ( ke_diag + virdiag ) / volume );
    st.set_deviator( ( ke_dev + virdev ) / volume );
    st.set_kinetic_energy( kinetic_energy );
    st.set_temperature( temperature );
    st.set_kinetic_momentum( momentum );
    st.set_potential_energy( s[ThermoSums::EP] + potential_energy_shift );
    st.set_internal_energy( 0. );
    st.set_chemical_energy( 0. );
    st.set_mass( mass );
    st.set_volume( volume );
    st.set_particle_count( total_particles );
  }

  // ---------------------------------------------------------------------------------------------------------
  // Global sums -> ThermodynamicState (rigid molecules)
  // ---------------------------------------------------------------------------------------------------------
  inline void thermo_sums_to_state_rigidmol( const ThermoSums& t , double volume , double potential_energy_shift , ThermodynamicState& st )
  {
    const double* s = t.s;
    const double mass = s[ThermoSums::MASS];
    const Vec3d momentum = { s[ThermoSums::PX] , s[ThermoSums::PY] , s[ThermoSums::PZ] };
    const Mat3d virial = { s[ThermoSums::V11] , s[ThermoSums::V12] , s[ThermoSums::V13] ,
                           s[ThermoSums::V21] , s[ThermoSums::V22] , s[ThermoSums::V23] ,
                           s[ThermoSums::V31] , s[ThermoSums::V32] , s[ThermoSums::V33] };
    const Vec3d kinetic_energy = 0.5 * Vec3d{ s[ThermoSums::KXX] , s[ThermoSums::KYY] , s[ThermoSums::KZZ] };
    const Vec3d rotational_energy = 0.5 * Vec3d{ s[ThermoSums::RX] , s[ThermoSums::RY] , s[ThermoSums::RZ] };
    const Vec3d ndof = { s[ThermoSums::NDX] , s[ThermoSums::NDY] , s[ThermoSums::NDZ] };
    const double n = s[ThermoSums::NPART];
    const size_t total_particles = static_cast<size_t>( n );

    Vec3d com_ke = { 0., 0., 0. };
    if( mass > 0. ) { com_ke = 0.5 * momentum * momentum / mass; }

    Vec3d kinetic_temperature = { 0., 0., 0. };
    if( n > 0. ) { kinetic_temperature = 2. * ( kinetic_energy - com_ke ) / n; }

    Vec3d rotational_temperature = {0., 0., 0.};
    if (ndof.x > 0) { rotational_temperature.x = 2. * rotational_energy.x / ndof.x ;}
    if (ndof.y > 0) { rotational_temperature.y = 2. * rotational_energy.y / ndof.y ;}
    if (ndof.z > 0) { rotational_temperature.z = 2. * rotational_energy.z / ndof.z ;}

    const Vec3d kinetic_energy_totale = kinetic_energy - com_ke + rotational_energy;
    Vec3d temperature = {0.,0.,0.};
    if( n + ndof.x > 0. ) temperature.x = 2. * kinetic_energy_totale.x / ( n + ndof.x );
    if( n + ndof.y > 0. ) temperature.y = 2. * kinetic_energy_totale.y / ( n + ndof.y );
    if( n + ndof.z > 0. ) temperature.z = 2. * kinetic_energy_totale.z / ( n + ndof.z );

    // molecular pressure and stress: translational kinetic tensor of the molecules in the center of mass frame
    // (sum m v (x) v - P (x) P / M, as for atoms) and molecular virial (sum F_I (x) R_I, see RigidMoleculeCompute)
    const Mat3d ke_tensor = 0.5 * Mat3d{ s[ThermoSums::KXX] , s[ThermoSums::KXY] , s[ThermoSums::KXZ] ,
                                         s[ThermoSums::KXY] , s[ThermoSums::KYY] , s[ThermoSums::KYZ] ,
                                         s[ThermoSums::KXZ] , s[ThermoSums::KYZ] , s[ThermoSums::KZZ] };
    Mat3d ke_com = {};
    if( mass > 0. ) { ke_com = 2. * ( ke_tensor - 0.5 * tensor(momentum,momentum) / mass ); }

    const Vec3d virdiag = { virial.m11 , virial.m22, virial.m33 };
    const Vec3d virdev  = { virial.m12 , virial.m13, virial.m23 };
    const Vec3d ke_diag = { ke_com.m11 , ke_com.m22, ke_com.m33 };
    const Vec3d ke_dev  = { ke_com.m12 , ke_com.m13, ke_com.m23 };

    st.set_virial( virial );
    st.set_ke_tensor( ke_com );
    st.set_pressure( ( ke_diag + virdiag ) / volume );
    st.set_deviator( ( ke_dev + virdev ) / volume );
    st.set_kinetic_energy( kinetic_energy );
    st.set_rotational_energy( rotational_energy );
    st.set_temperature( temperature );
    st.set_kinetic_temperature( kinetic_temperature );
    st.set_rotational_temperature( rotational_temperature );
    st.set_kinetic_momentum( momentum );
    st.set_potential_energy( s[ThermoSums::EP] + potential_energy_shift );
    st.set_internal_energy( 0. );
    st.set_chemical_energy( 0. );
    st.set_mass( mass );
    st.set_ndof( ndof );
    st.set_volume( volume );
    st.set_particle_count( total_particles );
  }

}

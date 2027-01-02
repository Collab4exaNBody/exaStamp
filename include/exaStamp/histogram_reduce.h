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

// Histogram of one per-particle quantity, shared by the histogram_* operators. The quantity is chosen at run time
// (HistogramQuantity), the particles can be filtered (species, particle groups, excluded groups, region), weighted
// by a second quantity, split per species, and velocities can be taken in the center of mass frame.
// The value interval comes from a min/max reduction (GPU when the device has double atomic min/max) unless given,
// and the bins are counted with atomic adds (GPU when available). Both passes use reduce_cell_particles with the
// cell/particle index, so that every field can be read without listing them in a field set.

#include <exanb/compute/reduce_cell_particles.h>
#include <exanb/core/histogram.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/stl_adaptors.h>
#include <onika/cuda/cuda_math.h>
#include <onika/memory/allocator.h>
#include <onika/physics/constants.h>

#include <exaStamp/thermo_reduce.h>
#include <exaStamp/histogram_set.h>

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  // ---------------------------------------------------------------------------------------------------------
  // Quantities
  // ---------------------------------------------------------------------------------------------------------
  enum class HistogramQuantity : int
  {
    NONE = 0 ,          // weight only: every particle counts 1
    EP , CHARGE ,
    VX , VY , VZ , FX , FY , FZ , RX , RY , RZ ,
    VNORM , FNORM , VNORM2 , FNORM2 ,
    MV2 ,               // m |v|^2 (twice the kinetic energy)
    MASS ,
    TEMPERATURE ,       // m |v|^2 / 3 / k_B, in K (internal units if the conversion factor is 1)
    VIR_XX , VIR_YY , VIR_ZZ , VIR_XY , VIR_XZ , VIR_YZ , // per-particle virial components (symmetrized)
    VIR_P ,             // trace(virial) / 3
    VIR_VM ,            // von Mises equivalent of the per-particle virial
    STRESS_P            // ( trace(virial) + m |v|^2 ) / 3: per-particle pressure times volume
  };

  struct HistogramQuantityName { const char* name; HistogramQuantity q; };
  static inline constexpr HistogramQuantityName histogram_quantity_names[] = {
    {"none",HistogramQuantity::NONE}, {"ep",HistogramQuantity::EP}, {"charge",HistogramQuantity::CHARGE},
    {"vx",HistogramQuantity::VX}, {"vy",HistogramQuantity::VY}, {"vz",HistogramQuantity::VZ},
    {"fx",HistogramQuantity::FX}, {"fy",HistogramQuantity::FY}, {"fz",HistogramQuantity::FZ},
    {"rx",HistogramQuantity::RX}, {"ry",HistogramQuantity::RY}, {"rz",HistogramQuantity::RZ},
    {"vnorm",HistogramQuantity::VNORM}, {"fnorm",HistogramQuantity::FNORM}, {"vnorm2",HistogramQuantity::VNORM2}, {"fnorm2",HistogramQuantity::FNORM2},
    {"mv2",HistogramQuantity::MV2}, {"mass",HistogramQuantity::MASS}, {"temperature",HistogramQuantity::TEMPERATURE},
    {"vir_xx",HistogramQuantity::VIR_XX}, {"vir_yy",HistogramQuantity::VIR_YY}, {"vir_zz",HistogramQuantity::VIR_ZZ},
    {"vir_xy",HistogramQuantity::VIR_XY}, {"vir_xz",HistogramQuantity::VIR_XZ}, {"vir_yz",HistogramQuantity::VIR_YZ},
    {"vir_p",HistogramQuantity::VIR_P}, {"vir_vm",HistogramQuantity::VIR_VM}, {"stress_p",HistogramQuantity::STRESS_P} };

  inline bool histogram_quantity_from_name( const std::string& name , HistogramQuantity& q )
  {
    for(const auto& n : histogram_quantity_names) { if( name == n.name ) { q = n.q; return true; } }
    return false;
  }

  inline std::string histogram_quantity_list()
  {
    std::string s;
    for(const auto& n : histogram_quantity_names) { if( n.q != HistogramQuantity::NONE ) { if( ! s.empty() ) s += ", "; s += n.name; } }
    return s;
  }

  // fields of a grid used by the histogram quantities
  template<class CellParticles>
  struct HistogramGridFields
  {
    static inline constexpr bool type   = CellParticles::template HasField<field::_type>::value;
    static inline constexpr bool id     = CellParticles::template HasField<field::_id>::value;
    static inline constexpr bool ep     = CellParticles::template HasField<field::_ep>::value;
    static inline constexpr bool charge = CellParticles::template HasField<field::_charge>::value;
    static inline constexpr bool force  = CellParticles::template HasField<field::_fx>::value && CellParticles::template HasField<field::_fy>::value && CellParticles::template HasField<field::_fz>::value;
    static inline constexpr bool virial = CellParticles::template HasField<field::_virial>::value;
  };

  // name of the missing field needed by q on this grid, or nullptr if q is available
  template<class CellParticles>
  constexpr inline const char* histogram_quantity_missing_field( HistogramQuantity q )
  {
    using F = HistogramGridFields<CellParticles>;
    switch( q )
    {
      case HistogramQuantity::EP : return F::ep ? nullptr : "ep";
      case HistogramQuantity::CHARGE : return F::charge ? nullptr : "charge";
      case HistogramQuantity::FX : case HistogramQuantity::FY : case HistogramQuantity::FZ :
      case HistogramQuantity::FNORM : case HistogramQuantity::FNORM2 : return F::force ? nullptr : "fx/fy/fz";
      case HistogramQuantity::VIR_XX : case HistogramQuantity::VIR_YY : case HistogramQuantity::VIR_ZZ :
      case HistogramQuantity::VIR_XY : case HistogramQuantity::VIR_XZ : case HistogramQuantity::VIR_YZ :
      case HistogramQuantity::VIR_P : case HistogramQuantity::VIR_VM : case HistogramQuantity::STRESS_P : return F::virial ? nullptr : "virial";
      default : return nullptr;
    }
  }

  // reads a quantity of particle p of a cell (fields that the grid lacks read as 0, checked on the host before)
  template<class F>
  struct HistogramValueReader
  {
    const double * __restrict__ m_type_mass = nullptr;
    Vec3d m_vshift = {0.,0.,0.};   // subtracted from velocities (center of mass frame)
    double m_temperature_scale = 1.0;

    template<class CellT>
    ONIKA_HOST_DEVICE_FUNC inline double operator () ( HistogramQuantity q , const CellT& c , unsigned int p , int t ) const
    {
      using std::sqrt;
      const auto vel = [&]() -> Vec3d { return Vec3d{ c[field::vx][p] , c[field::vy][p] , c[field::vz][p] } - m_vshift; };
      switch( q )
      {
        case HistogramQuantity::NONE : return 1.0;
        case HistogramQuantity::EP : if constexpr ( F::ep ) { return c[field::ep][p]; } else { return 0.0; }
        case HistogramQuantity::CHARGE : if constexpr ( F::charge ) { return c[field::charge][p]; } else { return 0.0; }
        case HistogramQuantity::VX : return c[field::vx][p] - m_vshift.x;
        case HistogramQuantity::VY : return c[field::vy][p] - m_vshift.y;
        case HistogramQuantity::VZ : return c[field::vz][p] - m_vshift.z;
        case HistogramQuantity::RX : return c[field::rx][p];
        case HistogramQuantity::RY : return c[field::ry][p];
        case HistogramQuantity::RZ : return c[field::rz][p];
        case HistogramQuantity::VNORM : { const Vec3d v = vel(); return sqrt( dot(v,v) ); }
        case HistogramQuantity::VNORM2 : { const Vec3d v = vel(); return dot(v,v); }
        case HistogramQuantity::MV2 : { const Vec3d v = vel(); return m_type_mass[t] * dot(v,v); }
        case HistogramQuantity::MASS : return m_type_mass[t];
        case HistogramQuantity::TEMPERATURE : { const Vec3d v = vel(); return m_type_mass[t] * dot(v,v) * m_temperature_scale / 3.0; }
        default : break;
      }
      if constexpr ( F::force )
      {
        switch( q )
        {
          case HistogramQuantity::FX : return c[field::fx][p];
          case HistogramQuantity::FY : return c[field::fy][p];
          case HistogramQuantity::FZ : return c[field::fz][p];
          case HistogramQuantity::FNORM : { const Vec3d f = { c[field::fx][p] , c[field::fy][p] , c[field::fz][p] }; return sqrt( dot(f,f) ); }
          case HistogramQuantity::FNORM2 : { const Vec3d f = { c[field::fx][p] , c[field::fy][p] , c[field::fz][p] }; return dot(f,f); }
          default : break;
        }
      }
      if constexpr ( F::virial )
      {
        const Mat3d& w = c[field::virial][p];
        const double xx = w.m11 , yy = w.m22 , zz = w.m33;
        const double xy = 0.5 * ( w.m12 + w.m21 ) , xz = 0.5 * ( w.m13 + w.m31 ) , yz = 0.5 * ( w.m23 + w.m32 );
        switch( q )
        {
          case HistogramQuantity::VIR_XX : return xx;
          case HistogramQuantity::VIR_YY : return yy;
          case HistogramQuantity::VIR_ZZ : return zz;
          case HistogramQuantity::VIR_XY : return xy;
          case HistogramQuantity::VIR_XZ : return xz;
          case HistogramQuantity::VIR_YZ : return yz;
          case HistogramQuantity::VIR_P : return ( xx + yy + zz ) / 3.0;
          case HistogramQuantity::VIR_VM : return sqrt( 0.5 * ( (xx-yy)*(xx-yy) + (yy-zz)*(yy-zz) + (zz-xx)*(zz-xx) ) + 3.0 * ( xy*xy + xz*xz + yz*yz ) );
          case HistogramQuantity::STRESS_P : { const Vec3d v = vel(); return ( xx + yy + zz + m_type_mass[t] * dot(v,v) ) / 3.0; }
          default : break;
        }
      }
      return 0.0;
    }
  };

  // ---------------------------------------------------------------------------------------------------------
  // Functors: min/max pass and binning pass
  // ---------------------------------------------------------------------------------------------------------
  struct HistogramNoResult { int m_unused = 0; };

  template<class CellsT, class F, bool BinPass>
  struct HistogramParticleFunctor
  {
    using ResultT = std::conditional_t< BinPass , HistogramNoResult , onika::cuda::pair<double,double> >;

    CellsT m_cells;
    HistogramValueReader<F> m_reader = {};
    HistogramQuantity m_quantity = HistogramQuantity::EP;
    HistogramQuantity m_weight = HistogramQuantity::NONE;
    ThermoParticleFilter m_filter = {};
    bool m_use_filter = false;
    // binning pass
    double m_min = 0.0;
    double m_max = 1.0;
    long m_n = 1;
    bool m_per_type = false;
    int m_ntypes = 1;
    double * __restrict__ m_bins = nullptr;

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ResultT& r , IJK , size_t cell , unsigned int p , reduce_thread_local_t={} ) const
    {
      const auto & c = m_cells[cell];
      int t = 0;
      if constexpr ( F::type ) { t = c[field::type][p]; }
      if( m_use_filter )
      {
        uint64_t id = 0;
        if constexpr ( F::id ) { id = c[field::id][p]; }
        if( m_filter.m_use_region )
        {
          if( ! m_filter.accept( t , id , Vec3d{ c[field::rx][p] , c[field::ry][p] , c[field::rz][p] } ) ) return;
        }
        else if( ! m_filter.accept( t , id ) ) return;
      }
      const double value = m_reader( m_quantity , c , p , t );
      if constexpr ( BinPass )
      {
        long bin = 0;
        if( m_max > m_min )
        {
          const double x = ( ( value - m_min ) * m_n ) / ( m_max - m_min );
          if( x >= m_n ) bin = m_n - 1;
          else if( x > 0.0 ) bin = static_cast<long>( x );
        }
        long offset = 0;
        if( m_per_type ) { if( t < 0 || t >= m_ntypes ) return; offset = t * m_n; }
        const double w = ( m_weight == HistogramQuantity::NONE ) ? 1.0 : m_reader( m_weight , c , p , t );
        ONIKA_CU_ATOMIC_ADD( m_bins[offset+bin] , w );
      }
      else
      {
        r.first = onika::cuda::min( r.first , value );
        r.second = onika::cuda::max( r.second , value );
      }
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ResultT& g , const ResultT& l , reduce_thread_block_t ) const
    {
      if constexpr ( ! BinPass ) { ONIKA_CU_ATOMIC_MIN( g.first , l.first ); ONIKA_CU_ATOMIC_MAX( g.second , l.second ); }
    }
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( ResultT& g , const ResultT& l , reduce_global_t ) const
    {
      if constexpr ( ! BinPass ) { ONIKA_CU_ATOMIC_MIN( g.first , l.first ); ONIKA_CU_ATOMIC_MAX( g.second , l.second ); }
    }
  };
}

namespace exanb
{
  template<class CellsT, class F, bool BinPass>
  struct ReduceCellParticlesTraits< exaStamp::HistogramParticleFunctor<CellsT,F,BinPass> >
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool RequiresCellParticleIndex = true;
#   ifdef ONIKA_HAS_GPU_ATOMIC_MIN_MAX_DOUBLE
    static inline constexpr bool CudaCompatible = true;
#   else
    static inline constexpr bool CudaCompatible = BinPass;
#   endif
  };
}

namespace exaStamp
{
  struct ParticleHistogramParams
  {
    HistogramQuantity m_quantity = HistogramQuantity::EP;
    HistogramQuantity m_weight = HistogramQuantity::NONE;
    size_t m_samples = 1000;
    bool m_ghost = false;
    const double* m_hist_min = nullptr;   // replaces the computed lower bound if not null
    const double* m_hist_max = nullptr;   // replaces the computed upper bound if not null
    ThermoParticleFilter m_filter = {};
    bool m_com_frame = false;             // velocities relative to the center of mass of the selected (local, non ghost) particles
    bool m_per_type = false;              // also one histogram per particle type
    double m_temperature_scale = 1.0;
  };

  // Histogram of params.m_quantity over the local particles (ghosts included if m_ghost), summed over all ranks.
  // histogram receives the histogram of all the selected particles; if m_per_type, per_type receives one per
  // particle type [0,ntypes) (same bounds). bins is a device accessible scratch buffer.
  // new_exec_ctx(name) returns a new execution context (an operator's parallel_execution_context(name)), called
  // only for the passes that run: a context that schedules no parallel operation must not be created.
  template<class GridT, class ExecCtxFuncT>
  inline void particle_histogram( MPI_Comm comm , const GridT& grid , const ThermoTypeTables& tables , const ParticleHistogramParams& params ,
                                  size_t ntypes , onika::memory::CudaMMVector<double>& bins , Histogram<>& histogram , std::vector< Histogram<> >* per_type ,
                                  ExecCtxFuncT new_exec_ctx , const char* caller )
  {
    using CellParticles = typename GridT::CellParticles;
    using F = HistogramGridFields<CellParticles>;
    using CellsT = decltype( grid.cells() );

    for( HistogramQuantity q : { params.m_quantity , params.m_weight } )
    {
      if( const char* missing = histogram_quantity_missing_field<CellParticles>( q ) )
      {
        fatal_error() << caller << ": quantity needs the '" << missing << "' field, this grid has none" << std::endl;
      }
    }
    if( params.m_filter.needs_id() && ! F::id )
    {
      fatal_error() << caller << ": particle groups need the particle id field, this grid has none" << std::endl;
    }
    if( params.m_ghost && params.m_com_frame )
    {
      fatal_error() << caller << ": com_frame and ghost cannot be used together" << std::endl;
    }

    HistogramValueReader<F> reader = { tables.m_mass.data() , Vec3d{0.,0.,0.} , params.m_temperature_scale };
    if( params.m_com_frame )
    {
      ThermoSums sums = thermo_reduce_local<ThermoReduceMode::MOMENTUM>( grid , tables , params.m_filter , new_exec_ctx("com") , caller );
      thermo_sums_allreduce<ThermoReduceMode::MOMENTUM>( &sums , 1 , comm );
      const double m = sums.s[ThermoSums::MASS];
      if( m > 0.0 ) { reader.m_vshift = Vec3d{ sums.s[ThermoSums::PX] , sums.s[ThermoSums::PY] , sums.s[ThermoSums::PZ] } / m; }
    }

    const bool use_filter = params.m_filter.is_active();
    double min_val = 0.0;
    double max_val = 0.0;
    if( params.m_hist_min != nullptr && params.m_hist_max != nullptr )
    {
      min_val = *params.m_hist_min;
      max_val = *params.m_hist_max;
    }
    else
    {
      onika::cuda::pair<double,double> mm = { std::numeric_limits<double>::max() , std::numeric_limits<double>::lowest() };
      if( grid.number_of_cells() > 0 )
      {
        using FuncT = HistogramParticleFunctor<CellsT,F,false>;
        auto * exec_ctx = new_exec_ctx("minmax");
        FuncT func = { grid.kernel_cells( reduce_on_gpu<FuncT>( exec_ctx ) ) , reader , params.m_quantity , params.m_weight , params.m_filter , use_filter };
        reduce_cell_particles( grid , params.m_ghost , func , mm , FieldSet<>{} , exec_ctx );
      }
      double tmp[2] = { - mm.first , mm.second };
      MPI_Allreduce( MPI_IN_PLACE , tmp , 2 , MPI_DOUBLE , MPI_MAX , comm );
      min_val = - tmp[0];
      max_val = tmp[1];
      if( min_val > max_val ) { min_val = 0.0; max_val = 0.0; } // no particle selected
      // a single bound may be provided while the other is computed
      if( params.m_hist_min != nullptr ) { min_val = *params.m_hist_min; }
      if( params.m_hist_max != nullptr ) { max_val = *params.m_hist_max; }
    }

    const size_t n = std::max( params.m_samples , size_t(1) );
    const bool split = params.m_per_type && per_type != nullptr;
    const size_t nslots = split ? std::max( ntypes , size_t(1) ) : 1;
    bins.assign( n * nslots , 0.0 );
    if( grid.number_of_cells() > 0 )
    {
      using FuncT = HistogramParticleFunctor<CellsT,F,true>;
      auto * exec_ctx = new_exec_ctx("bins");
      FuncT func = { grid.kernel_cells( reduce_on_gpu<FuncT>( exec_ctx ) ) , reader , params.m_quantity , params.m_weight , params.m_filter , use_filter ,
                     min_val , max_val , static_cast<long>(n) , split , int(nslots) , bins.data() };
      HistogramNoResult unused = {};
      reduce_cell_particles( grid , params.m_ghost , func , unused , FieldSet<>{} , exec_ctx );
    }

    std::vector<double> all( bins.begin() , bins.end() );
    MPI_Allreduce( MPI_IN_PLACE , all.data() , int(all.size()) , MPI_DOUBLE , MPI_SUM , comm );

    histogram.m_min_val = min_val;
    histogram.m_max_val = max_val;
    histogram.m_data.assign( n , 0.0 );
    for(size_t s=0;s<nslots;s++) for(size_t i=0;i<n;i++) histogram.m_data[i] += all[s*n+i];
    if( split )
    {
      per_type->assign( nslots , Histogram<>{} );
      for(size_t s=0;s<nslots;s++)
      {
        (*per_type)[s].m_min_val = min_val;
        (*per_type)[s].m_max_val = max_val;
        (*per_type)[s].m_data.assign( all.begin() + s*n , all.begin() + (s+1)*n );
      }
    }
  }
}

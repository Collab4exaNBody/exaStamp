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

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/cuda/cuda.h>
#include <onika/memory/allocator.h>
#include <onika/parallel/parallel_for.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/compute/compute_cell_particles.h>
#include <onika/log.h>

#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/molecule/molecule_compute_param.h>
#include <exaStamp/molecule/polymer_links.h>
#include <exaStamp/molecule/polymerisation_utils.h>

#include <algorithm>
#include <cmath>
#include <unordered_set>
#include <vector>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;
  using ULL = unsigned long long;

  // Rigid monomers on the device. Positions inside a monomer are taken relative to its atom of lowest id (same
  // physical point on all MPI processes), with the minimum image convention : monomers are smaller than half the box.
  struct PolyRigidGeometry
  {
    Mat3d m_xform;
    Vec3d m_box;              // periodic box in grid space
    bool m_px, m_py, m_pz, m_identity;
    ONIKA_HOST_DEVICE_FUNC inline Vec3d rel( const double* ref, double rx, double ry, double rz ) const
    {
      Vec3d d = { rx - ref[0] , ry - ref[1] , rz - ref[2] };
      if( m_px ) d.x -= m_box.x * floor( d.x / m_box.x + 0.5 );
      if( m_py ) d.y -= m_box.y * floor( d.y / m_box.y + 0.5 );
      if( m_pz ) d.z -= m_box.z * floor( d.z / m_box.z + 0.5 );
      return m_identity ? d : m_xform * d;
    }
  };

  // number of monomers (largest monomer id + 1)
  struct PolyMonomerCount
  {
    ULL* m_nm;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t ps ) const
    {
      const uint64_t m = polymer_monomer( ps );
      if( m != POLY_NO_MONOMER ) ONIKA_CU_ATOMIC_MAX( *m_nm , ULL(m+1) );
    }
  };

  // lowest atom id of each monomer
  struct PolyMonomerRefId
  {
    ULL* m_ref_id;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t ps, uint64_t id ) const
    {
      const uint64_t m = polymer_monomer( ps );
      if( m != POLY_NO_MONOMER ) ONIKA_CU_ATOMIC_MIN( m_ref_id[m] , ULL(id) );
    }
  };

  // position (grid space) of the reference atom, total mass and momentum of each monomer
  struct PolyMonomerRefVel
  {
    const ULL* m_ref_id;
    const double* m_mass;
    double* m_ref;   // [3m]
    double* m_vsum;  // [4m] mass, momentum
    bool m_equalize;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t ps, uint64_t id, ParticleTypeInt t,
                                                     double rx, double ry, double rz, double vx, double vy, double vz ) const
    {
      const uint64_t m = polymer_monomer( ps );
      if( m == POLY_NO_MONOMER ) return;
      if( id == m_ref_id[m] ) { m_ref[3*m] = rx; m_ref[3*m+1] = ry; m_ref[3*m+2] = rz; }
      if( m_equalize )
      {
        const double ms = m_mass[t];
        ONIKA_CU_ATOMIC_ADD( m_vsum[4*m]   , ms );
        ONIKA_CU_ATOMIC_ADD( m_vsum[4*m+1] , ms * vx );
        ONIKA_CU_ATOMIC_ADD( m_vsum[4*m+2] , ms * vy );
        ONIKA_CU_ATOMIC_ADD( m_vsum[4*m+3] , ms * vz );
      }
    }
  };

  // velocities set to the velocity of the center of mass, sums of force, torque and inertia of each monomer
  struct PolyMonomerSums
  {
    PolyRigidGeometry m_geo;
    const double* m_mass;
    const double* m_ref;
    const double* m_vsum;
    double* m_fsum;  // [16m]
    bool m_equalize;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t ps, ParticleTypeInt t, double rx, double ry, double rz,
                                                     double& vx, double& vy, double& vz, double fx, double fy, double fz ) const
    {
      const uint64_t m = polymer_monomer( ps );
      if( m == POLY_NO_MONOMER ) return;
      if( m_equalize )
      {
        const double* v = m_vsum + 4*m;
        vx = v[1] / v[0]; vy = v[2] / v[0]; vz = v[3] / v[0];
      }
      const Vec3d r = m_geo.rel( m_ref + 3*m , rx, ry, rz );
      const Vec3d f = { fx, fy, fz };
      const double ms = m_mass[t];
      const Vec3d tq = cross( r , f );
      double* s = m_fsum + 16*m;
      ONIKA_CU_ATOMIC_ADD( s[0] , ms );
      ONIKA_CU_ATOMIC_ADD( s[1] , f.x ); ONIKA_CU_ATOMIC_ADD( s[2] , f.y ); ONIKA_CU_ATOMIC_ADD( s[3] , f.z );
      ONIKA_CU_ATOMIC_ADD( s[4] , ms*r.x ); ONIKA_CU_ATOMIC_ADD( s[5] , ms*r.y ); ONIKA_CU_ATOMIC_ADD( s[6] , ms*r.z );
      ONIKA_CU_ATOMIC_ADD( s[7] , tq.x ); ONIKA_CU_ATOMIC_ADD( s[8] , tq.y ); ONIKA_CU_ATOMIC_ADD( s[9] , tq.z );
      ONIKA_CU_ATOMIC_ADD( s[10] , ms*(r.y*r.y+r.z*r.z) ); ONIKA_CU_ATOMIC_ADD( s[11] , ms*(r.x*r.x+r.z*r.z) ); ONIKA_CU_ATOMIC_ADD( s[12] , ms*(r.x*r.x+r.y*r.y) );
      ONIKA_CU_ATOMIC_ADD( s[13] , -ms*r.x*r.y ); ONIKA_CU_ATOMIC_ADD( s[14] , -ms*r.x*r.z ); ONIKA_CU_ATOMIC_ADD( s[15] , -ms*r.y*r.z );
    }
  };

  // per monomer : acceleration of the center of mass A, center of mass R (relative to the reference atom), angular
  // acceleration dw = I^-1 torque
  struct PolyMonomerMotion
  {
    const double* m_fsum;
    double* m_coef;  // [9m] A, R, dw
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t m ) const
    {
      const double* s = m_fsum + 16*m;
      double* c = m_coef + 9*m;
      if( s[0] == 0.0 ) { for(int k=0;k<9;k++) c[k] = 0.0; return; }
      const double M = s[0];
      const Vec3d F = { s[1], s[2], s[3] };
      const Vec3d Rc = { s[4]/M, s[5]/M, s[6]/M };
      Mat3d I = { s[10], s[13], s[14],  s[13], s[11], s[15],  s[14], s[15], s[12] };
      I.m11 -= M*(Rc.y*Rc.y+Rc.z*Rc.z); I.m22 -= M*(Rc.x*Rc.x+Rc.z*Rc.z); I.m33 -= M*(Rc.x*Rc.x+Rc.y*Rc.y);
      I.m12 += M*Rc.x*Rc.y; I.m21 = I.m12; I.m13 += M*Rc.x*Rc.z; I.m31 = I.m13; I.m23 += M*Rc.y*Rc.z; I.m32 = I.m23;
      const Vec3d torque = Vec3d{ s[7], s[8], s[9] } - cross( Rc , F );
      const Vec3d dw = inverse( I ) * torque;
      c[0] = F.x/M; c[1] = F.y/M; c[2] = F.z/M;
      c[3] = Rc.x; c[4] = Rc.y; c[5] = Rc.z;
      c[6] = dw.x; c[7] = dw.y; c[8] = dw.z;
    }
  };

  // rigid body force m ( A + dw x (r - R) ), atoms of frozen monomers (sorted list) stopped
  struct PolyRigidForce
  {
    PolyRigidGeometry m_geo;
    const double* m_mass;
    const double* m_ref;
    const double* m_coef;
    const uint64_t* m_frozen;
    size_t m_n_frozen;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t ps, ParticleTypeInt t, double rx, double ry, double rz,
                                                     double& vx, double& vy, double& vz, double& fx, double& fy, double& fz ) const
    {
      const uint64_t m = polymer_monomer( ps );
      if( m == POLY_NO_MONOMER ) return;
      size_t lo = 0, hi = m_n_frozen;
      while( lo < hi ) { const size_t mid = (lo+hi)/2; if( m_frozen[mid] < m ) lo = mid+1; else hi = mid; }
      if( lo < m_n_frozen && m_frozen[lo] == m )
      {
        vx = vy = vz = 0.0; fx = fy = fz = 0.0;
        return;
      }
      const double* c = m_coef + 9*m;
      const Vec3d r = m_geo.rel( m_ref + 3*m , rx, ry, rz );
      const Vec3d d = { r.x - c[3] , r.y - c[4] , r.z - c[5] };
      const Vec3d dw = { c[6], c[7], c[8] };
      const Vec3d f = m_mass[t] * ( Vec3d{ c[0], c[1], c[2] } + cross( dw , d ) );
      fx = f.x; fy = f.y; fz = f.z;
    }
  };

  // phases 4 and 5 : seeds bonded at this polymerisation step stopped
  struct PolyFreezeOldSeeds
  {
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t ps, double& vx, double& vy, double& vz, double& fx, double& fy, double& fz ) const
    {
      if( polymer_is_old_seed( polymer_reactivity(ps) ) ) { vx = vy = vz = 0.0; fx = fy = fz = 0.0; }
    }
  };

  template<class T> struct PolyFill
  {
    T* m_p; T m_v;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( uint64_t i ) const { m_p[i] = m_v; }
  };
}

namespace exanb
{
  template<> struct ComputeCellParticlesTraits< exaStamp::PolyMonomerCount > { static inline constexpr bool CudaCompatible = true; };
  template<> struct ComputeCellParticlesTraits< exaStamp::PolyMonomerRefId > { static inline constexpr bool CudaCompatible = true; };
  template<> struct ComputeCellParticlesTraits< exaStamp::PolyMonomerRefVel > { static inline constexpr bool CudaCompatible = true; };
  template<> struct ComputeCellParticlesTraits< exaStamp::PolyMonomerSums > { static inline constexpr bool CudaCompatible = true; };
  template<> struct ComputeCellParticlesTraits< exaStamp::PolyRigidForce > { static inline constexpr bool CudaCompatible = true; };
  template<> struct ComputeCellParticlesTraits< exaStamp::PolyFreezeOldSeeds > { static inline constexpr bool CudaCompatible = true; };
}

namespace onika
{
  namespace parallel
  {
    template<> struct ParallelForFunctorTraits< exaStamp::PolyMonomerMotion > { static inline constexpr bool CudaCompatible = true; };
    template<class T> struct ParallelForFunctorTraits< exaStamp::PolyFill<T> > { static inline constexpr bool CudaCompatible = true; };
  }
}

namespace exaStamp
{
  template< class GridT , class = AssertGridHasFields< GridT, field::_polystate, field::_type, field::_id, field::_fx, field::_vx > >
  class PolymerisationForceControl : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                 , mpi                       , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                    , grid                      , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( Domain                   , domain                    , INPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies          , species                   , INPUT , REQUIRED );
    ADD_SLOT( IdMap                    , id_map                    , INPUT , REQUIRED );
    ADD_SLOT( IdMapGhosts              , id_map_ghosts             , INPUT , REQUIRED );
    ADD_SLOT( MoleculeComputeParameterSet , molecule_compute_parameters , INPUT , REQUIRED );
    ADD_SLOT( PolymerisationParameters , polymerisation_parameters , INPUT , REQUIRED );
    ADD_SLOT( PolymerisationState      , polymerisation_state      , INPUT , REQUIRED );
    ADD_SLOT( PolymerLinks             , polymer_links             , INPUT , REQUIRED );
    ADD_SLOT( bool , equalize_velocities     , INPUT , true , DocString{"Set the velocities of rigid monomers to the velocity of their center of mass (false for the forces of the first iteration)"} );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Force and velocity constraints of the polymerisation phases, applied to forces (before force_to_accel), as in Stamp4 :
phase 2 with links to destroy : repulsion of their free monomers ; phases 1 to 3 : velocities set to the velocity of
the center of mass of their monomer, forces replaced by the rigid body force of their monomer, monomers holding a seed
bonded at this polymerisation step frozen ; phases 4 and 5 : seeds bonded at this step frozen. Also used after the
forces of the first iteration (equalize_velocities: false), so that a restart uses the same forces.
)EOF";
    }

    inline void execute () override final
    {
      const auto& s = *polymerisation_state;
      const bool rigid = s.m_phase >= 1 && s.m_phase <= 3;
      const bool freeze_atoms = s.m_phase == 4 || s.m_phase == 5;
      if( s.m_phase == 2 && s.m_end_approach == 2 ) repulse();
      if( rigid ) rigid_monomers( *equalize_velocities );
      else if( freeze_atoms ) freeze_old_seeds();
    }

  private:
    // Stamp4 InversionForceLiaisonsAdetruire : force pushing the acceptor of each link to destroy away from its seed,
    // cancelling the bond force
    inline void repulse()
    {
      const auto& p = *polymerisation_parameters;
      const auto& destroy = polymerisation_state->m_destroy;
      if( destroy.empty() ) return;
      std::unordered_set<uint64_t> dset( destroy.begin(), destroy.end() );
      auto cells = grid->cells();
      const Mat3d xform = domain->xform();
      const bool identity = domain->xform_is_identity();
      const auto& mcp = *molecule_compute_parameters;
      for(const auto& l : polymer_links->m_links)
      {
        if( ! dset.count( l.m_seed_id ) ) continue;
        auto ita = id_map->find( l.m_acc_id );
        if( ita == id_map->end() ) continue; // acceptor not owned here
        size_t ca=0, pa=0; decode_cell_particle( ita->second, ca, pa );
        const Vec3d ra = polymer_position( cells, ca, pa, xform, identity );
        size_t cs=0, ps=0; Vec3d rs;
        if( ! polymer_closest_image( l.m_seed_id, ra, *id_map, *id_map_ghosts, cells, xform, identity, cs, ps, rs ) ) continue;
        const Vec3d d = ra - rs;
        const double r = norm(d);
        const Vec3d u = d / r;
        double module = p.m_fmax;
        const int ta = species->at( cells[ca][field::type][pa] ).m_FFtypeId;
        const int ts = species->at( cells[cs][field::type][ps] ).m_FFtypeId;
        auto it = mcp.m_intramol_param_map.find( bond_key( ts, ta ) );
        if( it != mcp.m_intramol_param_map.end() )
        {
          const auto& fp = mcp.m_func_params[ it->second ];
          const double r0 = fp.x0;
          if( fp.p0 > 0.0 && r > r0 ) module = std::min( p.m_fmax , p.m_fmax * std::pow( ( p.m_max_bond_length - r0 ) / ( r - r0 ) , 13 ) );
          const double x = r - r0;
          double fbond = - ( 2.0 * fp.p0 * x + 3.0 * fp.p1 * x * x + 4.0 * fp.p2 * x * x * x );
          fbond = std::max( -p.m_fmax , std::min( p.m_fmax , fbond ) );
          module -= fbond;
        }
        cells[ca][field::fx][pa] += module * u.x;
        cells[ca][field::fy][pa] += module * u.y;
        cells[ca][field::fz][pa] += module * u.z;
      }
    }

    template<class T> inline void fill( onika::memory::CudaMMVector<T>& v, size_t n, T val )
    {
      if( v.size() < n ) v.resize( n );
      onika::parallel::parallel_for( n , PolyFill<T>{ v.data() , val } , parallel_execution_context() );
    }

    inline void allreduce( void* p, int n, MPI_Datatype t, MPI_Op op )
    {
      int np = 1; MPI_Comm_size( *mpi, &np );
      if( np > 1 ) MPI_Allreduce( MPI_IN_PLACE, p, n, t, op, *mpi );
    }

    inline PolyRigidGeometry geometry()
    {
      const Domain& d = *domain;
      return { d.xform(), d.extent() - d.origin(), d.periodic_boundary_x(), d.periodic_boundary_y(), d.periodic_boundary_z(), d.xform_is_identity() };
    }

    // Stamp4 EgalisationVitesseDansMonomere, RigidificationDesMonomeres and GelDesMonomeresAvecGraine, on the device
    inline void rigid_monomers( bool equalize )
    {
      if( m_mass.size() != species->size() )
      {
        m_mass.resize( species->size() );
        for(size_t t=0;t<species->size();t++) m_mass[t] = species->at(t).m_mass;
      }

      // monomers holding a seed bonded at this polymerisation step, sorted (host copy kept to avoid rewrites)
      std::vector<uint64_t> frozen;
      for(const auto& l : polymer_links->m_links) frozen.push_back( l.m_seed_mono );
      std::sort( frozen.begin(), frozen.end() );
      frozen.erase( std::unique( frozen.begin(), frozen.end() ), frozen.end() );
      if( frozen != m_frozen_host )
      {
        m_frozen_host = frozen;
        m_frozen.assign( frozen.begin(), frozen.end() );
      }

      fill<ULL>( m_nm, 1, 0 );
      compute_cell_particles( *grid, false, PolyMonomerCount{ m_nm.data() }, FieldSet<field::_polystate>{}, parallel_execution_context() );
      ULL nm = m_nm[0];
      allreduce( &nm, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX );
      if( nm == 0 ) return;

      fill<ULL>( m_ref_id, nm, std::numeric_limits<ULL>::max() );
      compute_cell_particles( *grid, false, PolyMonomerRefId{ m_ref_id.data() }, FieldSet<field::_polystate,field::_id>{}, parallel_execution_context() );
      allreduce( m_ref_id.data(), nm, MPI_UNSIGNED_LONG_LONG, MPI_MIN );

      // m_ref and m_vsum share one buffer for a single reduction
      fill<double>( m_buf, 7*nm, 0.0 );
      double* ref = m_buf.data();
      double* vsum = ref + 3*nm;
      compute_cell_particles( *grid, false, PolyMonomerRefVel{ m_ref_id.data(), m_mass.data(), ref, vsum, equalize },
                              FieldSet<field::_polystate,field::_id,field::_type,field::_rx,field::_ry,field::_rz,field::_vx,field::_vy,field::_vz>{},
                              parallel_execution_context() );
      allreduce( ref, equalize ? 7*nm : 3*nm, MPI_DOUBLE, MPI_SUM );

      const PolyRigidGeometry geo = geometry();
      fill<double>( m_fsum, 16*nm, 0.0 );
      compute_cell_particles( *grid, false, PolyMonomerSums{ geo, m_mass.data(), ref, vsum, m_fsum.data(), equalize },
                              FieldSet<field::_polystate,field::_type,field::_rx,field::_ry,field::_rz,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz>{},
                              parallel_execution_context() );
      allreduce( m_fsum.data(), 16*nm, MPI_DOUBLE, MPI_SUM );

      if( m_coef.size() < 9*nm ) m_coef.resize( 9*nm );
      onika::parallel::parallel_for( nm , PolyMonomerMotion{ m_fsum.data(), m_coef.data() } , parallel_execution_context() );

      compute_cell_particles( *grid, false, PolyRigidForce{ geo, m_mass.data(), ref, m_coef.data(), m_frozen.data(), m_frozen.size() },
                              FieldSet<field::_polystate,field::_type,field::_rx,field::_ry,field::_rz,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz>{},
                              parallel_execution_context() );
    }

    inline void freeze_old_seeds()
    {
      compute_cell_particles( *grid, false, PolyFreezeOldSeeds{},
                              FieldSet<field::_polystate,field::_vx,field::_vy,field::_vz,field::_fx,field::_fy,field::_fz>{},
                              parallel_execution_context() );
    }

    onika::memory::CudaMMVector<double> m_mass;
    onika::memory::CudaMMVector<uint64_t> m_frozen;
    std::vector<uint64_t> m_frozen_host;
    onika::memory::CudaMMVector<ULL> m_nm;
    onika::memory::CudaMMVector<ULL> m_ref_id;
    onika::memory::CudaMMVector<double> m_buf;
    onika::memory::CudaMMVector<double> m_fsum;
    onika::memory::CudaMMVector<double> m_coef;
  };

  template<class GridT> using PolymerisationForceControlTmpl = PolymerisationForceControl<GridT>;

  ONIKA_AUTORUN_INIT(polymerisation_force_control)
  {
    OperatorNodeFactory::instance()->register_factory( "polymerisation_force_control", make_grid_variant_operator< PolymerisationForceControlTmpl > );
  }

}

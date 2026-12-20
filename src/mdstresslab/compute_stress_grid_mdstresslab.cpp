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
#include <onika/log.h>
#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid_fields.h>
#include <exanb/grid_cell_particles/grid_cell_values.h>
#include <exanb/core/position_long_term_backup.h>
#include <exaStamp/particle_species/particle_specie.h>

#include "mdstresslab_context.h"

// MDStressLab++
#include "MethodSphere.h"
#include "Grid.h"
#include "calculateStress.h"

#include <mpi.h>
#include <string>
#include <vector>
#include <stdexcept>
#include <cmath>
#include <chrono>

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_vx, field::_vy, field::_vz, field::_type > >
  class StressGridMDStressLab : public OperatorNode
  {
    ADD_SLOT( MPI_Comm           , mpi              , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( ParticleSpecies    , species          , INPUT , REQUIRED );
    ADD_SLOT( GridT              , grid             , INPUT , REQUIRED , DocString{"current configuration; ghost positions and velocities up to date (ghost_update_r_v)"} );
    ADD_SLOT( Domain             , domain           , INPUT , REQUIRED );
    ADD_SLOT( MDStressLabContext , mdstresslab_ctx  , INPUT , REQUIRED , DocString{"model and averaging sphere, from mdstresslab_init"} );
    ADD_SLOT( std::string        , method           , INPUT , std::string("dedr") , DocString{"bond forces: dedr (model's dE/dr, pair and EAM-like models) or projected (projection of the atomic forces, any model)"} );
    ADD_SLOT( bool               , piola            , INPUT , false , DocString{"also compute the first Piola-Kirchhoff stress, on the grid points mapped to the reference configuration"} );
    ADD_SLOT( GridT              , grid_t0          , INPUT , OPTIONAL , DocString{"reference configuration, same particle layout as grid, ghosts included (piola only)"} );
    ADD_SLOT( PositionLongTermBackup , backup_r_lt  , INPUT , OPTIONAL , DocString{"reference configuration backup (backup_r_lt), used for its xform (piola only)"} );
    ADD_SLOT( std::string        , field_prefix     , INPUT , OPTIONAL , DocString{"prefix of the grid fields, default: the weight function name"} );
    ADD_SLOT( long               , grid_subdiv      , INPUT , 1 , DocString{"grid points per cell and direction (subcell centers)"} );
    ADD_SLOT( bool               , verbose          , INPUT , false , DocString{"show MDStressLab++ messages"} );
    ADD_SLOT( GridCellValues     , grid_cell_values , INPUT_OUTPUT );

  public:
    inline void execute() override final
    {
      const MDStressLabContext& ctx = *mdstresslab_ctx;
      if( ! ctx.initialized() ) fatal_error() << "compute_stress_grid_mdstresslab: run mdstresslab_init first" << std::endl;
      if( *method != "dedr" && *method != "projected" )
        fatal_error() << "compute_stress_grid_mdstresslab: method must be dedr or projected, not '" << *method << "'" << std::endl;
      const bool do_piola = *piola;
      if( do_piola && ( ! grid_t0.has_value() || ! backup_r_lt.has_value() ) )
        fatal_error() << "compute_stress_grid_mdstresslab: piola needs grid_t0 and backup_r_lt" << std::endl;
      const ssize_t subdiv = *grid_subdiv;
      if( subdiv < 1 ) fatal_error() << "compute_stress_grid_mdstresslab: grid_subdiv must be >= 1" << std::endl;

      const GridT& g = *grid;
      const IJK dims = g.dimension();
      const ssize_t gl = g.ghost_layers();
      const double cell_size = g.cell_size();
      const Mat3d xform = domain->xform();
      const size_t n_cells = g.number_of_cells();
      auto cells = g.cells();

      // every atom within radius + 2 influence distances of a local grid point must be in the grid
      const double ghost_thickness = gl * cell_size * domain->xform_min_scale();
      if( ghost_thickness < ( ctx.halo() + ( do_piola ? ctx.displacement_margin : 0.0 ) ) * ( 1.0 - 1.0e-12 ) )
        fatal_error() << "compute_stress_grid_mdstresslab: ghost layer " << ghost_thickness << " ang < radius + 2 x influence distance = "
                      << ctx.halo() << " ang" << ( do_piola ? " + displacement_margin" : "" ) << ". Put mdstresslab_init in init_parameters." << std::endl;

      const GridT* g0 = do_piola ? grid_t0.get_pointer() : nullptr;
      const Mat3d xf0 = do_piola ? backup_r_lt->m_xform : Mat3d{};
      if( do_piola && g0->dimension() != dims )
        fatal_error() << "compute_stress_grid_mdstresslab: grid_t0 and grid differ in dimensions" << std::endl;

      if( *method != "dedr" && *method != "projected" ) fatal_error() << "compute_stress_grid_mdstresslab: method must be dedr or projected" << std::endl;
      const bool projected_method = ( *method == "projected" );

      // --- atoms: owned + ghosts ---------------------------------------------------------
      std::vector<size_t> cell_offset( n_cells + 1 , 0 );
      for(size_t i=0;i<n_cells;i++)
      {
        if( do_piola && g0->cells()[i].size() != cells[i].size() )
          fatal_error() << "compute_stress_grid_mdstresslab: grid_t0 and grid differ in cell " << i << " (rebuild grid_t0 after the last particle move)" << std::endl;
        cell_offset[i+1] = cell_offset[i] + cells[i].size();
      }
      const size_t n_atoms = cell_offset[n_cells];

      Configuration config( n_atoms , do_piola ? 1 : 0 );
      config.species.resize( n_atoms );
      MatrixXd& x = config.coordinates[Current];
      MatrixXd* x0 = do_piola ? &config.coordinates[Reference] : nullptr;
      const ParticleSpecies& sp = *species;
      // reference positions are those of the start: an atom that crossed a periodic boundary since
      // is one period away from its current position. Take the image closest to the current position.
      const Vec3d period = domain->extent() - domain->origin();   // grid space
      const bool periodic[3] = { domain->periodic_boundary_x(), domain->periodic_boundary_y(), domain->periodic_boundary_z() };
      double max_displ2 = 0.0;   // largest |x - X|^2 of local atoms, physical space

#     pragma omp parallel for schedule(dynamic) reduction(max:max_displ2)
      for(size_t i=0;i<n_cells;i++)
      {
        const auto& c = cells[i];
        const size_t n = c.size();
        const auto* __restrict__ rx = c[field::rx]; const auto* __restrict__ ry = c[field::ry]; const auto* __restrict__ rz = c[field::rz];
        const auto* __restrict__ vx = c[field::vx]; const auto* __restrict__ vy = c[field::vy]; const auto* __restrict__ vz = c[field::vz];
        const auto* __restrict__ type = c[field::type];
        for(size_t j=0;j<n;j++)
        {
          const size_t a = cell_offset[i] + j;
          const Vec3d r = xform * Vec3d{ rx[j], ry[j], rz[j] };
          x(a,0) = r.x; x(a,1) = r.y; x(a,2) = r.z;
          config.velocities(a,0) = vx[j]; config.velocities(a,1) = vy[j]; config.velocities(a,2) = vz[j];   // ang/ps
          config.masses(a) = sp[ type[j] ].m_mass;                                                            // Da
          config.species[a] = sp[ type[j] ].name();
        }
        if( do_piola )
        {
          const auto& c0 = g0->cells()[i];
          const auto* __restrict__ rx0 = c0[field::rx]; const auto* __restrict__ ry0 = c0[field::ry]; const auto* __restrict__ rz0 = c0[field::rz];
          const bool ghost_cell = g.is_ghost_cell(i);
          for(size_t j=0;j<n;j++)
          {
            const size_t a = cell_offset[i] + j;
            Vec3d q0 = { rx0[j], ry0[j], rz0[j] };
            const Vec3d d = Vec3d{ rx[j], ry[j], rz[j] } - q0;
            if( periodic[0] ) q0.x += period.x * std::round( d.x / period.x );
            if( periodic[1] ) q0.y += period.y * std::round( d.y / period.y );
            if( periodic[2] ) q0.z += period.z * std::round( d.z / period.z );
            const Vec3d r0 = xf0 * q0;
            (*x0)(a,0) = r0.x; (*x0)(a,1) = r0.y; (*x0)(a,2) = r0.z;
            if( ! ghost_cell ) max_displ2 = std::max( max_displ2 , norm2( Vec3d{ x(a,0), x(a,1), x(a,2) } - r0 ) );
          }
        }
      }

      if( do_piola )
      {
        MPI_Allreduce( MPI_IN_PLACE, &max_displ2, 1, MPI_DOUBLE, MPI_MAX, *mpi );
        const double max_displ = std::sqrt( max_displ2 );
        const double slack = ghost_thickness - ctx.halo();   // displacement the ghost layer covers
        if( max_displ > slack )
          lerr << "compute_stress_grid_mdstresslab: largest displacement " << max_displ << " ang > " << slack
               << " ang covered by the ghost layer: Piola stress may miss atoms within " << max_displ - slack
               << " ang of the sub-domain boundaries (raise displacement_margin in mdstresslab_init)" << std::endl;
      }

      // MDStressLab++ reports on std::cout from its grid and stress constructors on: mute it until the end
      auto mute = std::make_unique<MDStressLabMuteStdout>( ! *verbose );
      const auto t_start = std::chrono::steady_clock::now();

      // --- grid points: subcell centers of the local (non ghost) cells -------------------
      const IJK inner = dims - 2 * gl;
      const ssize_t n_sub = subdiv * subdiv * subdiv;
      const size_t n_points = grid_cell_count( inner ) * n_sub;
      ::Grid<Current> points( n_points );
      std::unique_ptr< ::Grid<Reference> > points0;
      if( do_piola ) points0 = std::make_unique< ::Grid<Reference> >( n_points );
      const double sub_size = cell_size / subdiv;
      std::vector<size_t> point_cell( n_points );   // grid cell index of each point
      std::vector<size_t> point_sub( n_points );    // subcell index inside the cell
      {
        size_t p = 0;
        for(ssize_t k=0;k<inner.k;k++) for(ssize_t j=0;j<inner.j;j++) for(ssize_t i=0;i<inner.i;i++)
        {
          const IJK loc = IJK{i,j,k} + gl;
          const Vec3d corner = g.cell_position( loc );
          for(ssize_t sk=0;sk<subdiv;sk++) for(ssize_t sj=0;sj<subdiv;sj++) for(ssize_t si=0;si<subdiv;si++)
          {
            const Vec3d q = corner + Vec3d{ (si+0.5)*sub_size , (sj+0.5)*sub_size , (sk+0.5)*sub_size };
            const Vec3d xq = xform * q;
            points.coordinates[p] = Vector3d( xq.x, xq.y, xq.z );
            if( do_piola ) { const Vec3d xq0 = xf0 * q; points0->coordinates[p] = Vector3d( xq0.x, xq0.y, xq0.z ); }
            point_cell[p] = grid_ijk_to_index( dims , loc );
            point_sub[p] = grid_ijk_to_index( IJK{subdiv,subdiv,subdiv} , IJK{si,sj,sk} );
            ++ p;
          }
        }
      }

      // --- method dedr builds bond forces from the model's process_dEdr callback. Some models provide
      // the callback with terms that are not the bond derivatives of their energy (many-body models whose
      // energy is not written per bond): check once against the projected decomposition on an isolated
      // cluster cut from the configuration, inside one virial sphere that encloses all its bonds, where any
      // valid decomposition gives the same stress -sum_i r_i (x) f_i / V.
      if( ! projected_method && ! ctx.dedr_checked )
      {
        check_dedr( config, n_atoms, ctx );
        ctx.dedr_checked = true;
      }

      // --- stress ------------------------------------------------------------------------
      MethodSphere sphere( ctx.radius , ctx.weight );
      Stress<MethodSphere,Cauchy> cauchy( sphere , &points );
      std::unique_ptr< Stress<MethodSphere,Piola> > piola_stress;
      if( do_piola ) piola_stress = std::make_unique< Stress<MethodSphere,Piola> >( sphere , points0.get() );
      const bool projected = projected_method;
      try
      {
        if( n_points > 0 )
        {
          if( do_piola ) calculateStress( &config, *ctx.kim, std::tie(*piola_stress), std::tie(cauchy), projected );
          else           calculateStress( &config, *ctx.kim, std::tie(), std::tie(cauchy), projected );
        }
      }
      catch( const std::exception& e )
      {
        fatal_error() << "compute_stress_grid_mdstresslab: MDStressLab++ failed (" << e.what() << ")"
                      << ( projected ? "" : ". Models without process_dEdr need method: projected" ) << std::endl;
      }

      mute.reset();

      // --- store in grid_cell_values -----------------------------------------------------
      // stress in GPa (MDStressLab++ gives eV/ang^3), mass density in g/cm^3, velocity in m/s
      constexpr double eV_per_ang3_to_GPa = 160.21766208;
      constexpr double Da_per_ang3_to_g_per_cm3 = 1.66053906660;
      constexpr double ang_per_ps_to_m_per_s = 100.0;

      GridCellValues& gcv = *grid_cell_values;
      if( gcv.grid_dims() != dims ) gcv.set_grid_dims( dims );   // load balancing changed the sub-domain: values reset
      gcv.set_ghost_layers( gl );
      gcv.set_grid_offset( g.offset() );
      const std::string prefix = field_prefix.has_value() ? *field_prefix : ctx.weight;
      struct OutField { std::string name; size_t comps; };
      std::vector<OutField> out = { { prefix+"_stress" , 9 } , { prefix+"_mass_density" , 1 } , { prefix+"_velocity" , 3 } };
      if( do_piola ) out.push_back( { prefix+"_piola" , 9 } );
      for(const auto& f : out)
      {
        if( ! gcv.has_field(f.name) ) gcv.add_field( f.name , subdiv , f.comps );
        else if( gcv.field(f.name).m_subdiv != size_t(subdiv) )
          fatal_error() << "compute_stress_grid_mdstresslab: field " << f.name << " exists with another grid_subdiv" << std::endl;
      }
      auto acc_s = gcv.field_data( prefix+"_stress" );
      auto acc_m = gcv.field_data( prefix+"_mass_density" );
      auto acc_v = gcv.field_data( prefix+"_velocity" );
      auto acc_p = do_piola ? gcv.field_data( prefix+"_piola" ) : acc_s;
      const size_t stride = acc_s.m_stride;

#     pragma omp parallel for
      for(size_t p=0;p<n_points;p++)
      {
        const size_t c = point_cell[p] * stride;
        const size_t s = point_sub[p];
        const Matrix3d& sig = cauchy.field[p];
        for(int a=0;a<3;a++) for(int b=0;b<3;b++) acc_s.m_data_ptr[ c + s*9 + 3*a+b ] = sig(a,b) * eV_per_ang3_to_GPa;
        acc_m.m_data_ptr[ c + s ] = cauchy.massDensityField[p] * Da_per_ang3_to_g_per_cm3;
        for(int a=0;a<3;a++) acc_v.m_data_ptr[ c + s*3 + a ] = cauchy.velocityField[p](a) * ang_per_ps_to_m_per_s;
        if( do_piola )
        {
          const Matrix3d& P = piola_stress->field[p];
          for(int a=0;a<3;a++) for(int b=0;b<3;b++) acc_p.m_data_ptr[ c + s*9 + 3*a+b ] = P(a,b) * eV_per_ang3_to_GPa;
        }
      }

      const double t_local = std::chrono::duration<double>( std::chrono::steady_clock::now() - t_start ).count();
      double t_max = t_local;
      MPI_Allreduce( MPI_IN_PLACE, &t_max, 1, MPI_DOUBLE, MPI_MAX, *mpi );
      unsigned long long counts[2] = { n_points , n_atoms };
      MPI_Allreduce( MPI_IN_PLACE, counts, 2, MPI_UNSIGNED_LONG_LONG, MPI_SUM, *mpi );
      lout << "MDStressLab++: " << ctx.weight << " stress (" << *method << ( do_piola ? ", Cauchy + Piola" : ", Cauchy" )
           << ") at " << counts[0] << " points, " << counts[1] << " atoms incl. ghosts, " << t_max << " s" << std::endl;
    }

    // stress of an isolated cluster (atoms of config within 1.5 x influence distance of atom 0) at its
    // centre, virial sphere enclosing all bonds, with both decompositions; fatal if they differ
    inline void check_dedr( const Configuration & config, size_t n_atoms, const MDStressLabContext & ctx )
    {
      if( n_atoms < 2 ) return;
      const MatrixXd & x = config.coordinates.at(Current);
      const Vector3d c0( x(0,0), x(0,1), x(0,2) );
      const double rcl = 1.5 * ctx.influence_distance;
      std::vector<size_t> sel;
      for( size_t a = 0; a < n_atoms && sel.size() < 200; a++ ) if( ( Vector3d( x(a,0), x(a,1), x(a,2) ) - c0 ).norm() < rcl ) sel.push_back( a );
      if( sel.size() < 3 ) return;
      Configuration cl( sel.size() , 0 );
      cl.species.resize( sel.size() );
      for( size_t k = 0; k < sel.size(); k++ )
      {
        for( int d = 0; d < 3; d++ ) cl.coordinates[Current]( k, d ) = x( sel[k], d );
        cl.velocities.row(k).setZero();
        cl.masses(k) = config.masses( sel[k] );
        cl.species[k] = config.species[ sel[k] ];
      }
      ::Grid<Current> pt( 1 );
      pt.coordinates[0] = c0;
      MethodSphere big( rcl + 2.0 * ctx.influence_distance + 1.0 , "virial" );
      Stress<MethodSphere,Cauchy> sd( big , &pt ), sp( big , &pt );
      try
      {
        calculateStress( &cl, *ctx.kim, std::tie(), std::tie(sd), false );
        calculateStress( &cl, *ctx.kim, std::tie(), std::tie(sp), true );
      }
      catch( const std::exception & e )
      {
        fatal_error() << "compute_stress_grid_mdstresslab: method dedr fails with model " << ctx.model << " (" << e.what() << "), use method: projected" << std::endl;
      }
      const double ref = std::max( sp.field[0].norm() , 1.0e-12 );
      const double diff = ( sd.field[0] - sp.field[0] ).norm() / ref;
      ldbg << "compute_stress_grid_mdstresslab: dedr vs projected on a " << sel.size() << "-atom cluster, relative difference " << diff << std::endl;
      if( diff > 1.0e-3 )   // valid models: ~1e-6 (round-off of the projection)
        fatal_error() << "compute_stress_grid_mdstresslab: with model " << ctx.model << ", the bond forces of method dedr (process_dEdr) do not "
                      << "reproduce the model's forces (cluster stress differs from method projected by " << diff * 100.0 << " %): use method: projected" << std::endl;
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Stress field on the exaStamp grid with MDStressLab++: Cauchy stress (potential + kinetic,
with velocities relative to the local continuum velocity), mass density and continuum
velocity at the centers of the grid_subdiv^3 subcells of each local cell, averaged over the
sphere set by mdstresslab_init. Optionally the first Piola-Kirchhoff stress (piola: true),
at the same grid-space points mapped by the reference xform.

Each MPI process computes the points of its own cells from its atoms and ghosts (no extra
communication; the ghost layer is sized by mdstresslab_init), so load balancing needs
nothing special. Results go to grid_cell_values, one field per quantity:
  <prefix>_stress (9 comp., GPa), <prefix>_mass_density (g/cm^3), <prefix>_velocity (3, m/s),
  <prefix>_piola (9, GPa)
with <prefix> = field_prefix, default the weight function (hardy / virial). Write them with
write_grid_vtk. Tension positive (stress, not pressure).

Ghost velocities must be up to date: run ghost_update_r_v before. For piola, grid_t0 holds
the reference positions of the same particles in the same layout (see the pore collapse
sample, data/samples/mdstresslab/); the image closest to the current position is used for
atoms that crossed a periodic boundary. Atoms are gathered by reference position for the
Piola stress: set displacement_margin in mdstresslab_init to the largest displacement
(reported when the ghost layer is too thin for it).

  - ghost_update_r_v
  - compute_stress_grid_mdstresslab: { grid_subdiv: 1, method: dedr }
  - write_grid_vtk: { filename: "stress_%09d" }
)EOF";
    }
  };

  template<class GridT> using StressGridMDStressLabTmpl = StressGridMDStressLab<GridT>;

  ONIKA_AUTORUN_INIT(compute_stress_grid_mdstresslab)
  {
    OperatorNodeFactory::instance()->register_factory( "compute_stress_grid_mdstresslab", make_grid_variant_operator< StressGridMDStressLabTmpl > );
  }
}

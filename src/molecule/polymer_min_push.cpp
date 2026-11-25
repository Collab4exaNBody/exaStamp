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
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <onika/log.h>
#include <onika/math/basic_types_operators.h>

#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/molecule/polymer_links.h>

#include <algorithm>
#include <cmath>
#include <mpi.h>

namespace exaStamp
{
  using namespace exanb;

  template< class GridT , class = AssertGridHasFields< GridT, field::_fx, field::_type > >
  class PolymerMinPush : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                 , mpi                       , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                    , grid                      , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( Domain                   , domain                    , INPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies          , species                   , INPUT , REQUIRED );
    ADD_SLOT( double                   , dt                        , INPUT , REQUIRED );
    ADD_SLOT( PolymerisationParameters , polymerisation_parameters , INPUT , REQUIRED );
    ADD_SLOT( PolymerisationState      , polymerisation_state      , INPUT_OUTPUT , REQUIRED );

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Steepest descent step of the polymerisation minimisation phase (Stamp4 minimisation), in place of the velocity Verlet
step : r += F/m dt_min^2 / 2, velocities unchanged. dt_min grows by sqrt(10) when the largest force component changes
by less than 10%, and stays below dt. Force components are clipped to conv_force_max. The minimisation has converged
when all force components are below lim_force. Uses the accelerations of the last force computation.
)EOF";
    }

    inline void execute () override final
    {
      const auto& p = *polymerisation_parameters;
      auto& s = *polymerisation_state;
      auto cells = grid->cells();
      const size_t n_cells = grid->number_of_cells();

      // largest force component
      double fmax = 0.0;
      for(size_t c=0;c<n_cells;c++)
      {
        if( grid->is_ghost_cell(c) ) continue;
        const size_t np = cells[c].size();
        for(size_t pi=0;pi<np;pi++)
        {
          const double m = species->at( cells[c][field::type][pi] ).m_mass;
          fmax = std::max( { fmax , std::fabs(m*cells[c][field::fx][pi]) , std::fabs(m*cells[c][field::fy][pi]) , std::fabs(m*cells[c][field::fz][pi]) } );
        }
      }
      MPI_Allreduce( MPI_IN_PLACE, &fmax, 1, MPI_DOUBLE, MPI_MAX, *mpi );

      if( s.m_dt_min == 0.0 ) s.m_dt_min = *dt;
      if( std::fabs( fmax - s.m_fmax_old ) <= 0.1 * s.m_fmax_old ) s.m_dt_min *= std::sqrt(10.);
      double h = std::min( s.m_dt_min , *dt );
      // Stamp4 lower bound dt >= 5e-24 / Fmax (SI) : 5e-24 N.s = 30.11 Da.ang/ps (internal units)
      if( fmax > 0.0 ) h = std::max( h , 30.1107 / fmax );
      h = std::min( h , *dt );
      s.m_fmax_old = fmax;

      const Mat3d inv_xform = domain->inv_xform();
      const bool identity = domain->xform_is_identity();
      const double fclip = p.m_conv_force_max;
      int converged = 1;
      for(size_t c=0;c<n_cells;c++)
      {
        if( grid->is_ghost_cell(c) ) continue;
        const size_t np = cells[c].size();
        for(size_t pi=0;pi<np;pi++)
        {
          const double m = species->at( cells[c][field::type][pi] ).m_mass;
          Vec3d f = { m*cells[c][field::fx][pi] , m*cells[c][field::fy][pi] , m*cells[c][field::fz][pi] };
          f.x = std::max( -fclip , std::min( fclip , f.x ) );
          f.y = std::max( -fclip , std::min( fclip , f.y ) );
          f.z = std::max( -fclip , std::min( fclip , f.z ) );
          if( std::fabs(f.x) > p.m_lim_force || std::fabs(f.y) > p.m_lim_force || std::fabs(f.z) > p.m_lim_force ) converged = 0;
          Vec3d dr = f * ( 0.5 * h * h / m );
          if( ! identity ) dr = inv_xform * dr;
          cells[c][field::rx][pi] += dr.x;
          cells[c][field::ry][pi] += dr.y;
          cells[c][field::rz][pi] += dr.z;
        }
      }
      MPI_Allreduce( MPI_IN_PLACE, &converged, 1, MPI_INT, MPI_MIN, *mpi );
      if( converged ) { s.m_min_done = 1; lout << "polymerisation : minimisation converged (largest force component "<<fmax<<")" << std::endl; }
    }
  };

  template<class GridT> using PolymerMinPushTmpl = PolymerMinPush<GridT>;

  ONIKA_AUTORUN_INIT(polymer_min_push)
  {
    OperatorNodeFactory::instance()->register_factory( "polymer_min_push", make_grid_variant_operator< PolymerMinPushTmpl > );
  }

}

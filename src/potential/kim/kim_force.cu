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

#include <exanb/core/concurent_add_contributions.h>
#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exanb/particle_neighbors/chunk_neighbors_apply.h>

#include <onika/log.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <onika/physics/units.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>

#include "kim.h"

#include <omp.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  template <class GridT, class = AssertGridHasFields<GridT, field::_ep, field::_fx, field::_fy, field::_fz, field::_type>>
  class KIMForce : public OperatorNode
  {
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors        , INPUT        , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( bool                      , trigger_move_particles , INPUT        , OPTIONAL , DocString{"true when particles were moved and neighbor lists rebuilt this step; without it the clusters are rebuilt every call"} );
    ADD_SLOT( double                    , rcut_inc               , INPUT        , 0.0   , DocString{"neighbor list skin: clusters keep neighbors up to cutoff + rcut_inc"} );
    ADD_SLOT( long                      , block_cells            , INPUT        , 3     , DocString{"one KIM call per block of block_cells^3 grid cells"} );
    ADD_SLOT( double                    , rcut_max               , INPUT_OUTPUT , 0.0   , DocString{"max cutoff over all potentials"} );
    ADD_SLOT( GridT                     , grid                   , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain                 , INPUT        , REQUIRED );
    ADD_SLOT( KIMContext                , kim_ctx                , INPUT_OUTPUT , REQUIRED , DocString{"model set up by kim_init"} );

    static constexpr bool has_virial_field = GridHasField<GridT, field::_virial>::value;

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(

Forces, energies and virials from the OpenKIM model loaded by kim_init.

The owned cells are cut into blocks of block_cells^3 cells, one KIM call per block: the block
atoms are contributing, their neighbors (ghosts included) are not. The clusters are built when
neighbor lists are rebuilt (trigger_move_particles), with neighbors up to cutoff + rcut_inc;
other steps only refresh the coordinates. Forces and per-atom virials of every particle of the
call are added to the grid, ghosts included, so the ghost layer is zeroed before and folded back
after the computation (config_kim.msp does both):

includes:
  - config_kim.msp

kim_init: { model: SW_StillingerWeber_1985_Si__MO_405512056662_006 }

compute_force:
  - kim_force

The per-atom virial is the model's partialParticleVirial: each dE/dr_ij term is split half
to i and half to j.

Host only: one model instance per OpenMP thread.

)EOF";
    }

    inline void execute() override final
    {
      KIMContext & kc = *kim_ctx;
      if( ! kc.initialized() ) fatal_error() << "kim_force: no KIM model, kim_init must run first" << std::endl;
      *rcut_max = std::max( { *rcut_max, kc.info.cutoff, kc.info.influence_distance } );
      if( has_virial_field && ! kc.info.particle_virial )
        fatal_error() << "kim_force: model " << kc.info.model << " does not compute per-atom virials, needed by this grid flavor" << std::endl;

      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );
      const size_t ncells = grid->number_of_cells();
      if( ncells == 0 ) return;

      const size_t nt = omp_get_max_threads();
      while( kc.m_thread_ctx.size() < nt ) kc.m_thread_ctx.push_back( kim_make_thread_context( kc.info ) );

      const ssize_t gl = grid->ghost_layers();
      const IJK dims = grid->dimension();
      const IJK inner = dims - 2 * gl;
      if( inner.i <= 0 || inner.j <= 0 || inner.k <= 0 ) return;
      const ssize_t b = std::max( 1L, *block_cells );
      const IJK nblocks = { ( inner.i + b - 1 ) / b, ( inner.j + b - 1 ) / b, ( inner.k + b - 1 ) / b };
      const ssize_t total_blocks = nblocks.i * nblocks.j * nblocks.k;

      const Mat3d xform = domain->xform();
      const bool identity = domain->xform_is_identity();

      // clusters: rebuilt with the neighbor lists, or when anything they depend on changed
      const size_t * offsets = grid->cell_particle_offset_data();
      bool rebuild = ! kc.blocks_valid || kc.block_cells != b || kc.blocks.size() != size_t(total_blocks)
                  || ! trigger_move_particles.has_value() || *trigger_move_particles
                  || kc.cell_offsets.size() != ncells + 1
                  || std::memcmp( kc.cell_offsets.data(), offsets, ( ncells + 1 ) * sizeof(size_t) ) != 0;
      if( rebuild )
      {
        kc.blocks.resize( total_blocks );
        const double skin = std::max( 0.0, *rcut_inc );
#       pragma omp parallel for schedule(dynamic,1)
        for( ssize_t blk = 0; blk < total_blocks; ++blk )
        {
          IJK start, end;
          block_range( blk, nblocks, b, gl, dims, start, end );
          build_block( kc.blocks[blk], *kc.m_thread_ctx[ omp_get_thread_num() ], kc.info, start, end, xform, identity, skin );
        }
        kc.cell_offsets.assign( offsets, offsets + ncells + 1 );
        kc.block_cells = b;
        kc.blocks_valid = true;
      }

      const double ev = ONIKA_CONST_QUANTITY( 1. * eV ).convert();
      const double energy_conv = kc.info.energy_factor * ev;
      const double force_conv = kc.info.energy_factor / kc.info.length_factor * ev;
      const double inv_length = 1.0 / kc.info.length_factor;

#     pragma omp parallel for schedule(dynamic,1)
      for( ssize_t blk = 0; blk < total_blocks; ++blk )
      {
        if( kc.blocks[blk].ncontrib == 0 ) continue;
        compute_block( kc.blocks[blk], *kc.m_thread_ctx[ omp_get_thread_num() ], kc.info, xform, identity, inv_length, energy_conv, force_conv );
      }
    }

  private:
    static inline void block_range( ssize_t blk, const IJK & nblocks, ssize_t b, ssize_t gl, const IJK & dims, IJK & start, IJK & end )
    {
      const IJK bloc = { blk % nblocks.i, ( blk / nblocks.i ) % nblocks.j, blk / ( nblocks.i * nblocks.j ) };
      start = IJK{ gl, gl, gl } + bloc * b;
      end = { std::min( start.i + b, dims.i - gl ), std::min( start.j + b, dims.j - gl ), std::min( start.k + b, dims.k - gl ) };
    }

    template<class CellsT>
    static inline Vec3d position( const CellsT * cells, size_t c, unsigned int p, const Mat3d & xform, bool identity )
    {
      const Vec3d r = { cells[c][field::rx][p], cells[c][field::ry][p], cells[c][field::rz][p] };
      return identity ? r : xform * r;
    }

    inline void build_block( KIMBlock & blk, KIMThreadContext & ctx, const KIMModelInfo & info, const IJK & start, const IJK & end,
                             const Mat3d & xform, bool identity, double skin )
    {
      auto * cells = grid->cells();
      const size_t * offsets = grid->cell_particle_offset_data();
      const IJK dims = grid->dimension();
      const size_t nlists = info.nl_cutoffs.size();
      const double rmax = info.cutoff + skin;
      const double rc2 = rmax * rmax;

      blk.np = 0; blk.ncontrib = 0;
      blk.species.clear(); blk.contributing.clear(); blk.cell.clear(); blk.part.clear();
      blk.nl_start.resize( nlists ); blk.nl_index.resize( nlists );
      for( size_t l = 0; l < nlists; ++l ) { blk.nl_start[l].clear(); blk.nl_index[l].clear(); }
      ctx.pos.clear();
      ctx.index_map.clear();

      auto add_particle = [&]( size_t c, unsigned int p, int contrib, const Vec3d & r )
      {
        blk.species.push_back( info.species_codes[ cells[c][field::type][p] ] );
        blk.contributing.push_back( contrib );
        blk.cell.push_back( c ); blk.part.push_back( p );
        ctx.pos.push_back( r.x ); ctx.pos.push_back( r.y ); ctx.pos.push_back( r.z );
        return blk.np ++;
      };

      // block atoms: contributing, in cell order
      for( ssize_t k = start.k; k < end.k; ++k ) for( ssize_t j = start.j; j < end.j; ++j ) for( ssize_t i = start.i; i < end.i; ++i )
      {
        const size_t c = grid_ijk_to_index( dims, IJK{ i, j, k } );
        const unsigned int n = cells[c].size();
        for( unsigned int p = 0; p < n; ++p )
        {
          bool ins = false;
          ctx.index_map.find_or_insert( offsets[c] + p, blk.np, ins );
          add_particle( c, p, 1, position( cells, c, p, xform, identity ) );
        }
      }
      blk.ncontrib = blk.np;

      // neighbor lists of the block atoms (same order), up to cutoff + skin; neighbors outside the
      // block are added as non contributing
      std::vector<double> cut2( nlists );
      for( size_t l = 0; l < nlists; ++l ) cut2[l] = ( info.nl_cutoffs[l] + skin ) * ( info.nl_cutoffs[l] + skin );
      int a_base = 0;
      for( ssize_t k = start.k; k < end.k; ++k ) for( ssize_t j = start.j; j < end.j; ++j ) for( ssize_t i = start.i; i < end.i; ++i )
      {
        const IJK loc = { i, j, k };
        const size_t c = grid_ijk_to_index( dims, loc );
        const unsigned int n = cells[c].size();
        if( n == 0 ) continue;
        ctx.nbh_owner.clear(); ctx.nbh_index.clear(); ctx.nbh_d2.clear();
        apply_cell_particle_neighbors( *grid, *chunk_neighbors, c, loc, std::false_type(),
          [&]( unsigned int p_a, size_t cell_b, unsigned int p_b, size_t )
          {
            const int la = a_base + int(p_a);
            const Vec3d rb = position( cells, cell_b, p_b, xform, identity );
            const Vec3d d = rb - Vec3d{ ctx.pos[3*la], ctx.pos[3*la+1], ctx.pos[3*la+2] };
            const double d2 = dot( d, d );
            if( d2 >= rc2 ) return;
            bool ins = false;
            int lb = ctx.index_map.find_or_insert( offsets[cell_b] + p_b, blk.np, ins );
            if( ins ) lb = add_particle( cell_b, p_b, 0, rb );
            ctx.nbh_owner.push_back( p_a ); ctx.nbh_index.push_back( lb ); ctx.nbh_d2.push_back( d2 );
          } );
        // entries come grouped by p_a, in increasing order
        size_t q = 0;
        for( unsigned int pa = 0; pa < n; ++pa )
        {
          const size_t q0 = q;
          while( q < ctx.nbh_owner.size() && ctx.nbh_owner[q] == pa ) ++ q;
          for( size_t l = 0; l < nlists; ++l )
          {
            blk.nl_start[l].push_back( blk.nl_index[l].size() );
            for( size_t e = q0; e < q; ++e ) if( ctx.nbh_d2[e] < cut2[l] ) blk.nl_index[l].push_back( ctx.nbh_index[e] );
          }
        }
        if( q != ctx.nbh_owner.size() ) fatal_error() << "kim_force: unexpected neighbor list order" << std::endl;
        a_base += n;
      }

      // models that need the neighbors of non-contributing particles: complete lists for the first ring
      // (the padding atoms added above), found in the cells around theirs; their own new neighbors form
      // the second ring, added with empty lists. The ghost layer is 2 x cutoff thick (kim_init).
      if( info.noncontrib_neighbors )
      {
        const int n1 = blk.np;
        const ssize_t ns = static_cast<ssize_t>( std::ceil( rmax / ( grid->cell_size() * domain->xform_min_scale() ) ) );
        for( int la = blk.ncontrib; la < n1; ++la )
        {
          const size_t c = blk.cell[la];
          const unsigned int pa = blk.part[la];
          const IJK loc = grid_index_to_ijk( dims, c );
          const Vec3d ra = { ctx.pos[3*la], ctx.pos[3*la+1], ctx.pos[3*la+2] };
          ctx.nbh_index.clear(); ctx.nbh_d2.clear();
          for( ssize_t dk = -ns; dk <= ns; ++dk ) for( ssize_t dj = -ns; dj <= ns; ++dj ) for( ssize_t di = -ns; di <= ns; ++di )
          {
            const IJK lb_loc = { loc.i + di, loc.j + dj, loc.k + dk };
            if( lb_loc.i < 0 || lb_loc.j < 0 || lb_loc.k < 0 || lb_loc.i >= dims.i || lb_loc.j >= dims.j || lb_loc.k >= dims.k ) continue;
            const size_t cb = grid_ijk_to_index( dims, lb_loc );
            const unsigned int nb = cells[cb].size();
            for( unsigned int pb = 0; pb < nb; ++pb )
            {
              if( cb == c && pb == pa ) continue;
              const Vec3d rb = position( cells, cb, pb, xform, identity );
              const Vec3d d = rb - ra;
              const double d2 = dot( d, d );
              if( d2 >= rc2 ) continue;
              bool ins = false;
              int lb = ctx.index_map.find_or_insert( offsets[cb] + pb, blk.np, ins );
              if( ins ) lb = add_particle( cb, pb, 0, rb );
              ctx.nbh_index.push_back( lb ); ctx.nbh_d2.push_back( d2 );
            }
          }
          for( size_t l = 0; l < nlists; ++l )
          {
            blk.nl_start[l].push_back( blk.nl_index[l].size() );
            for( size_t e = 0; e < ctx.nbh_index.size(); ++e ) if( ctx.nbh_d2[e] < cut2[l] ) blk.nl_index[l].push_back( ctx.nbh_index[e] );
          }
        }
      }
      for( size_t l = 0; l < nlists; ++l ) blk.nl_start[l].push_back( blk.nl_index[l].size() );
    }

    inline void compute_block( const KIMBlock & blk, KIMThreadContext & ctx, const KIMModelInfo & info,
                               const Mat3d & xform, bool identity, double inv_length, double energy_conv, double force_conv )
    {
      auto * cells = grid->cells();
      const size_t np = blk.np;
      ctx.bind( blk, has_virial_field );
      for( size_t l = 0; l < np; ++l )
      {
        const Vec3d r = position( cells, blk.cell[l], blk.part[l], xform, identity ) * inv_length;
        ctx.coords[3*l] = r.x; ctx.coords[3*l+1] = r.y; ctx.coords[3*l+2] = r.z;
      }
      if( ctx.model->Compute( ctx.args ) ) fatal_error() << "kim_force: KIM::Model::Compute failed (model " << info.model << ")" << std::endl;

      // forces and virials of every particle of the call, energies of the block atoms
      for( size_t l = 0; l < np; ++l )
      {
        const size_t c = blk.cell[l];
        const unsigned int p = blk.part[l];
        atomic_add_contribution( cells[c][field::fx][p], ctx.forces[3*l+0] * force_conv );
        atomic_add_contribution( cells[c][field::fy][p], ctx.forces[3*l+1] * force_conv );
        atomic_add_contribution( cells[c][field::fz][p], ctx.forces[3*l+2] * force_conv );
        if( int(l) < blk.ncontrib ) cells[c][field::ep][p] += ctx.particle_energy[l] * energy_conv; // a block atom is in one block only
        if constexpr ( has_virial_field )
        {
          const double * v = ctx.particle_virial.data() + 6 * l; // xx yy zz yz xz xy
          const Mat3d vir = Mat3d{ v[0], v[5], v[4],
                                   v[5], v[1], v[3],
                                   v[4], v[3], v[2] } * ( - energy_conv );
          atomic_add_contribution( cells[c][field::virial][p], vir );
        }
      }
    }
  };

  template<class GridT> using KIMForceTmpl = KIMForce<GridT>;

  ONIKA_AUTORUN_INIT(kim_force)
  {
    OperatorNodeFactory::instance()->register_factory( "kim_force", make_grid_variant_operator<KIMForceTmpl> );
  }
}

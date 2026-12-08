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

// =====================================================================================================
// ljexp6rf_pc_ell / ljexp6rf_pc_ell_fp32 : same physics as ljexp6rf_pc / ljexp6rf_pc_fp32, GPU-oriented layout
//  - {x,y,z,charge} of every particle (ghosts included) packed once per step in 32-byte elements, plus a type array ;
//  - ELL neighbor list (exanb/particle_neighbors/chunk_neighbors_ell.h), decoded only when the chunk neighbor
//    lists are rebuilt ;
//  - one thread per particle, no atomics ; the particle owns its force, energy and virial.
// Full lists only (use_symmetry: false) and no pair weights: the flexible molecule configuration
// (intramolecular pairs are removed from the lists by extramolecular_neighbors).
// =====================================================================================================

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/xform.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <exanb/compute/compute_cell_particle_pairs.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid_algorithm.h>
#include <onika/log.h>
#include <onika/parallel/block_parallel_for.h>

#include <exaStamp/potential/ljexp6rf/ljexp6rf.h>

#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exanb/particle_neighbors/chunk_neighbors_ell.h>

#include <map>
#include <memory>

namespace exaStamp
{
  using namespace exanb;

  struct alignas(32) LJExp6RFPackedAtom { double x, y, z, q; };
  using LJExp6RFPackedType = uint16_t;

  // pack {rx,ry,rz,charge} and type of every particle of a cell at offset[cell]+p
  template<class CellsT, bool PerAtomCharge>
  struct LJExp6RFEllPackFunctor
  {
    CellsT m_cells;
    const size_t * m_offset = nullptr;
    const ParticleSpecie * m_species = nullptr;
    LJExp6RFPackedAtom * m_pos = nullptr;
    LJExp6RFPackedType * m_type = nullptr;
    IJK m_dims = {0,0,0};
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
    {
      const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
      const unsigned int n = m_cells[cell].size();
      const double * __restrict__ rx = m_cells[cell].field_pointer_or_null(field::rx);
      const double * __restrict__ ry = m_cells[cell].field_pointer_or_null(field::ry);
      const double * __restrict__ rz = m_cells[cell].field_pointer_or_null(field::rz);
      const auto * __restrict__ type = m_cells[cell].field_pointer_or_null(field::type);
      [[maybe_unused]] const double * __restrict__ charge = m_cells[cell].field_pointer_or_null(field::charge);
      LJExp6RFPackedAtom * __restrict__ out = m_pos + m_offset[cell];
      LJExp6RFPackedType * __restrict__ out_type = m_type + m_offset[cell];
      for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE)
      {
        const unsigned int t = type[p];
        double q = 0.0;
        if constexpr (  PerAtomCharge ) q = charge[p];
        if constexpr ( !PerAtomCharge ) q = m_species[t].m_charge;
        out[p] = LJExp6RFPackedAtom{ rx[p], ry[p], rz[p], q };
        out_type[p] = static_cast<LJExp6RFPackedType>( t );
      }
    }
  };

  // one thread per particle of the cell (block = cell), loop over its ELL neighbors.
  // Same arithmetic, in the same order, as LJExp6RFForceOp (ljexp6rf.cu) without symmetry nor weights.
  // ThermoStep: energy and virial (ljexp6rf_pc computes both or none).
  template<class CellsT, class ParmsT, bool ThermoStep, bool RFSelfPairs, bool HasXForm>
  struct LJExp6RFEllForceFunctor
  {
    static inline constexpr bool MixedPrecision = std::is_same_v<ParmsT,LJExp6RFParmsFP32>;

    CellsT m_cells;
    const size_t * m_offset = nullptr;
    const LJExp6RFPackedAtom * m_pos = nullptr;
    const LJExp6RFPackedType * m_type = nullptr;
    const uint32_t * m_nbh = nullptr;
    const uint32_t * m_count = nullptr;
    size_t m_stride = 0;
    IJK m_dims = {0,0,0};
    const ParmsT * m_params = nullptr;
    double m_rcut2 = 0.0;
    LinearXForm m_xform = {};

    ONIKA_HOST_DEVICE_FUNC inline void operator () ( const onikaInt3_t& c ) const
    {
      const size_t cell = grid_ijk_to_index( m_dims , IJK{ c.x , c.y , c.z } );
      const unsigned int n = m_cells[cell].size();
      double * __restrict__ fx = m_cells[cell].field_pointer_or_null(field::fx);
      double * __restrict__ fy = m_cells[cell].field_pointer_or_null(field::fy);
      double * __restrict__ fz = m_cells[cell].field_pointer_or_null(field::fz);
      [[maybe_unused]] double * __restrict__ ep = m_cells[cell].field_pointer_or_null(field::ep);
      [[maybe_unused]] Mat3d * __restrict__ vir = m_cells[cell].field_pointer_or_null(field::virial);
      const size_t base = m_offset[cell];
      for(unsigned int p=ONIKA_CU_THREAD_IDX; p<n; p+=ONIKA_CU_BLOCK_SIZE)
      {
        const size_t i = base + p;
        const LJExp6RFPackedAtom a = m_pos[i];
        const unsigned int type_a = m_type[i];
        const unsigned int nn = m_count[i];
        Vec3d f = {0.,0.,0.};
        [[maybe_unused]] double e_sum = 0.0;
        [[maybe_unused]] Mat3d v_sum = {0.,0.,0.,0.,0.,0.,0.,0.,0.};
        if constexpr ( ThermoStep && RFSelfPairs )
        {
          const double e_self = m_params[ unique_pair_id(type_a,type_a) ].compute_self_energy( a.q * a.q );
          e_sum += 0.5 * e_self;
        }
        for(unsigned int j=0;j<nn;j++)
        {
          const size_t k = m_nbh[ size_t(j) * m_stride + i ];
          const LJExp6RFPackedAtom b = m_pos[k];
          Vec3d dr = { b.x - a.x , b.y - a.y , b.z - a.z };
          if constexpr ( HasXForm ) dr = m_xform.transformCoord( dr );
          const double d2 = norm2(dr);
          if( d2 > 0.0 && d2 <= m_rcut2 )
          {
            const unsigned int pair_id = unique_pair_id( type_a , static_cast<unsigned int>( m_type[k] ) );
            double e = 0.0;
            double de = 0.0; // (dE/dr) / r
            if constexpr ( MixedPrecision )
            {
              float de_over_r = 0.0f;
              float e_fp32 = 0.0f;
              m_params[pair_id].compute_force_energy( static_cast<float>(d2), static_cast<float>(a.q * b.q), de_over_r, e_fp32 );
              e = static_cast<double>(e_fp32);
              de = static_cast<double>(de_over_r);
            }
            else
            {
              const double r = std::sqrt(d2);
              auto [ de_r , e_r ] = m_params[pair_id].compute_force_energy( r, a.q * b.q );
              e = e_r; de = de_r;
              de /= r;
            }
            const Vec3d dr_fe = de * dr;
            f += dr_fe;
            if constexpr ( ThermoStep )
            {
              e_sum += .5 * e;
              v_sum += tensor( dr_fe, dr ) * -0.5;
            }
          }
        }
        fx[p] += f.x;
        fy[p] += f.y;
        fz[p] += f.z;
        if constexpr ( ThermoStep )
        {
          ep[p] += e_sum;
          if( vir != nullptr ) vir[p] += v_sum;
        }
      }
    }
  };

}

// GPU compatibility of the functors: must be declared before block_parallel_for is instantiated
namespace onika
{
  namespace parallel
  {
    template<class CellsT, bool Q> struct BlockParallelForFunctorTraits< exaStamp::LJExp6RFEllPackFunctor<CellsT,Q> > { static inline constexpr bool CudaCompatible = true; };
    template<class CellsT, class ParmsT, bool T, bool S, bool X> struct BlockParallelForFunctorTraits< exaStamp::LJExp6RFEllForceFunctor<CellsT,ParmsT,T,S,X> > { static inline constexpr bool CudaCompatible = true; };
  }
}

namespace exaStamp
{
  using namespace exanb;

  // ELL list and packed particle data, shared by every ljexp6rf_pc_ell[_fp32] of the simulation graph
  struct LJExp6RFEllState
  {
    EllNeighbors m_nbh;
    EllBuffer<LJExp6RFPackedAtom> m_pos;
    EllBuffer<LJExp6RFPackedType> m_type;
  };
  struct LJExp6RFEllCache
  {
    std::shared_ptr<LJExp6RFEllState> m_state;
  };

  struct LJExp6RFEllScratch
  {
    onika::memory::CudaMMVector<LJExp6RFParms> m_potentials;
    onika::memory::CudaMMVector<LJExp6RFParmsFP32> m_potentials_fp32;
  };

  template<
    class GridT,
    bool MixedPrecision,
    class = AssertGridHasFields< GridT, field::_ep ,field::_fx ,field::_fy ,field::_fz, field::_type >
    >
  class LJExp6RFParticleChargeEll : public OperatorNode
  {
    using ParmsT = std::conditional_t< MixedPrecision , LJExp6RFParmsFP32 , LJExp6RFParms >;
    // ========= I/O slots =======================
    ADD_SLOT( LJExp6RFMultiParms        , parameters          , INPUT , REQUIRED , DocString{"Pair potentials (LJ or Exp6, plus reaction field) for each pair of species"} );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors     , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( CompactGridPairWeights    , compact_nbh_weight  , INPUT , OPTIONAL , DocString{"Per neighbor pair weights: not supported, must be absent or disabled"} );
    ADD_SLOT( bool                      , enable_pair_weights , INPUT, true , DocString{"Must be false if compact_nbh_weight is available (pair weights are not supported)"} );
    ADD_SLOT( bool                      , per_atom_charge     , INPUT, true , DocString{"Use the charge field instead of species charges"} );
    ADD_SLOT( bool                      , use_symmetry        , INPUT, false , DocString{"Must be false: full neighbor lists only"} );
    ADD_SLOT( bool                      , rf_self_pairs       , INPUT, true , DocString{"Add the reaction field self energy of each atom"} );
    ADD_SLOT( bool                      , trigger_thermo_state, INPUT , OPTIONAL , DocString{"If set, energy and virial are only computed when true"} );
    ADD_SLOT( Domain                    , domain              , INPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies           , species             , INPUT , REQUIRED );

    ADD_SLOT( GridT                     , grid                , INPUT_OUTPUT );
    ADD_SLOT( double                    , rcut_max            , INPUT_OUTPUT , 0.0 , DocString{"Maximum cutoff, updated with the pair potential cutoffs"} );
    ADD_SLOT( LJExp6RFEllCache          , ljexp6rf_ell_cache  , INPUT_OUTPUT , LJExp6RFEllCache{} , DocString{"ELL neighbor list and packed particles, shared by all ljexp6rf_pc_ell of the graph"} );

    ADD_SLOT( LJExp6RFEllScratch        , scratch             , PRIVATE );

  public:
    inline std::string documentation() const override final
    {
      std::string doc = R"EOF(
Same physics and slots as ljexp6rf_pc (non-bonding forces of molecular systems: LJ or Exp6 plus reaction field, parameters
for each pair of species), with a GPU-oriented layout: positions and charges packed once per step, transposed fixed-width
(ELL) neighbor lists decoded only when the chunk neighbor lists are rebuilt, one thread per particle, no atomics.
Full neighbor lists without pair weights only (use_symmetry: false, enable_pair_weights: false), as in config_molecule.msp.
Energy and virial are only computed on thermodynamic state steps (trigger_thermo_state).
)EOF";
      if constexpr ( MixedPrecision ) doc += "Pair terms in single precision, sums of forces, energies and virial in double precision.\n";
      return doc;
    }

    inline void execute () override final
    {
      using onika::parallel::block_parallel_for;
      using onika::parallel::ParallelExecutionSpace;
      static constexpr const char * name = MixedPrecision ? "ljexp6rf_pc_ell_fp32" : "ljexp6rf_pc_ell";

      double rcut = 0.0;
      for(const auto& pot : parameters->m_potentials)
      {
        rcut = std::max( rcut , std::max( pot.m_params.m_rcut , pot.m_params.m_rf.rc ) );
      }
      *rcut_max = std::max( *rcut_max , rcut );

      const size_t n_cells = grid->number_of_cells();
      if( n_cells == 0 ) return;
      assert( chunk_neighbors->number_of_cells() == n_cells );

      if( *use_symmetry )
      {
        fatal_error() << name << ": use_symmetry is not supported (full lists only), use ljexp6rf_pc instead" << std::endl;
      }
      if( compact_nbh_weight.has_value() && *enable_pair_weights )
      {
        fatal_error() << name << ": pair weights are not supported (set enable_pair_weights: false), use ljexp6rf_pc instead" << std::endl;
      }

      const bool log_energy = trigger_thermo_state.has_value() && *trigger_thermo_state;

      // pair potentials array
      const unsigned int n_type_pairs = unique_pair_count( species->size() );
      if( scratch->m_potentials.size() != n_type_pairs )
      {
        std::map<std::string,size_t> typemap;
        for(size_t i=0;i<species->size();i++) typemap[ species->at(i).name() ] = i;
        scratch->m_potentials.assign( n_type_pairs , LJExp6RFParms{} );
        for(const auto& pot : parameters->m_potentials)
        {
          if( typemap.find(pot.m_type_a)==typemap.end() ) { fatal_error()<<"unknown type "<<pot.m_type_a<<" in potential description"<<std::endl; }
          if( typemap.find(pot.m_type_b)==typemap.end() ) { fatal_error()<<"unknown type "<<pot.m_type_b<<" in potential description"<<std::endl; }
          scratch->m_potentials[ unique_pair_id( typemap[pot.m_type_a] , typemap[pot.m_type_b] ) ] = pot.m_params;
        }
        scratch->m_potentials_fp32.assign( scratch->m_potentials.begin() , scratch->m_potentials.end() );
      }
      const ParmsT * params_ptr = nullptr;
      if constexpr ( MixedPrecision ) params_ptr = scratch->m_potentials_fp32.data();
      else                            params_ptr = scratch->m_potentials.data();

      if( species->size() > std::numeric_limits<LJExp6RFPackedType>::max() )
      {
        fatal_error() << name << ": too many species ("<<species->size()<<")" << std::endl;
      }

      if( ljexp6rf_ell_cache->m_state == nullptr ) ljexp6rf_ell_cache->m_state = std::make_shared<LJExp6RFEllState>();
      LJExp6RFEllState & ell = * ljexp6rf_ell_cache->m_state;

      const ssize_t gl = grid->ghost_layers();
      auto * pec_pack = parallel_execution_context("pack");
      const bool on_gpu = pec_pack->has_gpu_context() && pec_pack->m_cuda_ctx->has_devices();

      // 1. ELL list, only after a neighbor list rebuild (which also refreshes the grid's particle offsets)
      ell.m_nbh.update( *grid, *chunk_neighbors, gl, on_gpu, [this](){ return parallel_execution_context("nbh_build"); }, name );
      const size_t nall = grid->number_of_particles();
      const size_t * offset = grid->cell_particle_offset_data();
      const IJK dims = grid->dimension();
      auto cells = grid->cells();
      using CellsT = decltype(cells);
      ell.m_pos.reserve( nall , on_gpu );
      ell.m_type.reserve( nall , on_gpu );

      // 2. pack positions, charges and types of all particles, ghosts included (every step)
      {
        if( on_gpu ) grid->check_cells_are_gpu_addressable();
        ParallelExecutionSpace<3> all_cells = { {0,0,0} , {dims.i,dims.j,dims.k} };
        if( *per_atom_charge )
          block_parallel_for( all_cells, LJExp6RFEllPackFunctor<CellsT,true >{ cells, offset, species->data(), ell.m_pos.data(), ell.m_type.data(), dims }, pec_pack );
        else
          block_parallel_for( all_cells, LJExp6RFEllPackFunctor<CellsT,false>{ cells, offset, species->data(), ell.m_pos.data(), ell.m_type.data(), dims }, pec_pack );
      }

      // 3. forces (+ energy and virial on thermo steps)
      ParallelExecutionSpace<3> force_cells = { {gl,gl,gl} , {dims.i-gl,dims.j-gl,dims.k-gl} };
      const bool has_xform = ! domain->xform_is_identity();
      auto run = [&]( auto thermo_tag , auto rf_self_tag , auto xform_tag )
      {
        using ForceFunc = LJExp6RFEllForceFunctor< CellsT, ParmsT, decltype(thermo_tag)::value, decltype(rf_self_tag)::value, decltype(xform_tag)::value >;
        block_parallel_for( force_cells,
                            ForceFunc{ cells, offset, ell.m_pos.data(), ell.m_type.data(), ell.m_nbh.nbh(), ell.m_nbh.count(), ell.m_nbh.stride(), dims,
                                       params_ptr, rcut * rcut, has_xform ? LinearXForm{ domain->xform() } : LinearXForm{} },
                            parallel_execution_context("force") );
      };
      auto run_xform = [&]( auto thermo_tag , auto rf_self_tag )
      {
        if( has_xform ) run( thermo_tag , rf_self_tag , std::true_type{} );
        else            run( thermo_tag , rf_self_tag , std::false_type{} );
      };
      if( ! log_energy )         run_xform( std::false_type{} , std::false_type{} );
      else if( *rf_self_pairs )  run_xform( std::true_type{}  , std::true_type{} );
      else                       run_xform( std::true_type{}  , std::false_type{} );
    }

  };

  template<class GridT> using LJExp6RFParticleChargeEllTmpl = LJExp6RFParticleChargeEll<GridT,false>;
  template<class GridT> using LJExp6RFParticleChargeEllFP32Tmpl = LJExp6RFParticleChargeEll<GridT,true>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(ljexp6rf_ell)
  {
    OperatorNodeFactory::instance()->register_factory( "ljexp6rf_pc_ell" , make_grid_variant_operator<LJExp6RFParticleChargeEllTmpl> );
    OperatorNodeFactory::instance()->register_factory( "ljexp6rf_pc_ell_fp32" , make_grid_variant_operator<LJExp6RFParticleChargeEllFP32Tmpl> );
  }

}

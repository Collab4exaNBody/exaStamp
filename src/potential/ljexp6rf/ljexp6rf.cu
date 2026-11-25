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

//  // DO NOT REMOVE THIS LINE
//  // DO NOT REMOVE THIS LINE

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <exanb/compute/compute_cell_particle_pairs.h>
#include <exanb/compute/compute_cell_particles.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <onika/log.h>

#include <exaStamp/potential/ljexp6rf/ljexp6rf.h>

#include <exanb/core/config.h> // for MAX_PARTICLE_NEIGHBORS constant
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exanb/core/concurent_add_contributions.h>

namespace exaStamp
{
  using namespace exanb;

  using onika::memory::DEFAULT_ALIGNMENT;
  
  template<bool _ComputeEnergy, bool _ComputeVirial>
  struct LJExp6RFComputeContext
  {
    using EnergyT = std::conditional_t<_ComputeEnergy,double,onika::FlatTuple<> >;
    using VirialT = std::conditional_t<_ComputeVirial,Mat3d,onika::FlatTuple<> >;
    double charge_a;
    Vec3d f;
    EnergyT ep;
    VirialT virial;
    unsigned int type_a;
  };

  // Reaction Field Compute functor
  // ParmsT = LJExp6RFParms (FP64) or LJExp6RFParmsFP32 (pair terms in FP32, accumulation in FP64)
  template<class ParmsT, class ChargeFieldT, class TypeFieldT , class VirialFieldT, bool _PerAtomCharge=false, bool _UseSymetry=false, bool _ComputeEnergy = false, bool _ComputeVirial = false, bool _ComputeRFSelfPairs = true, bool _CpuAtomics = false>
  struct LJExp6RFForceOp
  {
    static inline constexpr bool MixedPrecision = std::is_same_v<ParmsT,LJExp6RFParmsFP32>;
    static inline constexpr bool PerAtomCharge = _PerAtomCharge;
    static inline constexpr bool ComputeEnergy = _ComputeEnergy;
    static inline constexpr bool ComputeVirial = _ComputeVirial;
    static inline constexpr bool ComputeRFSelfPairs = _ComputeRFSelfPairs;
    static inline constexpr bool UseSymetry = _UseSymetry;
    static inline constexpr bool CpuAtomics = _CpuAtomics; // symmetric mode on CPU : atomic adds instead of particle locks
    
    static_assert( !ComputeVirial || ComputeEnergy );

    // poetential parameters
    const ParmsT * __restrict__ m_params = nullptr;
    const ParticleSpecie * __restrict__ m_species = nullptr;
    exanb::spin_mutex_array * m_particle_locks = nullptr;
    ChargeFieldT m_charge_field;
    TypeFieldT m_type_field;
    VirialFieldT m_virial_field;

    template<class ComputeBufferT, class CellParticlesT>
    ONIKA_HOST_DEVICE_FUNC
    inline void operator () (ComputeBufferT& ctx, CellParticlesT cells, size_t cell_a , size_t p_a, exanb::ComputePairParticleContextStart ) const
    {
      ctx.ext.f = Vec3d{0.,0.,0.};
      ctx.ext.type_a = cells[cell_a][field::type][p_a];
      if constexpr (  PerAtomCharge ) ctx.ext.charge_a = cells[cell_a][m_charge_field][p_a];
      if constexpr ( !PerAtomCharge ) ctx.ext.charge_a = m_species[ ctx.ext.type_a ].m_charge;
      
      if constexpr ( ComputeEnergy )
      {
        ctx.ext.ep = 0.0;
        if constexpr ( ComputeVirial ) ctx.ext.virial = Mat3d{0.,0.,0.,0.,0.,0.,0.,0.,0.};
        if constexpr ( ComputeRFSelfPairs ) {
          const unsigned int pair_id_self = unique_pair_id(ctx.ext.type_a,ctx.ext.type_a);
          double e_self = m_params[pair_id_self].compute_self_energy( ctx.ext.charge_a * ctx.ext.charge_a );
          ctx.ext.ep += 0.5*e_self;
        }
      }
      
    }

    template<class ComputeBufferT, class CellParticlesT>
    ONIKA_HOST_DEVICE_FUNC
    inline void operator () (ComputeBufferT& ctx, CellParticlesT cells, size_t cell_a, size_t p_a, exanb::ComputePairParticleContextStop ) const
    {
      static constexpr bool CPAA = UseSymetry && ( gpu_device_execution() || CpuAtomics );
      static constexpr bool LOCK = UseSymetry && ! gpu_device_execution() && ! CpuAtomics;
      exanb::ComputePairOptionalLocks<LOCK> cp_locks = {};
      if constexpr ( LOCK ) cp_locks.m_locks = m_particle_locks;
      using ParticleLockT = decltype( cp_locks[0][0] );

      if constexpr ( ComputeEnergy && ComputeVirial )
      {
        concurent_add_contributions<ParticleLockT,CPAA,LOCK,double,double,double,double,Mat3d> (
            cp_locks[cell_a][p_a]
          , cells[cell_a][field::fx][p_a], cells[cell_a][field::fy][p_a], cells[cell_a][field::fz][p_a], cells[cell_a][field::ep][p_a], cells[cell_a][m_virial_field][p_a]
          , ctx.ext.f.x, ctx.ext.f.y, ctx.ext.f.z, ctx.ext.ep, ctx.ext.virial );
      }
      if constexpr ( ComputeEnergy && !ComputeVirial )
      {
        concurent_add_contributions<ParticleLockT,CPAA,LOCK,double,double,double,double> (
            cp_locks[cell_a][p_a]
          , cells[cell_a][field::fx][p_a], cells[cell_a][field::fy][p_a], cells[cell_a][field::fz][p_a], cells[cell_a][field::ep][p_a]
          , ctx.ext.f.x, ctx.ext.f.y, ctx.ext.f.z, ctx.ext.ep );
      }
      if constexpr ( !ComputeEnergy && !ComputeVirial )
      {
        concurent_add_contributions<ParticleLockT,CPAA,LOCK,double,double,double> (
            cp_locks[cell_a][p_a]
          , cells[cell_a][field::fx][p_a], cells[cell_a][field::fy][p_a], cells[cell_a][field::fz][p_a]
          , ctx.ext.f.x, ctx.ext.f.y, ctx.ext.f.z );
      }
    }

    template<class ComputeBufferT, class CellParticlesT>
    ONIKA_HOST_DEVICE_FUNC
    inline void operator () (
      ComputeBufferT& ctx, Vec3d dr,double d2,
      CellParticlesT cells,size_t cell_b,size_t p_b, double weight ) const
    {
      static constexpr bool CPAA = UseSymetry && ( gpu_device_execution() || CpuAtomics );
      static constexpr bool LOCK = UseSymetry && ! gpu_device_execution() && ! CpuAtomics;
      exanb::ComputePairOptionalLocks<LOCK> cp_locks = {};
      if constexpr ( LOCK ) cp_locks.m_locks = m_particle_locks;
      using ParticleLockT = decltype( cp_locks[0][0] );

      const unsigned int type_b = cells[cell_b][field::type][p_b];
      const unsigned int pair_id = unique_pair_id(ctx.ext.type_a,type_b);
      double charge_b = 0.0;
      if constexpr (  PerAtomCharge ) charge_b = cells[cell_b][m_charge_field][p_b];
      if constexpr ( !PerAtomCharge ) charge_b = m_species[ type_b ].m_charge;

      double e = 0.0;
      double de = 0.0; // (dE/dr) / r
      if constexpr ( MixedPrecision )
      {
        float de_over_r = 0.0f;
        float e_fp32 = 0.0f;
        m_params[pair_id].compute_force_energy( static_cast<float>(d2), static_cast<float>(ctx.ext.charge_a * charge_b), de_over_r, e_fp32 );
        e = static_cast<double>(e_fp32) * weight;
        de = static_cast<double>(de_over_r) * weight;
      }
      else
      {
        const double r = std::sqrt(d2);
        auto [ de_r , e_r ] = m_params[pair_id].compute_force_energy( r, ctx.ext.charge_a * charge_b );
        e = e_r * weight; de = de_r * weight; // weighting function
        de /= r;
      }
      const Vec3d dr_fe = de * dr;
      ctx.ext.f += dr_fe;
      [[maybe_unused]] Mat3d virial;
      
      if constexpr ( ComputeEnergy )
      {
        ctx.ext.ep += .5 * e;
        if constexpr ( ComputeVirial )
        {
          virial = tensor( dr_fe, dr ) * -0.5;
          ctx.ext.virial += virial;
        }
      }

      if constexpr ( UseSymetry )
      {
        if constexpr ( ComputeEnergy && ComputeVirial )
        {
          concurent_add_contributions<ParticleLockT,CPAA,LOCK,double,double,double,double,Mat3d> (
              cp_locks[cell_b][p_b]
            , cells[cell_b][field::fx][p_b], cells[cell_b][field::fy][p_b], cells[cell_b][field::fz][p_b], cells[cell_b][field::ep][p_b], cells[cell_b][m_virial_field][p_b]
            , -dr_fe.x, -dr_fe.y , -dr_fe.z, .5*e, virial );
        }
        if constexpr ( ComputeEnergy && !ComputeVirial )
        {
          concurent_add_contributions<ParticleLockT,CPAA,LOCK,double,double,double,double> (
              cp_locks[cell_b][p_b]
            , cells[cell_b][field::fx][p_b], cells[cell_b][field::fy][p_b], cells[cell_b][field::fz][p_b], cells[cell_b][field::ep][p_b]
            , -dr_fe.x, -dr_fe.y , -dr_fe.z, .5*e );
        }
        if constexpr ( !ComputeEnergy && !ComputeVirial )
        {
          concurent_add_contributions<ParticleLockT,CPAA,LOCK,double,double,double> (
              cp_locks[cell_b][p_b]
            , cells[cell_b][field::fx][p_b], cells[cell_b][field::fy][p_b], cells[cell_b][field::fz][p_b]
            , -dr_fe.x, -dr_fe.y , -dr_fe.z );
        }
      }

    }
    
  };

}

namespace exanb
{
  template<class ParmsT, class ChargeFieldT, class TypeFieldT , class VirialFieldT, bool _PerAtomCharge, bool _UseSymetry, bool _ComputeEnergy, bool _ComputeVirial, bool _ComputeRFSelfPairs, bool _CpuAtomics>
  struct ComputePairTraits< exaStamp::LJExp6RFForceOp<ParmsT,ChargeFieldT,TypeFieldT,VirialFieldT,_PerAtomCharge,_UseSymetry,_ComputeEnergy,_ComputeVirial,_ComputeRFSelfPairs,_CpuAtomics> >
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool ComputeBufferCompatible      = false;
    static inline constexpr bool BufferLessCompatible         = true;
    static inline constexpr bool HasParticleContextStart      = true;    
    static inline constexpr bool HasParticleContext           = true;
    static inline constexpr bool HasParticleContextStop       = true;
    static inline constexpr bool CudaCompatible               = true;
  };
}


namespace exaStamp
{

  struct LJExp6RFScratch
  {
    onika::memory::CudaMMVector<LJExp6RFParms> m_potentials;
    onika::memory::CudaMMVector<LJExp6RFParmsFP32> m_potentials_fp32;
  };

  template<
    class GridT,
    bool MixedPrecision,
    class = AssertGridHasFields< GridT, field::_ep ,field::_fx ,field::_fy ,field::_fz >
    >
  class LJExp6RFParticleCharge : public OperatorNode
  {
    using ParmsT = std::conditional_t< MixedPrecision , LJExp6RFParmsFP32 , LJExp6RFParms >;
    // ========= I/O slots =======================
    ADD_SLOT( LJExp6RFMultiParms        , parameters          , INPUT , REQUIRED , DocString{"Pair potentials (LJ or Exp6, plus reaction field) for each pair of species"} );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors     , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( CompactGridPairWeights    , compact_nbh_weight  , INPUT , OPTIONAL , DocString{"Per neighbor pair weights, if enabled"} );
    ADD_SLOT( bool                      , enable_pair_weights , INPUT, true , DocString{"Use compact_nbh_weight when available"} );
    ADD_SLOT( bool                      , per_atom_charge     , INPUT, true , DocString{"Use the charge field instead of species charges"} );
    ADD_SLOT( bool                      , use_symmetry        , INPUT, false , DocString{"Compute each pair once (half_symmetric neighbor lists), contributions added to both particles. Needs particle_locks on CPU"} );
    ADD_SLOT( bool                      , cpu_atomics         , INPUT, false , DocString{"With use_symmetry on CPU : atomic adds instead of particle locks (slower with OpenMP atomics : lock-prefixed compare and swap loop per component)"} );
    ADD_SLOT( bool                      , ghost_fold_back     , INPUT, false , DocString{"With use_symmetry : pairs from owned cells only (faster). Ghost contributions must be zeroed before (zero_force_energy_with_correction: { ghost: true }) and added back to their owners after (update_virial_force_energy_from_ghost)"} );
    ADD_SLOT( bool                      , rf_self_pairs       , INPUT, true , DocString{"Add the reaction field self energy of each atom"} );
    ADD_SLOT( bool                      , trigger_thermo_state, INPUT , OPTIONAL , DocString{"If set, energy and virial are only computed when true"} );
    ADD_SLOT( Domain                    , domain              , INPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies           , species             , INPUT , REQUIRED );    

    ADD_SLOT( GridT                     , grid                , INPUT_OUTPUT );
    ADD_SLOT( double                    , rcut_max            , INPUT_OUTPUT , 0.0 , DocString{"Maximum cutoff, updated with the pair potential cutoffs"} );

    ADD_SLOT( GridParticleLocks         , particle_locks      , INPUT_OUTPUT , OPTIONAL , DocString{"particle access locks"} );

    ADD_SLOT( LJExp6RFScratch           , scratch              , PRIVATE );

    // ========= Internal types =======================

    // cell particles array type
    using CellParticles = typename GridT::CellParticles;

  public:
    // Operator execution
    inline std::string documentation() const override final
    {
      std::string doc = R"EOF(
Computes the non-bonding forces of molecular systems : LJ or Exp6 pair potentials plus reaction field, with parameters
for each pair of species (potentials_for_pairs). Intramolecular pairs are removed from the neighbor lists and computed by
intramolecular_pair_force. Energy and virial are only computed on thermodynamic state steps (trigger_thermo_state).
)EOF";
      if constexpr ( MixedPrecision ) doc += "Pair terms in single precision, sums of forces, energies and virial in double precision.\n";
      return doc;
    }

    inline void execute () override final
    {
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );

      double rcut = 0.0; 
      for(const auto& pot : parameters->m_potentials)
      {
        ldbg<<"potentials_for_pairs: "<<pot.m_type_a<<" / "<<pot.m_type_b<<" => " << pot.m_params << std::endl;
        rcut = std::max( rcut , std::max( pot.m_params.m_rcut , pot.m_params.m_rf.rc ) );
      }
      ldbg << "global pair potential rcut = "<< rcut << std::endl;
      *rcut_max = std::max( *rcut_max , rcut );
      
      size_t n_cells = grid->number_of_cells();

      // in this case, nothing to compute.
      // this is usefull case where compute_force is called at the very first to initialize rcut_max
      if( n_cells==0 ) return ;

      bool log_energy = false;
      if( trigger_thermo_state.has_value() )
      {
        log_energy = *trigger_thermo_state ;
	ldbg << "trigger_thermo_state = " << log_energy << std::endl;
      }
      else
      {
        ldbg << "trigger_thermo_state missing " << std::endl;
      }
       
      const bool need_particle_locks = *use_symmetry && ! *cpu_atomics;
      const bool need_virial = log_energy;
      const bool pair_weights = compact_nbh_weight.has_value() && ( *enable_pair_weights );
      const bool need_ghost = *use_symmetry && ! *ghost_fold_back;
      if( *ghost_fold_back && ! *use_symmetry )
      {
        fatal_error() << "ljexp6rf: ghost_fold_back requires use_symmetry" << std::endl;
      }
      const bool compute_rf_self_pairs = *rf_self_pairs;

      if( need_particle_locks && ! particle_locks.has_value() )
      {
        fatal_error() << "missing particle_locks value"<<std::endl;
      }

      ldbg << std::boolalpha
           <<"LJExp6RF: rcut="<< rcut
           <<" , pair_weights="<< pair_weights
           <<" , log_energy="<< log_energy
           <<" , need_virial="<< need_virial
           <<" , use_symmetry="<< *use_symmetry
           <<" , ghost="<< need_ghost
           <<" , ghost_fold_back="<< *ghost_fold_back
           <<" , RF self pairs="<< compute_rf_self_pairs
           <<" , per_atom_charge="<< *per_atom_charge
           <<" , need_locks="<< need_particle_locks << std::endl;

      // rebuild pair potentials array
      const unsigned int n_type_pairs = unique_pair_count( species->size() );
      if( scratch->m_potentials.size() != n_type_pairs )
      {
        ldbg<<"Rebuild pair potential parameters ..."<<std::endl;
        std::map<std::string,size_t> typemap;
        for(size_t i=0;i<species->size();i++) typemap[ species->at(i).name() ] = i;
        scratch->m_potentials.assign( n_type_pairs , LJExp6RFParms{} );
        for(const auto& pot : parameters->m_potentials)
        {
          if( typemap.find(pot.m_type_a)==typemap.end() ) { fatal_error()<<"unknown type "<<pot.m_type_a<<" in potential description"<<std::endl; }
          if( typemap.find(pot.m_type_b)==typemap.end() ) { fatal_error()<<"unknown type "<<pot.m_type_b<<" in potential description"<<std::endl; }
          const unsigned int ta = typemap[pot.m_type_a];
          const unsigned int tb = typemap[pot.m_type_b];
          unsigned int pair_id = unique_pair_id(ta,tb);
          scratch->m_potentials[pair_id] = pot.m_params;
          ldbg<<"found parameters for "<<pot.m_type_a<<" / "<<pot.m_type_b <<std::endl;
        }
        scratch->m_potentials_fp32.assign( scratch->m_potentials.begin() , scratch->m_potentials.end() );
      }
      const ParmsT * params_ptr = nullptr;
      if constexpr ( MixedPrecision ) params_ptr = scratch->m_potentials_fp32.data();
      else                            params_ptr = scratch->m_potentials.data();

      using ChargeFieldT = decltype( grid->field_accessor( field::charge ) );
      using VirialFieldT = decltype( grid->field_accessor( field::virial ) );
      using TypeFieldT   = decltype( grid->field_accessor( field::type   ) );      

      ChargeFieldT charge_field = {};
      TypeFieldT   type_field   = {};
      VirialFieldT virial_field = {};

      if( *per_atom_charge )
      {
        charge_field = grid->field_accessor( field::charge );
      }
      else
      {
        type_field = grid->field_accessor( field::type );
      }      
      if( need_virial )
      {
        virial_field = grid->field_accessor( field::virial );
      }

      spin_mutex_array* locks_ptr = particle_locks.has_value() ? particle_locks->data() : nullptr;
      if( need_particle_locks && ( ! particle_locks.has_value() || particle_locks->size() != n_cells ) && omp_get_max_threads() > 1 )
      {
        fatal_error() << "ljexp6rf: use_symmetry needs particle_locks (resize_particle_locks in parallel_update_particles)" << std::endl;
      }

      auto compute_force_energy = [&](auto use_sym_tag, const auto & cp_weight, const auto & force_op, auto && cpbuf_factory )
      {
        static constexpr bool UseSym = decltype(use_sym_tag)::value;
        exanb::GridChunkNeighborsLightWeightIt<UseSym> nbh_it{ *chunk_neighbors };
        LinearXForm cp_xform { domain->xform() };
        exanb::ComputePairOptionalLocks<false> cp_locks = {}; // locks are taken by the force functor itself
        auto optional = make_compute_pair_optional_args( nbh_it, cp_weight , cp_xform, cp_locks );
        static constexpr std::true_type use_cells_accessor = {};
        compute_cell_particle_pairs2( *grid, rcut, need_ghost, optional, cpbuf_factory, force_op, onika::FlatTuple<>{}, DefaultPositionFields{}, parallel_execution_context(), use_cells_accessor );
      };

      // template<ParmsT, ChargeFieldT, TypeFieldT, VirialFieldT, PerAtomCharge, UseSymetry, ComputeEnergy, ComputeVirial, ComputeRFSelfPairs>
      auto compute_force_energy_opt_weights = [&](auto use_sym_tag, auto atomics_tag, auto && cp_weight)
      {
        static constexpr bool UseSym = decltype(use_sym_tag)::value;
        static constexpr bool Atomics = decltype(atomics_tag)::value;
        if( log_energy )
          {
            using CPBufT = ComputePairBuffer2<false,false, LJExp6RFComputeContext<true,true> >;
            if ( compute_rf_self_pairs )
              {
                using ForceOp = LJExp6RFForceOp<ParmsT,ChargeFieldT,TypeFieldT,VirialFieldT,true,UseSym,true,true,true,Atomics>;
                compute_force_energy( use_sym_tag, cp_weight, ForceOp{params_ptr, species->data(), locks_ptr, charge_field, type_field, virial_field} , make_compute_pair_buffer<CPBufT>() );
              }
            else
              {
                using ForceOp = LJExp6RFForceOp<ParmsT,ChargeFieldT,TypeFieldT,VirialFieldT,true,UseSym,true,true,false,Atomics>;
                compute_force_energy( use_sym_tag, cp_weight, ForceOp{params_ptr, species->data(), locks_ptr, charge_field, type_field, virial_field} , make_compute_pair_buffer<CPBufT>() );
              }
          }
        else
          {
            using ForceOp = LJExp6RFForceOp<ParmsT,ChargeFieldT,TypeFieldT,VirialFieldT,true,UseSym,false,false,true,Atomics>;
            using CPBufT = ComputePairBuffer2<false,false, LJExp6RFComputeContext<false,false> >;
            compute_force_energy( use_sym_tag, cp_weight, ForceOp{params_ptr, species->data(), locks_ptr, charge_field, type_field, virial_field} , make_compute_pair_buffer<CPBufT>() );
          }
      };

      auto run = [&](auto use_sym_tag, auto atomics_tag)
      {
        if( pair_weights ) compute_force_energy_opt_weights( use_sym_tag, atomics_tag, CompactPairWeightIterator{ compact_nbh_weight->m_cell_weights.data() } );
        else               compute_force_energy_opt_weights( use_sym_tag, atomics_tag, ComputePairNullWeightIterator{} );
      };
      if( ! *use_symmetry )   run( std::false_type{} , std::false_type{} );
      else if( *cpu_atomics ) run( std::true_type{}  , std::true_type{} );
      else                    run( std::true_type{}  , std::false_type{} );
    }

  };

  template<class GridT> using LJExp6RFParticleChargeTmpl = LJExp6RFParticleCharge<GridT,false>;
  template<class GridT> using LJExp6RFParticleChargeFP32Tmpl = LJExp6RFParticleCharge<GridT,true>;

  // === register factories ===  
  ONIKA_AUTORUN_INIT(ljexp6rf)
  {  
    OperatorNodeFactory::instance()->register_factory( "ljexp6rf_pc" , make_grid_variant_operator<LJExp6RFParticleChargeTmpl> );
    OperatorNodeFactory::instance()->register_factory( "ljexp6rf_pc_fp32" , make_grid_variant_operator<LJExp6RFParticleChargeFP32Tmpl> );
  }

}



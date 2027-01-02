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

// reaxff_nonbonded: ReaxFF non-bonded terms (without lgvdw, ACKS2 and tabulation):
//   - polarisation self energy  E_pol = 23.02 (chi q + eta/2 q^2)          (owned atoms)
//   - van der Waals (shielded Morse, inner wall) and shielded Coulomb COULOMB_KCAL_ANG q_i q_j / cbrt(r^3 + gamma^-3), both times
//     the 7th order taper Tap(r) on [nonb_low, nonb_cut]
// over the full neighbour list: each owned atom gets the force of all its pairs and half their energy, so no force
// goes to the ghosts. Charges from field::charge (QEq, or fixed). Kernels in kcal/mol and angstrom.

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <exaStamp/unit_system.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>
#include <onika/memory/allocator.h>

#include <exaStamp/reactive/reaxff_params.h>
#include <exaStamp/reactive/reactive_launch.h>
#include <exaStamp/reactive/reactive_math.h>
#include <exaStamp/reactive/reactive_bond_list.h>

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <type_traits>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  namespace reaxff
  {
    // energy terms reduced for printing (kcal/mol)
    enum NonbondedTerm { E_VDWL = 0, E_COUL = 1, E_POL = 2, N_NONBONDED_TERMS = 3 };

    // one thread per atom (owned atoms only work)
    template<class CellsT, bool HasVirial>
    struct NonbondedAtomFunctor
    {
      CellsT* cells = nullptr;
      const size_t* poff = nullptr;
      const uint32_t* cell_of = nullptr;
      GridChunkNeighborsData nbh = nullptr;
      unsigned int cs = 1;
      IJK dims;
      ssize_t gl = 0;
      const int* sp_type = nullptr;
      int nspecies = 0;
      Mat3d xform;
      bool identity = true;
      const ReaxFFParamsRO* P = nullptr;
      double conv = 1.0;                // kcal/mol -> exaStamp energy
      double* eterms = nullptr;         // [N_NONBONDED_TERMS] or nullptr

      ONIKA_HOST_DEVICE_FUNC inline int pot_type(int s) const { return ( s >= 0 && s < nspecies ) ? sp_type[s] : -1; }

      // ELL mode (enbh != nullptr): pair candidates enbh[n*estride+i] (flat indices, chunk stream order), neighbour
      // positions and types from pos4 [x,y,z,type], charges from qf (reactive::BondPackAtomFunctor + charge copy)
      const double* pos4 = nullptr;
      const double* qf = nullptr;
      const uint32_t* enbh = nullptr;
      const uint32_t* ecount = nullptr;
      size_t estride = 0;
      const double* powgi = nullptr;    // [nt*nt] pow(1/gamma_w, p_vdW1) per type pair (NonbondedPowgiFunctor), or nullptr

      // one pair i-j (d = r_j - r_i, real frame): force, energy and virial of i (half the pair energy)
      ONIKA_HOST_DEVICE_FUNC inline void pair( int itype, double qi, int jtype, double qj, const Vec3d& d, double cut_nbsq,
                                               double& fx, double& fy, double& fz, double& en, Mat3d& vir,
                                               double& sum_vdwl, double& sum_coul ) const
      {
        const ReaxFFParamsRO& p = *P;
        const double* tap = p.Tap;
        const double* general_prm = p.general_prm;
        const int vdwflag = p.vdw_type;
        const double rsq = norm2( d );
        if( rsq > cut_nbsq ) return;
        const double rij = sqrt( rsq );

        double Tap = tap[7] * rij + tap[6];
        Tap = Tap * rij + tap[5];
        Tap = Tap * rij + tap[4];
        Tap = Tap * rij + tap[3];
        Tap = Tap * rij + tap[2];
        Tap = Tap * rij + tap[1];
        Tap = Tap * rij + tap[0];

        double dTap = 7*tap[7] * rij + 6*tap[6];
        dTap = dTap * rij + 5*tap[5];
        dTap = dTap * rij + 4*tap[4];
        dTap = dTap * rij + 3*tap[3];
        dTap = dTap * rij + 2*tap[2];
        dTap += tap[1]/rij;

        const TwoBody& tb = p.tb( itype, jtype );
        const double gamma_w = tb.gamma_w;
        const double alpha = tb.alpha;
        const double r_vdw = tb.r_vdW;
        const double epsilon = tb.D;
        double evdwl, fvdwl;

        if( vdwflag == 1 || vdwflag == 3 )
        {
          const double tmp_var = reactive::pow_pos( rij, general_prm[28] - 2.0 );
          const double powr_vdw = tmp_var * rij * rij;
          const double powgi_vdw = ( powgi != nullptr ) ? powgi[ itype * p.nt + jtype ] : pow( 1.0 / gamma_w, general_prm[28] );
          double dfn13 = reactive::pow_pos( powr_vdw + powgi_vdw, 1.0 / general_prm[28] - 1.0 );
          const double fn13 = dfn13 * ( powr_vdw + powgi_vdw );
          dfn13 = dfn13 * tmp_var;
          const double exp2 = exp( 0.5 * alpha * ( 1.0 - fn13 / r_vdw ) );
          const double exp1 = exp2 * exp2;
          const double etmp = epsilon * ( exp1 - 2.0 * exp2 );
          evdwl = Tap * etmp;
          fvdwl = dTap * etmp - Tap * epsilon * ( alpha / r_vdw ) * ( exp1 - exp2 ) * dfn13;
        }
        else
        {
          const double exp2 = exp( 0.5 * alpha * ( 1.0 - rij / r_vdw ) );
          const double exp1 = exp2 * exp2;
          const double etmp = epsilon * ( exp1 - 2.0 * exp2 );
          evdwl = Tap * etmp;
          fvdwl = dTap * etmp - Tap * epsilon * ( alpha / r_vdw ) * ( exp1 - exp2 ) * rij;
        }
        if( vdwflag == 2 || vdwflag == 3 )
        {
          const double e_core = tb.ecore * exp( tb.acore * ( 1.0 - ( rij / tb.rcore ) ) );
          const double de_core = -( tb.acore / tb.rcore ) * e_core;
          evdwl += Tap * e_core;
          fvdwl += dTap * e_core + Tap * de_core / rij;
        }

        const double shld = tb.gamma;
        const double denom1 = rij * rij * rij + shld;
        const double rdenom3 = reactive::inv_cbrt( denom1 );
        const double cqq = COULOMB_KCAL_ANG * qi * qj * rdenom3;
        const double ecoul = cqq * Tap;
        const double fcoul = cqq * ( dTap - Tap * rij * ( rdenom3 * rdenom3 * rdenom3 ) );

        const double ftotal = fvdwl + fcoul;
        const Vec3d fe = d * ftotal;
        fx += fe.x; fy += fe.y; fz += fe.z;
        en += 0.5 * ( evdwl + ecoul );
        sum_vdwl += 0.5 * evdwl;
        sum_coul += 0.5 * ecoul;
        if constexpr ( HasVirial ) vir += tensor( fe, d ) * -0.5;
      }

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        const size_t c = cell_of[i];
        const IJK loc_a = grid_index_to_ijk( dims, c );
        if( loc_a.i < gl || loc_a.j < gl || loc_a.k < gl || loc_a.i >= dims.i - gl || loc_a.j >= dims.j - gl || loc_a.k >= dims.k - gl ) return;
        const unsigned int np = cells[c].size();
        if( np == 0 || ( enbh == nullptr && nbh[c] == nullptr ) ) return;   // nbh is not set in ELL mode

        const ReaxFFParamsRO& p = *P;
        const double cut_nbsq = p.nonb_cut * p.nonb_cut;

        const auto* __restrict__ ty = cells[c][field::type];
        const auto* __restrict__ rx = cells[c][field::rx];
        const auto* __restrict__ ry = cells[c][field::ry];
        const auto* __restrict__ rz = cells[c][field::rz];
        const auto* __restrict__ qa = cells[c][field::charge];
        double sum_vdwl = 0.0, sum_coul = 0.0, sum_pol = 0.0;

        const unsigned int p_a = static_cast<unsigned int>( i - poff[c] );
        {
          const int itype = pot_type( ty[p_a] );
          const double qi = qa[p_a];
          double fx = 0.0, fy = 0.0, fz = 0.0, en = 0.0;
          Mat3d vir = {};

          if( itype >= 0 )
          {
            const double chi = p.atom_prm[itype].chi;
            const double eta = p.atom_prm[itype].eta;
            const double epol = EV_TO_KCALMOL * ( chi * qi + ( 0.5 * eta ) * qi * qi );
            en += epol;
            sum_pol += epol;
          }

          if( enbh != nullptr )
          {
            if( itype >= 0 )
            {
              const double xa = rx[p_a], ya = ry[p_a], za = rz[p_a];
              const unsigned int nn = ecount[i];
              for(unsigned int n=0;n<nn;n++)
              {
                const uint32_t jf = enbh[ size_t(n) * estride + i ];
                if( jf == uint32_t(i) ) continue;
                const double* pb = pos4 + 4*size_t(jf);
                const int jtype = int( pb[3] );
                if( jtype < 0 ) continue;
                Vec3d d = { pb[0] - xa, pb[1] - ya, pb[2] - za };
                if( !identity ) d = xform * d;
                pair( itype, qi, jtype, qf[jf], d, cut_nbsq, fx, fy, fz, en, vir, sum_vdwl, sum_coul );
              }
            }
          }
          else
          {
            const uint16_t* __restrict__ stream = reactive::particle_stream( nbh[c], np, p_a );
            const unsigned int cell_groups = *(stream++);
            for(unsigned int cg=0;cg<cell_groups;cg++)
            {
              const uint16_t cell_b_enc = *(stream++);
              const IJK loc_b = loc_a + decode_cell_index( cell_b_enc );
              const size_t cb = grid_ijk_to_index( dims , loc_b );
              const unsigned int nb = cells[cb].size();
              const auto* __restrict__ tyb = cells[cb][field::type];
              const auto* __restrict__ rxb = cells[cb][field::rx];
              const auto* __restrict__ ryb = cells[cb][field::ry];
              const auto* __restrict__ rzb = cells[cb][field::rz];
              const auto* __restrict__ qb = cells[cb][field::charge];
              const unsigned int nchunks = *(stream++);
              for(unsigned int chunk=0;chunk<nchunks;chunk++)
              {
                const unsigned int chunk_start = static_cast<unsigned int>( *(stream++) ) * cs;
                if( itype < 0 ) continue;
                for(unsigned int k=0;k<cs;k++)
                {
                  const unsigned int pb = chunk_start + k;
                  if( pb >= nb || ( cb == c && pb == p_a ) ) continue;
                  const int jtype = pot_type( tyb[pb] );
                  if( jtype < 0 ) continue;
                  Vec3d d = { rxb[pb] - rx[p_a], ryb[pb] - ry[p_a], rzb[pb] - rz[p_a] };
                  if( !identity ) d = xform * d;
                  pair( itype, qi, jtype, qb[pb], d, cut_nbsq, fx, fy, fz, en, vir, sum_vdwl, sum_coul );
                }
              }
            }
          }

          cells[c][field::fx][p_a] += fx * conv;
          cells[c][field::fy][p_a] += fy * conv;
          cells[c][field::fz][p_a] += fz * conv;
          cells[c][field::ep][p_a] += en * conv;
          if constexpr ( HasVirial ) cells[c][field::virial][p_a] += vir * conv;
        }

        if( eterms != nullptr )
        {
          if( sum_vdwl != 0.0 ) ONIKA_CU_ATOMIC_ADD( eterms[E_VDWL] , sum_vdwl );
          if( sum_coul != 0.0 ) ONIKA_CU_ATOMIC_ADD( eterms[E_COUL] , sum_coul );
          if( sum_pol != 0.0 ) ONIKA_CU_ATOMIC_ADD( eterms[E_POL] , sum_pol );
        }
      }
    };

    // pow(1/gamma_w, p_vdW1) of each type pair: the same expression as in pair(), evaluated where the pairs are (device
    // with a GPU), so the same values
    struct NonbondedPowgiFunctor
    {
      const ReaxFFParamsRO* P = nullptr; double* out = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t k ) const
      {
        const int nt = P->nt;
        out[k] = pow( 1.0 / P->tb( int(k) / nt , int(k) % nt ).gamma_w, P->general_prm[28] );
      }
    };

    // flat charges (ELL mode)
    template<class CellsT>
    struct NonbondedChargeFunctor
    {
      CellsT* cells = nullptr; const size_t* poff = nullptr; const uint32_t* cell_of = nullptr; double* qf = nullptr;
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        const size_t c = cell_of[i];
        qf[i] = cells[c][field::charge][ i - poff[c] ];
      }
    };
  }

  template<class GridT, class = AssertGridHasFields< GridT, field::_type, field::_charge, field::_ep, field::_fx, field::_fy, field::_fz > >
  class ReaxFFNonbonded : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi             , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT , REQUIRED );
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{} , DocString{"neighbor list"} );
    ADD_SLOT( reaxff::ReaxFFContext     , reaxff          , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( bool                      , print_energies  , INPUT , false , DocString{"print the energy terms (kcal/mol)"} );
    ADD_SLOT( onika::memory::CudaMMVector<int> , reaxff_nb_sp_type , PRIVATE );
    ADD_SLOT( onika::memory::CudaMMVector<double> , reaxff_nb_eterms , PRIVATE );
    ADD_SLOT( onika::memory::CudaMMVector<uint32_t> , reaxff_nb_cell_of , PRIVATE );
    ADD_SLOT( onika::memory::CudaMMVector<double> , reaxff_nb_pos4 , PRIVATE );
    ADD_SLOT( onika::memory::CudaMMVector<double> , reaxff_nb_charge , PRIVATE );
    ADD_SLOT( onika::memory::CudaMMVector<int> , reaxff_nb_type , PRIVATE );
    ADD_SLOT( onika::memory::CudaMMVector<double> , reaxff_nb_powgi , PRIVATE );
    ADD_SLOT( bool                      , use_ell         , INPUT , true , DocString{"pair candidates from the shared ELL list (decoded once per neighbor list build) instead of the chunk streams at every call; needs chunk size 1, else the streams are used"} );
    ADD_SLOT( uint64_t                  , chunk_neighbors_build_id , INPUT , OPTIONAL , DocString{"from chunk_neighbors_build_counter; if absent the ELL list is decoded at every call"} );
    ADD_SLOT( bool                      , chunk_neighbors_on_gpu   , INPUT , OPTIONAL , DocString{"from chunk_neighbors_gpu: streams already on the GPU"} );
    ADD_SLOT( EllNeighborsCache         , ell_neighbors   , INPUT_OUTPUT , EllNeighborsCache{} , DocString{"ELL neighbor list, shared by all ELL kernels of the graph"} );

    ADD_SLOT( bool                      , trigger_thermo_state , INPUT , OPTIONAL , DocString{"the per-atom virial is computed only when true (thermo, dump, restart, ... due at this step); always computed if absent"} );

    static constexpr bool has_virial = GridHasField<GridT, field::_virial>::value;

  public:
    inline void execute() override final
    {
      if( grid->number_of_cells() == 0 ) return;
      if( trigger_thermo_state.has_value() ? *trigger_thermo_state : true ) compute( std::bool_constant<has_virial>{} );
      else compute( std::false_type{} );
    }

    template<class WithVirialT>
    inline void compute( WithVirialT )
    {
      reaxff::ReaxFFContext& ctx = *reaxff;
      if( ! ctx.initialized ) fatal_error() << "reaxff_nonbonded: reaxff_init has not been run" << std::endl;
      const reactive::OnikaLauncher<ReaxFFNonbonded> pec{ this };

      auto& spt = *reaxff_nb_sp_type;
      if( spt.size() != ctx.species_type.size() || ! std::equal( ctx.species_type.begin(), ctx.species_type.end(), spt.begin() ) )
        spt.assign( ctx.species_type.begin(), ctx.species_type.end() );
      auto& et = *reaxff_nb_eterms;
      et.assign( reaxff::N_NONBONDED_TERMS, 0.0 );

      reactive::build_atom_cell_map( *grid, *reaxff_nb_cell_of, pec );
      reaxff::NonbondedAtomFunctor<typename GridT::CellParticles, WithVirialT::value> f;
      f.poff = grid->cell_particle_offset_data();
      f.cell_of = reaxff_nb_cell_of->data();
      f.cs = chunk_neighbors->m_chunk_size;
      f.dims = grid->dimension();
      f.gl = grid->ghost_layers();
      f.sp_type = spt.data();
      f.nspecies = int( spt.size() );
      f.xform = domain->xform();
      f.identity = domain->xform_is_identity();
      f.P = ctx.ro();
      {
        const size_t nt2 = size_t( f.P->nt ) * size_t( f.P->nt );
        if( reaxff_nb_powgi->size() != nt2 ) reaxff_nb_powgi->assign( nt2, 0.0 );
        if( nt2 > 0 ) { pec.flat( nt2 , reaxff::NonbondedPowgiFunctor{ f.P, reaxff_nb_powgi->data() } , "reaxff_nb_powgi" ); f.powgi = reaxff_nb_powgi->data(); }
      }
      f.conv = EXASTAMP_CONST_QUANTITY( 1.0 * kcal / mol );
      f.eterms = *print_energies ? et.data() : nullptr;
      const size_t n = grid->number_of_particles();
      const bool ell_mode = *use_ell && chunk_neighbors->m_chunk_size == 1;
      ldbg << pathname() << ": pair candidates from " << ( ell_mode ? "the ELL list" : "the chunk streams" ) << std::endl;
      if( ! ell_mode ) f.nbh = chunk_neighbors->data();
      if( ell_mode )
      {
        // same ELL list as qeq_reaxff and reaxff_bonded (every cell, gl = 0): decoded once per neighbor list build
        EllNeighbors& ell = ell_neighbors->state();
        ell.update( *grid, *chunk_neighbors, chunk_neighbors_build_id.has_value() ? chunk_neighbors_build_id.get_pointer() : nullptr,
                    chunk_neighbors_on_gpu.has_value() && *chunk_neighbors_on_gpu, 0, pec.gpu(),
                    [this](){ return parallel_execution_context("reaxff_nb_ell"); }, "reaxff_nonbonded" );
        if( ell.stride() != n ) fatal_error() << "reaxff_nonbonded: ELL list of " << ell.stride() << " atoms for " << n << std::endl;
        const size_t na = std::max( n , size_t(1) );
        if( reaxff_nb_pos4->size() < 4*na ) reaxff_nb_pos4->resize( 4*na );
        if( reaxff_nb_charge->size() < na ) reaxff_nb_charge->resize( na );
        if( reaxff_nb_type->size() < na ) reaxff_nb_type->resize( na );
        pec.flat( n , reactive::BondPackAtomFunctor<typename GridT::CellParticles>{ grid->kernel_cells( pec.gpu(), false ), grid->cell_particle_offset_data(), reaxff_nb_cell_of->data(),
                                                                                    spt.data(), int( spt.size() ), reaxff_nb_pos4->data(), reaxff_nb_type->data() } , "reaxff_nb_pack" );
        pec.flat( n , reaxff::NonbondedChargeFunctor<typename GridT::CellParticles>{ grid->kernel_cells( pec.gpu(), false ), grid->cell_particle_offset_data(), reaxff_nb_cell_of->data(), reaxff_nb_charge->data() } , "reaxff_nb_pack" );
        f.pos4 = reaxff_nb_pos4->data(); f.qf = reaxff_nb_charge->data();
        f.enbh = ell.nbh(); f.ecount = ell.count(); f.estride = ell.stride();
      }
      // device addresses of the particle arrays when the kernel runs on the device (onika device mirror); taken last:
      // a host access to the cells after this point would leave the kernel with a stale device side
      f.cells = grid->kernel_cells( pec.gpu() );
      pec.flat( n , f , "reaxff_nonbonded" );

      if( *print_energies )
      {
        double loc[reaxff::N_NONBONDED_TERMS], glob[reaxff::N_NONBONDED_TERMS];
        for(int k=0;k<reaxff::N_NONBONDED_TERMS;k++) loc[k] = et[k];
        MPI_Allreduce( loc, glob, reaxff::N_NONBONDED_TERMS, MPI_DOUBLE, MPI_SUM, *mpi );
        lout << std::setprecision(12) << "ReaxFF nonbonded (kcal/mol): evdwl=" << glob[reaxff::E_VDWL] << " ecoul=" << glob[reaxff::E_COUL]
             << " epol=" << glob[reaxff::E_POL] << " ecoul+epol=" << glob[reaxff::E_COUL] + glob[reaxff::E_POL] << std::endl;
      }
    }
  };

  template<class GridT> using ReaxFFNonbondedTmpl = ReaxFFNonbonded<GridT>;

  ONIKA_AUTORUN_INIT(reaxff_nonbonded)
  {
    OperatorNodeFactory::instance()->register_factory( "reaxff_nonbonded", make_grid_variant_operator<ReaxFFNonbondedTmpl> );
  }
}

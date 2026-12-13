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
#include <exaStamp/reactive/reactive_bond_list.h>

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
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

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t i ) const
      {
        const size_t c = cell_of[i];
        const IJK loc_a = grid_index_to_ijk( dims, c );
        if( loc_a.i < gl || loc_a.j < gl || loc_a.k < gl || loc_a.i >= dims.i - gl || loc_a.j >= dims.j - gl || loc_a.k >= dims.k - gl ) return;
        const unsigned int np = cells[c].size();
        if( np == 0 || nbh[c] == nullptr ) return;

        const ReaxFFParamsRO& p = *P;
        const double cut_nbsq = p.nonb_cut * p.nonb_cut;
        const double* tap = p.Tap;
        const double* general_prm = p.general_prm;
        const int vdwflag = p.vdw_type;

        const auto* __restrict__ ty = cells[c][field::type];
        const auto* __restrict__ rx = cells[c][field::rx];
        const auto* __restrict__ ry = cells[c][field::ry];
        const auto* __restrict__ rz = cells[c][field::rz];
        const auto* __restrict__ qa = cells[c][field::charge];
        double sum_vdwl = 0.0, sum_coul = 0.0, sum_pol = 0.0;

        const unsigned int p_a = static_cast<unsigned int>( i - poff[c] );
        const uint16_t* __restrict__ stream = reactive::particle_stream( nbh[c], np, p_a );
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
                const double rsq = norm2( d );
                if( rsq > cut_nbsq ) continue;
                const double rij = sqrt( rsq );
                const double qj = qb[pb];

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
                  const double tmp_var = pow( rij, general_prm[28] - 2.0 );
                  const double powr_vdw = tmp_var * rij * rij;
                  const double powgi_vdw = pow( 1.0 / gamma_w, general_prm[28] );
                  double dfn13 = pow( powr_vdw + powgi_vdw, 1.0 / general_prm[28] - 1.0 );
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
                const double denom3 = cbrt( denom1 );
                const double ecoul = COULOMB_KCAL_ANG * qi * qj * Tap / denom3;
                const double fcoul = COULOMB_KCAL_ANG * qi * qj * ( dTap - Tap * rij / denom1 ) / denom3;

                const double ftotal = fvdwl + fcoul;
                const Vec3d fe = d * ftotal;
                fx += fe.x; fy += fe.y; fz += fe.z;
                en += 0.5 * ( evdwl + ecoul );
                sum_vdwl += 0.5 * evdwl;
                sum_coul += 0.5 * ecoul;
                if constexpr ( HasVirial ) vir += tensor( fe, d ) * -0.5;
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

    static constexpr bool has_virial = GridHasField<GridT, field::_virial>::value;

  public:
    inline void execute() override final
    {
      if( grid->number_of_cells() == 0 ) return;
      reaxff::ReaxFFContext& ctx = *reaxff;
      if( ! ctx.initialized ) fatal_error() << "reaxff_nonbonded: reaxff_init has not been run" << std::endl;
      const reactive::OnikaLauncher<ReaxFFNonbonded> pec{ this };

      auto& spt = *reaxff_nb_sp_type;
      if( spt.size() != ctx.species_type.size() || ! std::equal( ctx.species_type.begin(), ctx.species_type.end(), spt.begin() ) )
        spt.assign( ctx.species_type.begin(), ctx.species_type.end() );
      auto& et = *reaxff_nb_eterms;
      et.assign( reaxff::N_NONBONDED_TERMS, 0.0 );

      reactive::build_atom_cell_map( *grid, *reaxff_nb_cell_of, pec );
      reaxff::NonbondedAtomFunctor<typename GridT::CellParticles, has_virial> f;
      f.cells = grid->cells();
      f.poff = grid->cell_particle_offset_data();
      f.cell_of = reaxff_nb_cell_of->data();
      f.nbh = chunk_neighbors->data();
      f.cs = chunk_neighbors->m_chunk_size;
      f.dims = grid->dimension();
      f.gl = grid->ghost_layers();
      f.sp_type = spt.data();
      f.nspecies = int( spt.size() );
      f.xform = domain->xform();
      f.identity = domain->xform_is_identity();
      f.P = ctx.ro();
      f.conv = EXASTAMP_CONST_QUANTITY( 1.0 * kcal / mol );
      f.eterms = *print_energies ? et.data() : nullptr;
      pec.flat( grid->number_of_particles() , f , "reaxff_nonbonded" );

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

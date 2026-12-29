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

// reaxff_bonds_dump: bond orders of the last reaxff_bonded evaluation, in the usual ReaxFF bonds file format:
//   # Timestep N / # Number of particles / # Max number of bonds per atom M with coarse bond order cutoff 0.300 /
//   # Particle connection table and bond orders / # id type nb id_1...id_nb mol bo_1...bo_nb abo nlp q
//    id type nb id_1 .. id_nb mol bo_1 .. bo_nb abo nlp q        (bo, abo, nlp, q: %14.3f)
// BO = corrected total bond order of the bonds above bo_cut, abo = total bond order of the atom, nlp = number of lone
// pairs, q = charge, type = species index + 1, id = particle id + id_offset, mol = 0. Atoms sorted by id; every rank
// packs its owned atoms on the device, rank 0 gathers and writes.

#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exaStamp/particle_species/particle_specie.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>

#include <exaStamp/reactive/reactive_launch.h>
#include <exaStamp/reactive/reaxff_bonded_kernels.h>

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <set>
#include <string>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  namespace reaxff
  {
    // record per flat atom: [ owned, id, type, nb, abo, nlp, q, ids[maxb], bos[maxb] ]
    static constexpr int kDumpHeader = 7;
    // files already opened by this process (the operator has one instance per place in the simulation graph)
    static inline std::set<std::string>& bonds_dump_opened_files() { static std::set<std::string> s; return s; }

    template<class CellsT, bool HasCharge>
    struct BondsDumpPackFunctor
    {
      CellsT* cells = nullptr; const size_t* poff = nullptr; const uint32_t* cell_of = nullptr;
      const char* local = nullptr; const int64_t* tag = nullptr; const int* type = nullptr;
      const int64_t* bo_first = nullptr; const int* bo_list = nullptr; const double* BO = nullptr;
      const double* total_bo = nullptr; const double* Delta_lp = nullptr; const ReaxFFParamsRO* P = nullptr;
      double bo_cut = 0.3; int maxb = 24; int64_t id_offset = 1;
      double* rec = nullptr; int* overflow = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        double* r = rec + ii * size_t( kDumpHeader + 2 * maxb );
        r[0] = local[i] ? 1.0 : 0.0;
        if( !local[i] ) return;
        const size_t c = cell_of[i];
        const size_t p = ii - poff[c];
        const int t = type[i];
        r[1] = double( tag[i] + id_offset );
        r[2] = double( cells[c][field::type][p] + 1 );
        r[4] = ( t >= 0 ) ? total_bo[i] : 0.0;
        r[5] = ( t >= 0 ) ? P->atom_prm[t].nlp_opt - Delta_lp[i] : 0.0;     // number of lone pairs
        if constexpr ( HasCharge ) r[6] = cells[c][field::charge][p]; else r[6] = 0.0;
        int nb = 0;
        for(int64_t q=bo_first[i];q<bo_first[i+1];q++)
        {
          if( !( BO[q] > bo_cut ) ) continue;
          if( nb < maxb ) { r[kDumpHeader + nb] = double( tag[ bo_list[q] ] + id_offset ); r[kDumpHeader + maxb + nb] = BO[q]; }
          ++ nb;
        }
        if( nb > maxb ) { ONIKA_CU_ATOMIC_ADD( *overflow , 1 ); nb = maxb; }
        r[3] = double( nb );
      }
    };
  }

  template<class GridT, class = AssertGridHasFields< GridT, field::_type, field::_id > >
  class ReaxFFBondsDump : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi           , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid          , INPUT , REQUIRED );
    ADD_SLOT( reaxff::ReaxFFContext     , reaxff        , INPUT_OUTPUT , REQUIRED );
    ADD_SLOT( reaxff::ReaxFFWork        , reaxff_work   , INPUT , REQUIRED , DocString{"bond orders of the last reaxff_bonded evaluation"} );
    ADD_SLOT( long                      , timestep      , INPUT , 0 );
    ADD_SLOT( std::string               , filename      , INPUT , std::string("bonds.reaxc") , DocString{"output file; a '%' format (e.g. bonds_%010d.reaxc) writes one file per time step"} );
    ADD_SLOT( double                    , bo_cut        , INPUT , 0.3 , DocString{"bonds written if BO > bo_cut"} );
    ADD_SLOT( long                      , id_offset     , INPUT , 1 , DocString{"added to the particle ids (ids from 1 in the file by default)"} );
    ADD_SLOT( long                      , max_bonds     , INPUT , 24 , DocString{"maximum bonds written per atom"} );
    ADD_SLOT( bool                      , append        , INPUT , false , DocString{"append to an existing file at the first call"} );
    ADD_SLOT( onika::memory::CudaMMVector<double> , bonds_dump_rec , PRIVATE );
    ADD_SLOT( reactive::DeviceArray<int>          , bonds_dump_ovf , PRIVATE );

    static constexpr bool has_charge = GridHasField<GridT, field::_charge>::value;

  public:
    // writes a file
    inline bool is_sink() const override final { return true; }

    inline void execute() override final
    {
      int rank = 0, nprocs = 1;
      MPI_Comm_rank( *mpi, &rank ); MPI_Comm_size( *mpi, &nprocs );
      const reaxff::ReaxFFWork& wk = *reaxff_work;
      const reactive::OnikaLauncher<ReaxFFBondsDump> pec{ this };
      const size_t n = grid->number_of_particles();
      if( wk.timestep != *timestep || wk.n_atoms != n || wk.bonds.n_nodes_ != n )
        fatal_error() << "reaxff_bonds_dump: no reaxff_bonded evaluation for time step " << *timestep << " (last: " << wk.timestep
                      << "); run it after the force computation of the step" << std::endl;
      const int maxb = int( *max_bonds );
      const size_t R = size_t( reaxff::kDumpHeader + 2 * maxb );

      // pack the owned atoms
      auto& rec = *bonds_dump_rec;
      if( rec.size() < std::max( n , size_t(1) ) * R ) rec.resize( std::max( n , size_t(1) ) * R );
      auto& ovf = *bonds_dump_ovf;
      ovf.resize( 1, pec.gpu() ); ovf.host()[0] = 0; ovf.to_device( 1 );
      reaxff::BondsDumpPackFunctor<typename GridT::CellParticles, has_charge> f;
      f.cells = grid->kernel_cells( pec.gpu(), false ); f.poff = grid->cell_particle_offset_data(); f.cell_of = wk.bonds.cell_of.data();
      f.local = wk.local.data(); f.tag = wk.tag.data(); f.type = wk.bonds.type.data();
      f.bo_first = wk.bonds.offset.data(); f.bo_list = wk.bonds.j.data(); f.BO = wk.BO.data();
      f.total_bo = wk.total_bo.data(); f.Delta_lp = wk.Delta_lp.data(); f.P = reaxff->ro();
      f.bo_cut = *bo_cut; f.maxb = maxb; f.id_offset = *id_offset; f.rec = rec.data(); f.overflow = ovf.data();
      pec.flat( n , f , "reaxff_bonds_dump_pack" );
      ovf.to_host( 1 );
      int ovf_all = 0;
      MPI_Allreduce( ovf.host(), &ovf_all, 1, MPI_INT, MPI_SUM, *mpi );
      if( ovf_all > 0 ) lout << "reaxff_bonds_dump: " << ovf_all << " atoms with more than " << maxb << " bonds, truncated (increase max_bonds)" << std::endl;

      // compact the owned records, gather on rank 0
      std::vector<double> mine;
      for(size_t i=0;i<n;i++)
      {
        const double* r = rec.data() + i * R;
        if( r[0] == 0.0 ) continue;
        mine.insert( mine.end(), r, r + R );
      }
      int cnt = int( mine.size() );
      std::vector<int> counts( nprocs, 0 ), displs( nprocs, 0 );
      MPI_Gather( &cnt, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, *mpi );
      std::vector<double> all;
      if( rank == 0 )
      {
        for(int p=1;p<nprocs;p++) displs[p] = displs[p-1] + counts[p-1];
        all.resize( size_t( displs[nprocs-1] ) + size_t( counts[nprocs-1] ) );
      }
      MPI_Gatherv( mine.data(), cnt, MPI_DOUBLE, all.data(), counts.data(), displs.data(), MPI_DOUBLE, 0, *mpi );
      if( rank != 0 ) return;

      const size_t natoms = all.size() / R;
      std::vector<size_t> order( natoms );
      std::iota( order.begin(), order.end(), size_t(0) );
      std::sort( order.begin(), order.end(), [&](size_t a, size_t b){ return all[a*R+1] < all[b*R+1]; } );
      int maxnum = 0;
      for(size_t a=0;a<natoms;a++) maxnum = std::max( maxnum, int( all[a*R+3] ) );

      // file: one per step if the name is a format
      std::string fname = *filename;
      const bool multifile = fname.find('%') != std::string::npos;
      if( multifile ) { char buf[1024]; std::snprintf( buf, sizeof(buf), fname.c_str(), *timestep ); fname = buf; }
      const bool first = reaxff::bonds_dump_opened_files().insert( fname ).second;
      FILE* fp = std::fopen( fname.c_str(), ( multifile || ( first && ! *append ) ) ? "w" : "a" );
      if( fp == nullptr ) fatal_error() << "reaxff_bonds_dump: cannot open " << fname << std::endl;
      std::fprintf( fp, "# Timestep %ld\n#\n", *timestep );
      std::fprintf( fp, "# Number of particles %zu\n#\n", natoms );
      std::fprintf( fp, "# Max number of bonds per atom %d with coarse bond order cutoff %5.3f\n", maxnum, *bo_cut );
      std::fprintf( fp, "# Particle connection table and bond orders\n# id type nb id_1...id_nb mol bo_1...bo_nb abo nlp q\n" );
      for(size_t a : order)
      {
        const double* r = all.data() + a * R;
        const int nb = int( r[3] );
        std::fprintf( fp, " %lld %d %d", static_cast<long long>( r[1] ), int( r[2] ), nb );
        for(int k=0;k<nb;k++) std::fprintf( fp, " %lld", static_cast<long long>( r[reaxff::kDumpHeader + k] ) );
        std::fprintf( fp, " 0" );
        for(int k=0;k<nb;k++) std::fprintf( fp, "%14.3f", r[reaxff::kDumpHeader + maxb + k] );
        std::fprintf( fp, "%14.3f%14.3f%14.3f\n", r[4], r[5], r[6] );
      }
      std::fputs( "# \n", fp );
      std::fclose( fp );
    }
  };

  template<class GridT> using ReaxFFBondsDumpTmpl = ReaxFFBondsDump<GridT>;

  ONIKA_AUTORUN_INIT(reaxff_bonds_dump)
  {
    OperatorNodeFactory::instance()->register_factory( "reaxff_bonds_dump", make_grid_variant_operator<ReaxFFBondsDumpTmpl> );
  }
}

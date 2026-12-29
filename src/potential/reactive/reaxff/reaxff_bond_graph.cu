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

// reaxff_bond_graph: bond-graph environment counts of the current frame, appended to a time series and written as a
// graph file (format of the 2_bonds_to_graph.py analysis script): every owned atom is classified by its species and
// those of its (up to) max_bonds strongest bonds with BO > bo_cut, e.g. C[HHNN]; one row per environment, one column
// per frame. Uses the bond orders of the last reaxff_bonded evaluation (analysis block, after the force computation).
// The time series (bond_graph) is the input of nmf_concentrations / nmf_project.

#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exaStamp/particle_species/particle_specie.h>

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>

#include <exaStamp/reactive/reactive_launch.h>
#include <exaStamp/reactive/reactive_bond_graph.h>
#include <exaStamp/reactive/reaxff_bonded_kernels.h>

#include <mpi.h>
#include <cmath>
#include <fstream>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  namespace reaxff
  {
    static constexpr int kGraphMaxBonds = 8;
    static constexpr int kGraphMaxSpecies = 8;


    // one thread per atom: environment row of the owned atoms (-1 for the others), histogram
    template<class CellsT>
    struct BondGraphFunctor
    {
      CellsT* cells = nullptr; const size_t* poff = nullptr; const uint32_t* cell_of = nullptr;
      const char* local = nullptr; const int64_t* bo_first = nullptr; const int* bo_list = nullptr; const double* BO = nullptr;
      const int* code_to_env = nullptr; int nspecies = 0; int nenv = 0; int max_bonds = 4;
      double bo_cut = 0.5; bool round_bo = true;
      int* env_row = nullptr; double* hist = nullptr;

      ONIKA_HOST_DEVICE_FUNC inline int species_of( size_t i ) const
      {
        const size_t c = cell_of[i];
        return cells[c][field::type][ i - poff[c] ];
      }
      ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t ii ) const
      {
        const int i = int(ii);
        if( !local[i] ) { env_row[i] = -1; return; }
        const int si = species_of( i );
        if( si < 0 || si >= nspecies ) { env_row[i] = -1; return; }
        // strongest bonds above the cutoff (sorted, descending)
        double best_bo[kGraphMaxBonds]; int best_sp[kGraphMaxBonds]; int nbest = 0;
        for(int64_t q=bo_first[i];q<bo_first[i+1];q++)
        {
          double bo = BO[q];
          if( round_bo ) bo = nearbyint( bo * 1000.0 ) / 1000.0;     // as written in a reaxff/bonds dump (%.3f)
          if( !( bo > bo_cut ) ) continue;
          if( nbest == max_bonds && bo <= best_bo[nbest-1] ) continue;
          int k = ( nbest < max_bonds ) ? nbest++ : nbest - 1;
          while( k > 0 && best_bo[k-1] < bo ) { best_bo[k] = best_bo[k-1]; best_sp[k] = best_sp[k-1]; --k; }
          best_bo[k] = bo; best_sp[k] = species_of( bo_list[q] );
        }
        int counts[kGraphMaxSpecies];
        for(int s=0;s<nspecies;s++) counts[s] = 0;
        for(int k=0;k<nbest;k++) if( best_sp[k] >= 0 && best_sp[k] < nspecies ) ++ counts[ best_sp[k] ];
        size_t code = 0;
        for(int s=0;s<nspecies;s++) code = code * size_t( max_bonds + 1 ) + size_t( counts[s] );
        const int e = code_to_env[code];
        const int row = ( e >= 0 ) ? si * nenv + e : -1;
        env_row[i] = row;
        if( row >= 0 ) ONIKA_CU_ATOMIC_ADD( hist[row] , 1.0 );
      }
    };
  }

  template<class GridT, class = AssertGridHasFields< GridT, field::_type > >
  class ReaxFFBondGraph : public OperatorNode
  {
    ADD_SLOT( MPI_Comm                  , mpi             , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT                     , grid            , INPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies           , species         , INPUT , REQUIRED );
    ADD_SLOT( reaxff::ReaxFFWork        , reaxff_work     , INPUT , REQUIRED , DocString{"bond orders of the last reaxff_bonded evaluation"} );
    ADD_SLOT( long                      , timestep        , INPUT , 0 );
    ADD_SLOT( double                    , dt              , INPUT , REQUIRED );
    ADD_SLOT( long                      , time_origin     , INPUT , 0 , DocString{"time step of time 0 of the series (frame times: (timestep - time_origin) * dt, in ps)"} );
    ADD_SLOT( std::string               , filename        , INPUT , std::string("bond_graph.reaxc") , DocString{"graph file (rows: environments, columns: frames), rewritten at every call; empty: no file"} );
    ADD_SLOT( double                    , bo_cut          , INPUT , 0.5 , DocString{"bond order cutoff"} );
    ADD_SLOT( long                      , max_bonds       , INPUT , 4 , DocString{"strongest bonds considered per atom (<= 8)"} );
    ADD_SLOT( bool                      , round_bo        , INPUT , true , DocString{"bond orders rounded to 3 decimals as in a bonds file, for identical counts with the file-based scripts"} );
    ADD_SLOT( bool                      , append          , INPUT , false , DocString{"continue the time series of an existing graph file (restart): frames at or after the current time are dropped, times relative to time_origin"} );
    ADD_SLOT( bool                      , verbose         , INPUT , false );
    ADD_SLOT( reactive::BondGraphData   , bond_graph      , INPUT_OUTPUT , reactive::BondGraphData{} , DocString{"time series of environment counts (frames on rank 0), env_row of the last frame"} );
    ADD_SLOT( reactive::BondEnvironmentTable , bond_graph_table , PRIVATE );
    ADD_SLOT( reactive::DeviceArray<double>  , bond_graph_hist  , PRIVATE );

  public:
    // writes a file: kept even if nothing reads bond_graph
    inline bool is_sink() const override final { return true; }

    inline void execute() override final
    {
      int rank = 0; MPI_Comm_rank( *mpi, &rank );
      const reaxff::ReaxFFWork& wk = *reaxff_work;
      reactive::BondGraphData& g = *bond_graph;
      reactive::BondEnvironmentTable& tab = *bond_graph_table;
      const reactive::OnikaLauncher<ReaxFFBondGraph> pec{ this };
      const size_t n = grid->number_of_particles();
      if( wk.timestep != *timestep || wk.n_atoms != n || wk.bonds.n_nodes_ != n )
        fatal_error() << "reaxff_bond_graph: no reaxff_bonded evaluation for time step " << *timestep << " (last: " << wk.timestep
                      << "); run it after the force computation of the step" << std::endl;
      if( *max_bonds < 1 || *max_bonds > reaxff::kGraphMaxBonds ) fatal_error() << "reaxff_bond_graph: max_bonds must be in 1.." << reaxff::kGraphMaxBonds << std::endl;
      if( int( species->size() ) > reaxff::kGraphMaxSpecies ) fatal_error() << "reaxff_bond_graph: at most " << reaxff::kGraphMaxSpecies << " species" << std::endl;

      if( tab.nspecies != int( species->size() ) || tab.max_bonds != int( *max_bonds ) )
      {
        std::vector<std::string> names;
        for(size_t s=0;s<species->size();s++) names.push_back( species->at(s).name() );
        tab.build( names, int( *max_bonds ) );
        g.labels = tab.labels;
      }
      const int nrows = tab.nrows();

      // first call: start a new series, or continue the existing file
      reactive::BondGraphData& st = g;
      if( ! st.started )
      {
        st.started = true;
        g.times.clear(); g.frames.clear();
        st.t0 = double( *time_origin ) * (*dt);
        if( *append && rank == 0 && ! filename->empty() )
        {
          reactive::BondGraphData old;
          if( reactive::read_bond_graph_file( *filename, old ) )
          {
            if( old.labels != g.labels ) fatal_error() << "reaxff_bond_graph: " << *filename << " has other environments (species order or max_bonds)" << std::endl;
            // keep the frames before the current time (a restart repeats the frames written after the restart point)
            const double tnow = double( *timestep ) * (*dt) - st.t0;
            for(size_t f=0;f<old.times.size();f++)
              if( old.times[f] < tnow - 0.5e-3 ) { g.times.push_back( old.times[f] ); g.frames.push_back( old.frames[f] ); }
            lout << "reaxff_bond_graph: continuing " << *filename << " (" << g.times.size() << " of " << old.times.size() << " frames kept)" << std::endl;
          }
        }
      }

      // environments of the owned atoms
      reactive::DeviceArray<double>& hist = *bond_graph_hist;
      hist.resize( size_t(nrows), pec.gpu() );
      double* hh = hist.host();
      for(int r=0;r<nrows;r++) hh[r] = 0.0;
      hist.to_device( nrows );
      if( g.env_row.size() < std::max( n , size_t(1) ) ) g.env_row.resize( std::max( n , size_t(1) ) );
      reaxff::BondGraphFunctor<typename GridT::CellParticles> f;
      f.cells = grid->kernel_cells( pec.gpu(), false ); f.poff = grid->cell_particle_offset_data(); f.cell_of = wk.bonds.cell_of.data();
      f.local = wk.local.data(); f.bo_first = wk.bonds.offset.data(); f.bo_list = wk.bonds.j.data(); f.BO = wk.BO.data();
      f.code_to_env = tab.code_to_env.data(); f.nspecies = tab.nspecies; f.nenv = tab.nenv; f.max_bonds = tab.max_bonds;
      f.bo_cut = *bo_cut; f.round_bo = *round_bo;
      f.env_row = g.env_row.data(); f.hist = hist.data();
      pec.flat( n , f , "reaxff_bond_graph" );
      hist.to_host( nrows );
      g.n_atoms = n;
      g.timestep = *timestep;

      // frame on rank 0, graph file
      std::vector<double> frame( nrows, 0.0 );
      MPI_Reduce( hh, frame.data(), nrows, MPI_DOUBLE, MPI_SUM, 0, *mpi );
      if( rank == 0 )
      {
        g.times.push_back( double( *timestep ) * (*dt) - st.t0 );
        g.frames.push_back( frame );
        if( ! filename->empty() ) reactive::write_bond_graph_file( *filename, g );
        if( *verbose )
        {
          double na = 0.0; for(double v : frame) na += v;
          lout << "reaxff_bond_graph: step " << *timestep << " t=" << g.times.back() << " ps, " << na << " atoms, " << g.times.size() << " frames" << std::endl;
        }
      }
    }
  };

  template<class GridT> using ReaxFFBondGraphTmpl = ReaxFFBondGraph<GridT>;

  ONIKA_AUTORUN_INIT(reaxff_bond_graph)
  {
    OperatorNodeFactory::instance()->register_factory( "reaxff_bond_graph", make_grid_variant_operator<ReaxFFBondGraphTmpl> );
  }
}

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
#include <onika/file_utils.h>
#include <onika/string_utils.h>
#include <exaStamp/histogram_set.h>

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  class WriteHistograms : public OperatorNode
  {
    ADD_SLOT( MPI_Comm     , mpi        , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( HistogramSet , histograms , INPUT , REQUIRED );
    ADD_SLOT( std::string  , filename   , INPUT , std::string("histogram") , DocString{"file name prefix, one file <prefix>_<name>.csv per histogram"} );
    ADD_SLOT( std::string  , separator  , INPUT , std::string(" ; ") );

  public:
    inline void execute () override final
    {
      int rank = 0;
      MPI_Comm_rank( *mpi, &rank );
      if( rank != 0 ) return;
      for(size_t k=0;k<histograms->size();k++)
      {
        const Histogram<>& h = histograms->m_histograms[k];
        const size_t n = h.m_data.size();
        const double bin_width = ( n > 0 ) ? ( h.m_max_val - h.m_min_val ) / n : 0.0;
        std::ofstream fout( (*filename) + "_" + histograms->m_names[k] + ".csv" );
        fout << "# bin_center" << (*separator) << "count" << std::endl;
        for(size_t i=0;i<n;i++) { fout << h.m_min_val + ( i + 0.5 ) * bin_width << (*separator) << h.m_data[i] << std::endl; }
      }
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Writes each histogram of a histogram set (histogram_* operators with per_species: true) to <filename>_<name>.csv,
same format as write_histogram.

example:
  - histogram_generic: { field: ep , per_species: true }
  - write_histograms: { filename: "ep" }   # ep_Cu.csv, ep_Al.csv, ...
)EOF";
    }
  };

  class SelectHistogram : public OperatorNode
  {
    ADD_SLOT( HistogramSet , histograms , INPUT , REQUIRED );
    ADD_SLOT( std::string  , name       , INPUT , REQUIRED , DocString{"histogram name (species name)"} );
    ADD_SLOT( Histogram<>  , histogram  , OUTPUT );

  public:
    inline void execute () override final
    {
      for(size_t k=0;k<histograms->size();k++)
      {
        if( histograms->m_names[k] == *name ) { *histogram = histograms->m_histograms[k]; return; }
      }
      fatal_error() << "select_histogram: no histogram named '" << *name << "'" << std::endl;
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Copies one histogram of a histogram set (histogram_* operators with per_species: true) into histogram, e.g. for
print_histogram, write_histogram or accumulate_histogram.

example:
  - histogram_generic: { field: ep , per_species: true }
  - select_histogram: { name: Cu }
  - print_histogram: { message: "ep Cu" }
)EOF";
    }
  };

  // Compares a histogram to a reference file (bounds and bins), or writes the reference file when it does not
  // exist and create_if_missing is true. Reference format: "min max nbins" then one count per line.
  class CheckHistogram : public OperatorNode
  {
    ADD_SLOT( MPI_Comm    , mpi               , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( Histogram<> , histogram         , INPUT , REQUIRED );
    ADD_SLOT( std::string , file              , INPUT , REQUIRED , DocString{"reference file"} );
    ADD_SLOT( double      , rel_threshold     , INPUT , 1.e-10 , DocString{"maximum error on the bounds (relative to the interval width) and on the bins (relative to the largest bin)"} );
    ADD_SLOT( bool        , create_if_missing , INPUT , true , DocString{"write the reference file when it does not exist (otherwise fatal error)"} );

  public:
    inline void execute () override final
    {
      int rank = 0;
      MPI_Comm_rank( *mpi, &rank );
      int status = 0; // 0 = ok, 1 = mismatch, 2 = reference written, 3 = missing or bad reference
      std::string message;
      const Histogram<>& h = *histogram;
      if( rank == 0 )
      {
        const std::string file_name = onika::data_file_path( *file );
        std::ifstream fin( file_name );
        if( ! fin.good() )
        {
          if( *create_if_missing )
          {
            std::ofstream fout( file_name );
            fout << onika::format_string("%.17g %.17g %ld\n", h.m_min_val, h.m_max_val, long(h.m_data.size()) );
            for(double x : h.m_data) fout << onika::format_string("%.17g\n", x);
            status = fout.good() ? 2 : 3;
            message = "reference file " + file_name + ( fout.good() ? " written" : " could not be written" );
          }
          else { status = 3; message = "reference file " + file_name + " not found"; }
        }
        else
        {
          double rmin = 0., rmax = 0.; long n = -1;
          fin >> rmin >> rmax >> n;
          std::vector<double> ref;
          double x = 0.;
          while( fin >> x ) ref.push_back( x );
          if( n < 0 || ref.size() != size_t(n) ) { status = 3; message = "bad reference file " + file_name; }
          else if( ref.size() != h.m_data.size() ) { status = 1; message = "bin count " + std::to_string(h.m_data.size()) + " , reference " + std::to_string(ref.size()); }
          else
          {
            const double width = std::max( std::fabs( rmax - rmin ) , 1.e-300 );
            const double bound_err = std::max( std::fabs( h.m_min_val - rmin ) , std::fabs( h.m_max_val - rmax ) ) / width;
            double scale = 0., diff = 0.;
            for(size_t i=0;i<ref.size();i++) { scale = std::max( scale , std::fabs(ref[i]) ); diff = std::max( diff , std::fabs( h.m_data[i] - ref[i] ) ); }
            const double bin_err = ( scale > 0. ) ? diff / scale : diff;
            lout << onika::format_string("check_histogram : %s , bounds error %.3e , bins error %.3e , threshold %.3e", file_name, bound_err, bin_err, *rel_threshold) << std::endl;
            if( bound_err > *rel_threshold || bin_err > *rel_threshold ) { status = 1; message = "histogram differs from reference file " + file_name; }
          }
        }
      }
      MPI_Bcast( &status, 1, MPI_INT, 0, *mpi );
      if( status == 2 ) { lout << "check_histogram : " << message << std::endl; }
      else if( status != 0 )
      {
        if( rank == 0 ) fatal_error() << "check_histogram : " << message << std::endl;
        else fatal_error() << "check_histogram failed (see rank 0)" << std::endl;
      }
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Compares histogram to a reference file (bounds, relative to the interval width, and bins, relative to the
largest bin), or writes the reference when the file does not exist and create_if_missing is true.

example:
  - histogram_generic: { field: ep , samples: 20 }
  - check_histogram: { file: ref_hist_ep.dat }
)EOF";
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(write_histograms)
  {
    OperatorNodeFactory::instance()->register_factory( "check_histogram" , make_simple_operator< CheckHistogram > );
    OperatorNodeFactory::instance()->register_factory( "write_histograms" , make_simple_operator< WriteHistograms > );
    OperatorNodeFactory::instance()->register_factory( "select_histogram" , make_simple_operator< SelectHistogram > );
  }
}

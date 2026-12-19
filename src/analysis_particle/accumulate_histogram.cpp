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
#include <exanb/core/histogram.h>

#include <cmath>

namespace exaStamp
{
  using namespace exanb;

  // Sum of the histograms of `samples` successive calls (block accumulation), optionally normalized.
  struct AccumulateHistogramNode : public OperatorNode
  {
    ADD_SLOT( Histogram<> , histogram         , INPUT , REQUIRED , DocString{"histogram sampled at each call (fixed interval: set hist_min and hist_max)"} );
    ADD_SLOT( long        , samples           , INPUT , 10 , DocString{"number of samples per block"} );
    ADD_SLOT( std::string , normalize         , INPUT , std::string("mean") , DocString{"mean: average count per sample; sum: raw sum; pdf: probability density (integral 1)"} );
    ADD_SLOT( Histogram<> , histogram_average , OUTPUT , DocString{"result of the last complete block"} );
    ADD_SLOT( bool        , histogram_average_ready , OUTPUT , false , DocString{"true when this call completed a block"} );
    ADD_SLOT( bool        , histogram_average_first , OUTPUT , false , DocString{"true when the block just completed is the first one"} );

    Histogram<> m_sum = {};
    long m_count = 0;
    long m_blocks = 0;

    inline void execute () override final
    {
      static const char* caller = "accumulate_histogram";
      if( *samples < 1 ) { fatal_error() << caller << ": samples must be at least 1, got " << *samples << std::endl; }
      if( *normalize != "mean" && *normalize != "sum" && *normalize != "pdf" )
      {
        fatal_error() << caller << ": normalize must be mean, sum or pdf, got '" << *normalize << "'" << std::endl;
      }
      const Histogram<>& h = *histogram;
      if( m_count == 0 )
      {
        m_sum = h;
      }
      else
      {
        if( h.m_data.size() != m_sum.m_data.size() || h.m_min_val != m_sum.m_min_val || h.m_max_val != m_sum.m_max_val )
        {
          fatal_error() << caller << ": the histogram interval or bin count changed during a block; give hist_min, hist_max and samples to the histogram operator" << std::endl;
        }
        for(size_t i=0;i<h.m_data.size();i++) m_sum.m_data[i] += h.m_data[i];
      }
      ++ m_count;

      *histogram_average_ready = false;
      *histogram_average_first = false;
      if( m_count < *samples ) return;

      Histogram<> out = m_sum;
      const size_t n = out.m_data.size();
      if( *normalize == "mean" )
      {
        for(auto& x : out.m_data) x /= double(m_count);
      }
      else if( *normalize == "pdf" )
      {
        double total = 0.0;
        for(auto x : out.m_data) total += x;
        const double width = n > 0 ? ( out.m_max_val - out.m_min_val ) / n : 0.0;
        if( total > 0.0 && width > 0.0 ) { for(auto& x : out.m_data) x /= ( total * width ); }
      }
      *histogram_average = out;
      *histogram_average_ready = true;
      *histogram_average_first = ( m_blocks == 0 );
      ++ m_blocks;
      m_count = 0;
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Accumulates the histogram of `samples` successive calls (block accumulation). When a block is complete,
histogram_average receives the result and histogram_average_ready is true for that call only.
normalize: mean (average count per sample, default), sum (raw sum) or pdf (probability density, integral 1).
The histogram interval and bin count must not change within a block: give hist_min, hist_max and samples to the
histogram operator. The open block is not saved in restart files.

example (every 10 steps, one block of 50 samples):
  histogram_block:
    - histogram_generic: { field: temperature , samples: 100 , hist_min: 0. , hist_max: 2000. , com_frame: true }
    - accumulate_histogram: { samples: 50 , normalize: pdf }
    - write_histogram_block:
        condition: histogram_average_ready
        rebind: { histogram: histogram_average }
        body:
          - write_histogram: { filename: "temperature_pdf.csv" }
)EOF";
    }
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(accumulate_histogram)
  {
    OperatorNodeFactory::instance()->register_factory( "accumulate_histogram" , make_simple_operator< AccumulateHistogramNode > );
  }
}

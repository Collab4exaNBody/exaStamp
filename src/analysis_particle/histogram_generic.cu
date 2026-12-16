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
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>
#include <exanb/core/parallel_grid_algorithm.h>
#include <exanb/core/histogram.h>
#include <exaStamp/histogram_reduce.h>
#include <exaStamp/compute/field_combiners.h>

#include <mpi.h>
#include <onika/mpi/data_types.h>

#include <memory>
#include <vector>
#include <string>
#include <type_traits>
#include <limits>

namespace exaStamp
{
  using namespace exanb;

  // HistFieldOrCombiner may either be a plain field tag (field::_ep, ...), wrapped here as a
  // FieldId, or an already-instantiated onika::soatl::FieldCombiner (VelocityNormCombiner, ...),
  // used as-is. Both support cells[i][selector][j] element access.
  template<class T> struct IsFieldCombiner : std::false_type {};
  template<class FuncT, class... fids> struct IsFieldCombiner< onika::soatl::FieldCombiner<FuncT,fids...> > : std::true_type {};

  // combiners whose functor needs the species table at runtime (mass-weighted quantities) can't
  // just be default-constructed like VelocityNormCombiner/ForceNormCombiner can.
  template<class T> struct NeedsSpeciesData : std::false_type {};
  template<> struct NeedsSpeciesData<MonomatKineticEnergyCombiner>  : std::true_type {};
  template<> struct NeedsSpeciesData<MultimatKineticEnergyCombiner> : std::true_type {};
  template<> struct NeedsSpeciesData<MonomatMassCombiner>           : std::true_type {};
  template<> struct NeedsSpeciesData<MultimatMassCombiner>          : std::true_type {};

  template<class HistFieldOrCombiner>
  static inline auto make_hist_field_selector( const ParticleSpecies& species )
  {
    if constexpr ( NeedsSpeciesData<HistFieldOrCombiner>::value )
    {
      return HistFieldOrCombiner{ { species.data() , 0 } };
    }
    else if constexpr ( IsFieldCombiner<HistFieldOrCombiner>::value )
    {
      return HistFieldOrCombiner{};
    }
    else
    {
      return onika::soatl::FieldId<HistFieldOrCombiner>{};
    }
  }

  // single operator, registered once, dispatching at runtime on the "field" slot instead of
  // having one registered operator name per histogrammed quantity
  template<class GridT>
  struct HistogramGenericOperator : public OperatorNode
  {
    // mass-weighted combiners need field::_type to distinguish species when the grid carries
    // one (multi-species run) and fall back to a single-species functor otherwise.
    static constexpr bool has_field_type = GridHasField<GridT,field::_type>::value;
    using KineticEnergyCombinerT = std::conditional_t< has_field_type , MultimatKineticEnergyCombiner , MonomatKineticEnergyCombiner >;
    using MassCombinerT          = std::conditional_t< has_field_type , MultimatMassCombiner           , MonomatMassCombiner >;

    ADD_SLOT( MPI_Comm       , mpi       , INPUT , REQUIRED );
    ADD_SLOT( GridT          , grid      , INPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies, species   , INPUT , REQUIRED );
    ADD_SLOT( std::string    , field     , INPUT , REQUIRED , DocString{"quantity to histogram: ep, charge, vx, vy, vz, fx, fy, fz, rx, ry, rz, vnorm (|v|), fnorm (|f|), vnorm2, fnorm2, mv2 (kinetic energy), mass"} );
    ADD_SLOT( long           , samples   , INPUT , 1000 );
    ADD_SLOT( bool           , ghost     , INPUT , false );
    ADD_SLOT( double         , hist_min  , INPUT , OPTIONAL , DocString{"if set together with hist_max, clamps the histogram interval instead of computing it from the data"} );
    ADD_SLOT( double         , hist_max  , INPUT , OPTIONAL , DocString{"if set together with hist_min, clamps the histogram interval instead of computing it from the data"} );
    ADD_SLOT( Histogram<>    , histogram , OUTPUT );

    inline void execute () override final
    {
      const std::string& f = *field;
           if( f == "ep"       ) { run_histogram<field::_ep>(); }
      else if( f == "charge"   ) { run_histogram<field::_charge>(); }
      else if( f == "vx"       ) { run_histogram<field::_vx>(); }
      else if( f == "vy"       ) { run_histogram<field::_vy>(); }
      else if( f == "vz"       ) { run_histogram<field::_vz>(); }
      else if( f == "fx"       ) { run_histogram<field::_fx>(); }
      else if( f == "fy"       ) { run_histogram<field::_fy>(); }
      else if( f == "fz"       ) { run_histogram<field::_fz>(); }
      else if( f == "rx"       ) { run_histogram<field::_rx>(); }
      else if( f == "ry"       ) { run_histogram<field::_ry>(); }
      else if( f == "rz"       ) { run_histogram<field::_rz>(); }
      else if( f == "vnorm"    ) { run_histogram<VelocityNormCombiner>(); }
      else if( f == "fnorm"    ) { run_histogram<ForceNormCombiner>(); }
      else if( f == "vnorm2"   ) { run_histogram<VelocityNorm2Combiner>(); }
      else if( f == "fnorm2"   ) { run_histogram<ForceNorm2Combiner>(); }
      else if( f == "mv2"      ) { run_histogram<KineticEnergyCombinerT>(); }
      else if( f == "mass"     ) { run_histogram<MassCombinerT>(); }
      else
      {
        lerr << "histogram_generic: unknown field '"<<f<<"'" << std::endl;
        std::abort();
      }
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Histograms a single per-particle quantity, selected at runtime via the "field" slot
(one operator instead of one histogram_xxx per quantity).

Usage example:
  - histogram_generic: { field: "ep", samples: 50 }
  - print_histogram: { message: "energy" }
  - write_histogram: { filename: "energy_histogram.csv" }

Supported field values: ep, charge, vx, vy, vz, fx, fy, fz, rx, ry, rz,
vnorm (|v|), fnorm (|f|), vnorm2 (|v|^2), fnorm2 (|f|^2), mv2 (kinetic energy), mass.
mv2/mass automatically use the multi- or mono-species functor depending on whether
this grid variant carries a per-particle "type" field.
hist_min/hist_max optionally clamp the interval instead of computing it from the data.
)EOF";
    }

  private:

    template<class HistFieldOrCombiner>
    inline void run_histogram()
    {
      if constexpr ( ! GridHasField<GridT,HistFieldOrCombiner>::value )
      {
        lerr << "histogram_generic: field '"<<(*field)<<"' is not available on this grid" << std::endl;
        std::abort();
      }
      else
      {
        const auto hist_field = make_hist_field_selector<HistFieldOrCombiner>(*species);
        particle_histogram( *mpi , *grid , *ghost , hist_field , *samples ,
                            hist_min.has_value() ? hist_min.get_pointer() : nullptr , hist_max.has_value() ? hist_max.get_pointer() : nullptr ,
                            m_bins , *histogram , parallel_execution_context("minmax") , parallel_execution_context("bins") );
      }
    }

    onika::memory::CudaMMVector<double> m_bins;
  };

  // === register factories ===
  ONIKA_AUTORUN_INIT(histogram_generic)
  {
    OperatorNodeFactory::instance()->register_factory( "histogram_generic" , make_grid_variant_operator< HistogramGenericOperator > );
  }

}

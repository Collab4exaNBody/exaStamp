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
#pragma once

// Operator behind histogram_generic and the fixed-quantity histogram_* operators (histogram_energy, histogram_vx, ...).
// FixedQ < 0: the quantity comes from the "field" slot; FixedQ >= 0: it is HistogramQuantity(FixedQ).

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <exanb/core/grid.h>
#include <exanb/core/histogram.h>
#include <exanb/grid_cell_particles/particle_region.h>
#include <exaStamp/histogram_reduce.h>
#include <exaStamp/particle_group.h>
#include <exaStamp/particle_species/particle_specie.h>

#include <mpi.h>
#include <string>
#include <vector>

namespace exaStamp
{
  using namespace exanb;

  template<class GridT, int FixedQ,
           class = std::enable_if_t< FixedQ < 0 || histogram_quantity_missing_field<typename GridT::CellParticles>( HistogramQuantity(FixedQ) ) == nullptr > >
  struct HistogramQuantityOperator : public OperatorNode
  {
    ADD_SLOT( MPI_Comm        , mpi       , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT           , grid      , INPUT , REQUIRED );
    ADD_SLOT( ParticleSpecies , species   , INPUT , OPTIONAL , DocString{"needed by mass-based quantities and weights, com_frame, species and per_species"} );
    ADD_SLOT( std::string     , field     , INPUT , OPTIONAL , DocString{"histogram_generic only: quantity to histogram"} );
    ADD_SLOT( long            , samples   , INPUT , 1000 , DocString{"number of bins"} );
    ADD_SLOT( bool            , ghost     , INPUT , false , DocString{"include ghost particles"} );
    ADD_SLOT( double          , hist_min  , INPUT , OPTIONAL , DocString{"lower bound of the histogram interval (computed from the data if not set)"} );
    ADD_SLOT( double          , hist_max  , INPUT , OPTIONAL , DocString{"upper bound of the histogram interval (computed from the data if not set)"} );
    ADD_SLOT( std::string     , weight    , INPUT , std::string("none") , DocString{"each particle adds this quantity to its bin instead of 1 (none, mass, ep, mv2, ...)"} );
    ADD_SLOT( std::string     , specie    , INPUT , OPTIONAL , DocString{"keep only the particles of this species"} );
    ADD_SLOT( ParticleGroups  , particle_groups , INPUT , OPTIONAL );
    ADD_SLOT( std::vector<std::string> , groups , INPUT , std::vector<std::string>{} , DocString{"if not empty, keep only the members of these particle groups (see particle_group)"} );
    ADD_SLOT( std::vector<std::string> , exclude_groups , INPUT , std::vector<std::string>{} , DocString{"drop the members of these particle groups"} );
    ADD_SLOT( ParticleRegions   , particle_regions , INPUT , OPTIONAL );
    ADD_SLOT( ParticleRegionCSG , region    , INPUT , OPTIONAL , DocString{"keep only the particles inside this region expression (see particle_regions)"} );
    ADD_SLOT( bool            , com_frame , INPUT , false , DocString{"velocities relative to the center of mass velocity of the selected particles"} );
    ADD_SLOT( bool            , per_species , INPUT , false , DocString{"also compute one histogram per species (output histograms)"} );
    ADD_SLOT( bool            , internal_units , INPUT , false , DocString{"temperature in internal units instead of K"} );
    ADD_SLOT( Histogram<>     , histogram , OUTPUT , DocString{"histogram of the selected particles"} );
    ADD_SLOT( HistogramSet    , histograms , OUTPUT , DocString{"per_species: one histogram per species, named after it"} );

    ThermoTypeTables m_tables;
    ThermoGroupIdCache m_include;
    ThermoGroupIdCache m_exclude;
    onika::memory::CudaMMVector<double> m_bins;

    static inline const char* caller() { return FixedQ < 0 ? "histogram_generic" : "histogram"; }

    inline HistogramQuantity parse_quantity( const std::string& name , const char* what ) const
    {
      HistogramQuantity q = HistogramQuantity::NONE;
      if( ! histogram_quantity_from_name( name , q ) || ( q == HistogramQuantity::NONE && std::string(what) != "weight" ) )
      {
        fatal_error() << caller() << ": unknown " << what << " '" << name << "', expected one of: " << histogram_quantity_list() << std::endl;
      }
      return q;
    }

    static inline bool needs_mass( HistogramQuantity q )
    {
      return q == HistogramQuantity::MV2 || q == HistogramQuantity::MASS || q == HistogramQuantity::TEMPERATURE || q == HistogramQuantity::STRESS_P;
    }

    inline void execute () override final
    {
      ParticleHistogramParams params = {};
      if constexpr ( FixedQ < 0 )
      {
        if( ! field.has_value() ) { fatal_error() << caller() << ": field is required" << std::endl; }
        params.m_quantity = parse_quantity( *field , "field" );
      }
      else
      {
        if( field.has_value() ) { fatal_error() << caller() << ": field is only used by histogram_generic" << std::endl; }
        params.m_quantity = HistogramQuantity( FixedQ );
      }
      params.m_weight = parse_quantity( *weight , "weight" );
      params.m_samples = std::max( *samples , 1l );
      params.m_ghost = *ghost;
      params.m_hist_min = hist_min.has_value() ? hist_min.get_pointer() : nullptr;
      params.m_hist_max = hist_max.has_value() ? hist_max.get_pointer() : nullptr;
      params.m_com_frame = *com_frame;
      params.m_per_type = *per_species;
      params.m_temperature_scale = *internal_units ? 1.0 : 1.e4 * onika::physics::atomicMass / onika::physics::boltzmann;

      const bool use_species = specie.has_value() || *per_species || *com_frame || needs_mass( params.m_quantity ) || needs_mass( params.m_weight );
      if( use_species && ! species.has_value() )
      {
        fatal_error() << caller() << ": species are needed (mass, com_frame, specie or per_species) but not defined" << std::endl;
      }
      if( species.has_value() ) { m_tables.update( *species ); }
      else if( m_tables.m_mass.empty() ) { m_tables.m_mass.assign( 1 , 0.0 ); m_tables.m_minert.assign( 1 , Vec3d{0.,0.,0.} ); }

      const ParticleGroups* pgroups = particle_groups.has_value() ? particle_groups.get_pointer() : nullptr;
      params.m_filter = thermo_make_filter( m_include , *groups , m_exclude , pgroups , *exclude_groups ,
                                            region.has_value() ? region.get_pointer() : nullptr ,
                                            particle_regions.has_value() ? particle_regions.get_pointer() : nullptr , caller() );
      if( specie.has_value() )
      {
        int t = -1;
        for(size_t i=0;i<species->size();i++) { if( species->at(i).name() == *specie ) t = int(i); }
        if( t < 0 ) { fatal_error() << caller() << ": unknown species '" << *specie << "'" << std::endl; }
        if( t > 0 && ! GridHasField<GridT,field::_type>::value ) { fatal_error() << caller() << ": species filter on a grid without type field" << std::endl; }
        params.m_filter.m_type = t;
      }

      const size_t ntypes = species.has_value() ? species->size() : 1;
      std::vector< Histogram<> > per_type;
      particle_histogram( *mpi , *grid , m_tables , params , ntypes , m_bins , *histogram , *per_species ? &per_type : nullptr ,
                          [this](const char* name){ return parallel_execution_context(name); } , caller() );
      if( *per_species )
      {
        histograms->m_names.clear();
        for(size_t i=0;i<ntypes;i++) histograms->m_names.push_back( species->at(i).name() );
        histograms->m_histograms = std::move( per_type );
      }
    }

    inline std::string documentation() const override final
    {
      std::string doc;
      if constexpr ( FixedQ < 0 )
      {
        doc = "Histogram of one per-particle quantity, selected with the field slot.\n\nfield values: " + histogram_quantity_list() + ".\n";
      }
      else
      {
        doc = "Histogram of one per-particle quantity (see histogram_generic for all the quantities and options).\n";
      }
      return doc + R"EOF(
Quantities: mv2 is m|v|^2 (twice the kinetic energy), temperature is m|v|^2/(3 k_B) in K (internal_units: true
for internal units), vir_* are the per-particle virial components (symmetrized, same sign convention as the
thermodynamic state: pressure = (2 Ek + virial)/V), vir_p is trace(virial)/3, vir_vm its von Mises equivalent,
stress_p is (trace(virial) + m|v|^2)/3, the per-particle pressure times volume. Other values are in internal units.

Options (all histogram_* operators):
  samples         number of bins
  hist_min/max    histogram interval (computed from the selected particles if not set; one bound may be given)
  weight          the particle adds this quantity to its bin instead of 1 (none, mass, ep, mv2, ...)
  specie          keep only one species
  groups          keep only the members of these particle groups; exclude_groups: drop these members
  region          keep only particles inside a region expression (see particle_regions)
  com_frame       velocity quantities in the center of mass frame of the selected particles
  per_species     also one histogram per species, output histograms (see select_histogram, write_histograms);
                  every species histogram shares the interval of the whole histogram

Runs on the GPU when available. Outputs histogram (all selected particles).

examples:
  - histogram_generic: { field: temperature , samples: 100 , com_frame: true , groups: [ SAMPLE ] }
  - histogram_generic: { field: vir_p , per_species: true }
  - write_histograms: { filename: "vir_p" }    # vir_p_<species>.csv
  - histogram_vx: { weight: mass , region: "not WALL" }
)EOF";
    }
  };
}

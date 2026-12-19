/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements.  See the NOTICE file
distributed with this work for additional information
regarding copyright ownership.  The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License.  You may obtain a copy of the License at

  http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied.  See the License for the
specific language governing permissions and limitations
under the License.
*/

// // DO NOT REMOVE THIS LINE

#include <onika/log.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/math/basic_types.h>
#include <onika/memory/allocator.h>

#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/compute/compute_cell_particles.h>

#include <mpi.h>
#include <string>
#include <type_traits>

namespace exaStamp
{
  using namespace exanb;

  // Per-particle values stored row-major in a standalone CudaMMVector:
  // values[ ncomp * ( cell_particle_offset[cell] + p ) + k ]
  // T = double, Vec3d or Mat3d (Mat3d read row-major: m11 m12 m13 m21 ...)
  template<class T>
  struct FlatRowFunctor
  {
    const size_t * __restrict__ m_cell_particle_offset = nullptr;
    const double * __restrict__ m_values = nullptr;
    size_t m_ncomp = 1;
    size_t m_first = 0;
    ONIKA_HOST_DEVICE_FUNC inline void operator () ( size_t cell, unsigned int p, T& out ) const
    {
      const double * v = m_values + m_ncomp * ( m_cell_particle_offset[cell] + p ) + m_first;
      if constexpr ( std::is_same_v<T,double> ) out = v[0];
      else if constexpr ( std::is_same_v<T,Vec3d> ) out = Vec3d{ v[0], v[1], v[2] };
      else out = Mat3d{ v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8] };
    }
  };
}

namespace exanb
{
  template<class T> struct ComputeCellParticlesTraits< exaStamp::FlatRowFunctor<T> > { static inline constexpr bool CudaCompatible = true; };
}

namespace exaStamp
{
  using namespace exanb;

  template<class GridT>
  class CudaMMVectorToFlatArrays : public OperatorNode
  {
    using DoubleVector = onika::memory::CudaMMVector<double>;

    ADD_SLOT( MPI_Comm     , mpi    , INPUT , MPI_COMM_WORLD );
    ADD_SLOT( GridT        , grid   , INPUT_OUTPUT );
    ADD_SLOT( DoubleVector , values , INPUT , REQUIRED , DocString{"Per-particle values, row-major: values[ ncomp*(cell_particle_offset[cell]+p) + k ]. Rebind it to the producer's slot, e.g. rebind: { values: bispectrum }"} );
    ADD_SLOT( long         , ncomp  , INPUT , 0L , DocString{"Components per particle. 0: deduced as values.size() / number_of_particles()"} );
    ADD_SLOT( std::string  , prefix , INPUT , std::string("v") , DocString{"Flat array name. One resulting array: named prefix. Several: prefix0, prefix1, ... Names are limited to 15 characters."} );
    ADD_SLOT( std::string  , layout , INPUT , std::string("scalar") , DocString{"scalar: one double array per component. vec3: one Vec3d array per 3 components. mat3: one Mat3d array per 9 components (row-major). ncomp must be a multiple of 3 or 9."} );
    ADD_SLOT( bool         , ghost  , INPUT , false , DocString{"Also copy ghost particles (the producer must have filled their rows)"} );

    template<class FieldIdT, class FuncT>
    inline void export_array( const FieldIdT& fid, const FuncT& func )
    {
      auto acc = grid->field_accessor( fid );
      compute_cell_particles( *grid, *ghost, func, onika::make_flat_tuple( acc ), parallel_execution_context() );
    }

  public:
    inline void execute () override final
    {
      const size_t n_particles = grid->number_of_particles();

      // ncomp deduced on ranks holding particles, then agreed on by all ranks, so that a rank
      // without particles still creates the (empty) arrays and every rank exposes the same fields
      unsigned long nc = *ncomp > 0 ? (unsigned long)(*ncomp) : 0;
      if( nc == 0 && n_particles > 0 )
      {
        if( values->size() % n_particles != 0 )
          fatal_error() << "cudammvector_to_flat_arrays: cannot deduce ncomp: values.size()=" << values->size() << " is not a multiple of number_of_particles()=" << n_particles << std::endl;
        nc = values->size() / n_particles;
      }
      MPI_Allreduce( MPI_IN_PLACE, &nc, 1, MPI_UNSIGNED_LONG, MPI_MAX, *mpi );
      if( nc == 0 || grid->number_of_cells() == 0 ) return; // no particle anywhere, or no local grid
      if( values->size() != nc * n_particles )
      {
        fatal_error() << "cudammvector_to_flat_arrays: values.size()=" << values->size() << " != ncomp*number_of_particles()=" << nc << "*" << n_particles
                      << " (values computed before the last particle move?)" << std::endl;
      }

      size_t group = 1;
      if( *layout == "vec3" ) group = 3;
      else if( *layout == "mat3" ) group = 9;
      else if( *layout != "scalar" ) fatal_error() << "cudammvector_to_flat_arrays: layout must be scalar, vec3 or mat3, got '" << *layout << "'" << std::endl;
      if( nc % group != 0 ) fatal_error() << "cudammvector_to_flat_arrays: ncomp=" << nc << " is not a multiple of " << group << " (layout " << *layout << ")" << std::endl;

      const size_t narrays = nc / group;
      const size_t * offsets = grid->cell_particle_offset_data();
      const double * data = values->data();
      for( size_t a = 0; a < narrays; ++a )
      {
        const std::string name = narrays == 1 ? *prefix : *prefix + std::to_string( a );
        if( name.size() > 15 ) fatal_error() << "cudammvector_to_flat_arrays: field name '" << name << "' longer than 15 characters (shorten prefix)" << std::endl;
        const size_t first = a * group;
        if( group == 1 )      export_array( field::mk_generic_real( name ), FlatRowFunctor<double>{ offsets, data, nc, first } );
        else if( group == 3 ) export_array( field::mk_generic_vec3( name ), FlatRowFunctor<Vec3d>{ offsets, data, nc, first } );
        else                  export_array( field::mk_generic_mat3( name ), FlatRowFunctor<Mat3d>{ offsets, data, nc, first } );
      }
      ldbg << "cudammvector_to_flat_arrays: " << narrays << " " << *layout << " array(s) '" << *prefix << "...' from " << nc << " components" << std::endl;
    }

    inline std::string documentation() const override final
    {
      return R"EOF(

Copies per-particle values held in a standalone CudaMMVector<double> (any operator output slot)
into grid flat arrays, so that write_xyz, write_paraview, atom_cell_projection and
ghost_update_opt can use them. The input is row-major: values[ ncomp*(cell_particle_offset[cell]+p) + k ].

Run it in the same step as the producer, after the last particle move: neither the CudaMMVector
nor the flat arrays follow particles when they move. A size mismatch with number_of_particles()
is fatal; a reordering without size change is not detectable.

Usage examples:

  # SNAP bispectrum, one scalar array per coefficient: bs0, bs1, ...
  # (rebind is applied on a batch: it connects 'values' to SNAP's 'bispectrum' output)
  export_bispectrum:
    rebind: { values: bispectrum }
    body:
      - cudammvector_to_flat_arrays: { prefix: bs }

  simulation_epilog:
    - compute_descriptor_snap
    - export_bispectrum
    - write_xyz: { fields: [ "id", "bs.*" ] }

  # 9 components per particle seen as one tensor field 'stress'
  export_stress:
    rebind: { values: my_tensor }
    body:
      - cudammvector_to_flat_arrays: { layout: mat3, prefix: stress }

)EOF";
    }
  };

  ONIKA_AUTORUN_INIT(cudammvector_to_flat_arrays)
  {
    OperatorNodeFactory::instance()->register_factory( "cudammvector_to_flat_arrays", make_grid_variant_operator< CudaMMVectorToFlatArrays > );
  }
}

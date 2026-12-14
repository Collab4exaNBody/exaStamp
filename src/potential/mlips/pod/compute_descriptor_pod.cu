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

#include <exanb/core/domain.h>
#include <exanb/core/grid.h>
#include <exanb/core/grid_fields.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/particle_neighbors/chunk_neighbors.h>
#include <exaStamp/mlip_pod/pod_driver.h>
#include <exaStamp/mlip_utils/mlip_flat_bonds.h>
#include <exaStamp/mlip_utils/mlip_onika_launch.h>

#include <onika/log.h>
#include <onika/memory/allocator.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>

#include <algorithm>
#include <string>
#include <omp.h>

#include "pod_config.h"

// Per-atom POD descriptors with the native kernels of pod_force (GPU if available, else OpenMP)

namespace exaStamp
{
  using namespace exanb;

  template< class GridT, class = AssertGridHasFields< GridT, field::_type > >
  class ComputeDescriptorPod : public OperatorNode
  {
    ADD_SLOT( exanb::GridChunkNeighbors , chunk_neighbors , INPUT , exanb::GridChunkNeighbors{}, DocString{"neighbor list (full, not symmetric)"} );
    ADD_SLOT( GridT                     , grid            , INPUT_OUTPUT );
    ADD_SLOT( Domain                    , domain          , INPUT , REQUIRED );
    ADD_SLOT( PodContext                , pod_ctx         , INPUT_OUTPUT , REQUIRED , DocString{"model built by pod_init"} );
    ADD_SLOT( onika::memory::CudaMMVector<double>, pod_descriptors, OUTPUT,
               DocString{"Flat per-particle POD descriptor buffer: pod_descriptors[ ncoeff*(cell_particle_offset[cell]+particle) + component ]"} );
    ADD_SLOT( long, ncoeff, OUTPUT,
               DocString{"Stride of the pod_descriptors buffer = n_desc*n_clusters"} );
    ADD_SLOT( bool , compute_derivative , INPUT , false ,
               DocString{"If true, also computes the per-atom derivative aggregate: for atom a, ncoeff*3 values per central element ((k + ncoeff*element)*3+xyz order), minus the sum over every atom i of that element that has a as a neighbor (or i==a) of d(B_k of atom i)/d(r_a): force-signed, F = +coeff . aggregate. Stored as grid fields (see deriv_agg_field_prefix)."} );
    ADD_SLOT( std::string , deriv_agg_field_prefix , INPUT , std::string("pda_") ,
               DocString{"compute_derivative only: name prefix of the ncoeff*3*nelements grid fields ('<prefix>0', '<prefix>1', ...) holding the derivative aggregate. Keep it short: field names are limited to 15 characters, this operator aborts if prefix+index is longer."} );

  public:

    inline std::string documentation() const override final
    {
      return R"EOF(

Per-atom POD descriptors, n_desc*n_clusters per atom: the n_desc descriptors B of the parameter file (2-, 3-, 4-body and
their products), times the weight P_k of each environment cluster k when there is more than one. Output: a flat
per-particle buffer and its stride (ncoeff = n_desc*n_clusters),

  pod_descriptors[ ncoeff * ( cell_particle_offset[cell] + particle ) + m + n_desc*k ]

compute_derivative: true also computes the per-atom derivative aggregate: for atom a, minus the sum of the descriptor
derivatives w.r.t. r_a over every atom that has a as a neighbor (and a itself), i.e. force-signed
(F = +coeff . aggregate), one set per central element. It is stored as n_desc*n_clusters*3*nelements fields named
'<deriv_agg_field_prefix><index>', index = (m + n_desc*(k + n_clusters*element))*3 + xyz (default prefix "pda_"), read
by compute_descriptor_pod_global. To use the per-atom aggregate itself on more than one MPI rank, reduce the ghost
contributions with update_opt_from_ghost: { opt_fields: [ "pda_.*" ] }, after compute_descriptor_pod_global.

Usage example:

init_parameters:
  - species
  - pod_init: { parameters: { pod_file: "Ta_param.pod", coeff_file: "Ta_coefficients.pod" } }

compute_descriptor_pod: { compute_derivative: true }
compute_descriptor_pod_global
write_descriptor_pod_global: { filename: "pod_global.txt" }

)EOF";
    }

    inline void execute() override final
    {
      PodContext& ctx = *pod_ctx;
      if( ctx.tables == nullptr ) fatal_error() << "compute_descriptor_pod: no model, pod_init must run first" << std::endl;
      const mlip_pod::PodTables& T = *ctx.tables;
      const long stride = long( T.n_desc ) * T.n_clusters;
      *ncoeff = stride;
      if( grid->number_of_cells() == 0 ) return;
      assert( chunk_neighbors->number_of_cells() == grid->number_of_cells() );
      const size_t total_particles = grid->number_of_particles();
      pod_descriptors->clear();
      pod_descriptors->resize( total_particles * stride , 0.0 );

      onika::memory::CudaMMVector<double*> deriv_agg_ptrs;
      if( *compute_derivative )
      {
        const size_t nc3 = static_cast<size_t>(stride) * 3 * T.ne;   // one set per central element
        // dynamic field names are silently truncated to 15 characters (onika::soatl::FieldId), which would alias
        // components: check the longest name instead
        static constexpr size_t FIELD_NAME_MAX_LEN = 16;
        const size_t max_index_digits = std::to_string(nc3-1).size();
        if( deriv_agg_field_prefix->size() + max_index_digits + 1 > FIELD_NAME_MAX_LEN )
        {
          fatal_error() << "compute_descriptor_pod: deriv_agg_field_prefix '"<<*deriv_agg_field_prefix<<"' is too long -- "
                        <<"prefix ("<<deriv_agg_field_prefix->size()<<" chars) + largest index ("<<max_index_digits<<" digits) "
                        <<"+ null terminator must fit in "<<FIELD_NAME_MAX_LEN<<" characters (onika::soatl::FieldId's fixed name buffer)" << std::endl;
        }
        deriv_agg_ptrs.resize( nc3 );
        for( size_t k=0; k<nc3; k++ )
        {
          double * const ptr = grid->flat_array_data( field::mk_generic_real( *deriv_agg_field_prefix + std::to_string(k) ) );
          std::fill_n( ptr, total_particles, 0.0 );
          deriv_agg_ptrs[k] = ptr;
        }
      }

      // flat atom index = cell_particle_offset[cell] + particle, the index of pod_descriptors and of the fields
      const int nth = omp_get_max_threads();
      mlip_utils::BondsView bv;
      mlip_utils::OutputsView out;
      const mlip_utils::OnikaLauncher<ComputeDescriptorPod> pec{ this };
      const bool gpu = onika::parallel::functor_gpu_support_v< mlip_pod::pod_onika::BasisFunctor<false> > && pec.gpu();
      if( gpu ) mlip_utils::gather_bonds_gpu( *grid, *chunk_neighbors, *domain, ctx.type_map, T.ne, T.rcut, false, ctx.flat, bv, out, pec );
      else mlip_utils::gather_bonds( *grid, *chunk_neighbors, *domain, ctx.type_map, T.rcut, false, ctx.flat, bv, out, nth );
      mlip_pod::pod_onika_descriptors( T, ctx.buf, bv, pod_descriptors->data(), *compute_derivative ? deriv_agg_ptrs.data() : nullptr, gpu, ctx.mem_gb, pec );
    }
  };

  template<class GridT> using ComputeDescriptorPodTmpl = ComputeDescriptorPod<GridT>;

  ONIKA_AUTORUN_INIT(compute_descriptor_pod)
  {
    OperatorNodeFactory::instance()->register_factory("compute_descriptor_pod", make_grid_variant_operator<ComputeDescriptorPodTmpl>);
  }
}

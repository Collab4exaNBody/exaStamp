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

/*
 * prefetch_cells_to_gpu : sends the particle cells to the GPU in bulk, between the CPU passes of the neighbor list rebuild
 * and its first GPU kernel, the packing of the ghosts.
 *
 * On a discrete GPU whose managed memory migrates (A100), move_particles_opt and ghost_comm_scheme_prealloc read and write
 * the cells on the CPU, so their pages go to host memory, and the ghost packing brings them back one GPU page fault at a time.
 * SW, 2M atoms, one A100: 156 ms per rebuild for 420 MB, where the link would allow about 17 ms.
 *
 * Needs the memory pool of onika (configuration.onika.gpu_memory: pool): see GpuPrefetchList::prefetch.
 * Off by default. No effect without GPU, nor with unified memory (GH200, MI300A), where the CPU does not move the pages.
 */

#include <onika/scg/operator.h>
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <onika/log.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_context.h>
#include <onika/memory/allocator.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/grid.h>

#include <exaStamp/gpu_prefetch.h>

namespace exaStamp
{
  using namespace exanb;

  template<class GridT>
  class PrefetchCellsToGpu : public OperatorNode
  {
    ADD_SLOT( GridT , grid   , INPUT_OUTPUT );
    ADD_SLOT( bool  , enable , INPUT , false , DocString{"send the particle cells to the GPU in bulk (managed memory of a discrete GPU only)"} );

    GpuPrefetchList m_list;
    bool m_warned = false;

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(Sends the particle cells to the GPU in bulk, instead of page by page on GPU faults in the next kernel. For discrete GPUs
with managed memory, after operators that read or write the particles on the CPU. No effect without GPU or with unified memory.)EOF";
    }

    inline void execute() override final
    {
      const bool gpu_enabled = ( global_cuda_ctx() != nullptr ) ? global_cuda_ctx()->has_devices() : false;
      if( ! *enable || ! gpu_enabled || onika::memory::GenericHostAllocator::unified_memory() ) return;
      m_list.add_cells( grid->cells() , grid->number_of_cells() );
      const auto st = m_list.prefetch();
      ldbg << "prefetch_cells_to_gpu: " << st.bytes/1048576 << " MiB in " << st.ms << " ms (" << st.calls << " calls, " << st.skipped << " allocations left to page faults)" << std::endl;
      if( st.skipped > 0 && ! m_warned )
      {
        m_warned = true;
        lout << "prefetch_cells_to_gpu: " << st.skipped << " of " << grid->number_of_cells() << " cells not sent, use the memory pool of onika: 'configuration: { onika: { gpu_memory: pool } }'" << std::endl;
      }
    }
  };

  ONIKA_AUTORUN_INIT(prefetch_cells_to_gpu)
  {
    OperatorNodeFactory::instance()->register_factory( "prefetch_cells_to_gpu", make_grid_variant_operator< PrefetchCellsToGpu > );
  }

}

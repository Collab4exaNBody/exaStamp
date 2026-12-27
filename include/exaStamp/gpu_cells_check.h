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

#pragma once

/*
 * Tells if the storage of cells can be read by GPU kernels. Some readers (read_xyz_file_with_xform, ...) create the first
 * particles in plain host memory: the cells stay there until the first migration, and a kernel must not read them before.
 *
 * The kind of memory is written at the end of each allocation. Reading it for every cell would bring the pages of all the
 * cells back to the host, which is what the GPU rebuild avoids: only the storages that changed since the last call are read.
 */

#include <vector>
#include <cstddef>

namespace exaStamp
{
  struct GpuCellsCheck
  {
    std::vector<const void*> m_checked;   // per cell: last storage found readable by the GPU

    // begin: before the first call to addressable() for this state of the grid
    inline void begin( size_t n_cells ) { if( m_checked.size() != n_cells ) m_checked.assign( n_cells , nullptr ); }

    template<class CellT, class AllocT>
    inline bool addressable( const CellT * cells , size_t c , const AllocT& alloc )
    {
      if( cells[c].capacity() == 0 ) return true;
      const void * p = cells[c].storage_ptr();
      if( p == m_checked[c] ) return true;
      if( ! cells[c].is_gpu_addressable( alloc ) ) return false;
      m_checked[c] = p;
      return true;
    }

    template<class CellT, class AllocT>
    inline bool all_addressable( const CellT * cells , size_t n_cells , const AllocT& alloc )
    {
      begin( n_cells );
      for(size_t c=0;c<n_cells;c++) if( ! addressable( cells , c , alloc ) ) return false;
      return true;
    }
  };
}

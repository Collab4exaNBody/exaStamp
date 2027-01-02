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

#include <exanb/core/grid.h>
#include <exanb/core/domain.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <exanb/compute/compute_cell_particles.h>
#include <exaStamp/particle_species/particle_specie.h>
#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <onika/log.h>
#include <onika/cpp_utils.h>
#include <onika/flat_tuple.h>
#include <onika/cuda/cuda.h>
#include <onika/cuda/cuda_context.h>
#include <onika/parallel/parallel_for.h>
#include <mpi.h>
#include <omp.h>
#include <algorithm>
#include <climits>
#include <limits>
#include <vector>

#include <exaStamp/potential/coulombic/pppm.h>
#include <exaStamp/potential/coulombic/pppm_influence.h>
#include <exaStamp/potential/coulombic/pppm_particle_mesh.h>
#include <exaStamp/potential/coulombic/pppm_mesh_func.h>
#include <exaStamp/potential/coulombic/pppm_fft.h>

namespace exaStamp
{
inline namespace coulombic_ewald
{
  using namespace exanb;

  template<
    class GridT,
    class = AssertGridHasFields< GridT, field::_ep ,field::_fx ,field::_fy ,field::_fz >
    >
  class PPPMLongRangePC : public OperatorNode
  {
    // ========= I/O slots =======================
    ADD_SLOT( PPPMParameters  , pppm_config          , INPUT , OPTIONAL );
    ADD_SLOT( GridT           , grid                 , INPUT_OUTPUT );
    ADD_SLOT( Domain          , domain               , INPUT , REQUIRED );
    ADD_SLOT( double          , rcut_max             , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( ParticleSpecies , species              , INPUT , REQUIRED );
    ADD_SLOT( bool            , per_atom_charge      , INPUT , true , DocString{"read charges from per particle charge field instead of species charges"} );
    ADD_SLOT( MPI_Comm        , mpi                  , INPUT );
    ADD_SLOT( bool            , trigger_thermo_state , INPUT , OPTIONAL );
    ADD_SLOT( bool            , gpu_aware_mpi        , INPUT , false , DocString{"several GPUs, distributed mesh: mesh points are exchanged from GPU memory. Needs a GPU-aware MPI"} );
    ADD_SLOT( bool            , per_atom_virial      , INPUT , true , DocString{"false: only the total virial is computed, 3 FFTs instead of 6 when the pressure is needed (NPT: every step). Each particle gets the same share of it: right pressure, but do not output per particle stresses"} );

    // mesh work buffers, kept between time steps (replicated mesh)
    PPPMArray<double> m_density;
    PPPMArray<double> m_thread_density; // CPU, several OpenMP threads : one mesh (or brick) per thread
    PPPMArray<Complexd> m_kmesh; // rho(k), then V(k)
    PPPMArray<Complexd> m_gradient; // ik : 2 complex meshes, gradient of the potential (x,y) , (z,potential) ; ad : potential
    PPPMArray<Complexd> m_virial;   // 3 complex meshes : (xx,yy) , (zz,xy) , (xz,yz)
    PPPMArray<double> m_slab_sum; // slab correction : sum q.z , sum q.z^2
    PPPMFFT m_fft;
    bool m_gpu = false;

    // distributed mesh (see PPPMDecomposition) : local brick of the particles' stencils, z slab of the real space mesh,
    // local rows of the reciprocal space mesh, and index maps of the exchanges between them
    static constexpr int BRICK_PAD = 1; // brick margin (mesh points) : maps are rebuilt only when particles leave it
    PPPMDistFFT m_dfft;
    PPPMArray<int> m_bounds;            // min[3] , max[3] of the mesh indices of the local particles' stencils
    PPPMArray<int> m_krow_partner;      // copy of PPPMParameters::krow_partner
    std::vector<int> m_all_bricks;      // lo[3],dims[3] of every rank's brick, as the brick maps were built for
    int m_brick_lo[3] = {0,0,0}, m_brick_dims[3] = {0,0,0};
    size_t m_brick_n = 0;
    PPPMArray<double> m_brick_density;
    PPPMArray<Complexd> m_brick_mesh;  // 5 bricks : the 2 of m_gradient , virial pairs
    PPPMArray<double> m_slab_density;
    PPPMArray<Complexd> m_slab_mesh;   // 3 slabs : FFT work, then backward outputs
    PPPMArray<Complexd> m_kmesh_local;       // rho(k), then V(k), local rows
    PPPMArray<Complexd> m_kout;        // 3 local reciprocal meshes, backward inputs
    PPPMArray<size_t> m_t_slab_idx, m_t_k_idx;     // slab <-> rows transpose, grouped by peer
    std::vector<size_t> m_t_slab_cnt, m_t_k_cnt;
    PPPMArray<size_t> m_b_brick_idx, m_b_slab_idx; // brick <-> slab exchanges, grouped by peer
    std::vector<size_t> m_b_brick_cnt, m_b_slab_cnt;
    int m_tmaps_key[5] = { -1, -1, -1, -1, -1 }; // nx,ny,nz,nprocs,rank the transpose maps were built for
    PPPMMessageBuffer m_sendbuf, m_recvbuf;

    // diff ik : influence function and k vectors of the local k points, for the cell and mesh of m_influence_key
    PPPMArray<double> m_influence, m_kvec_x, m_kvec_y, m_kvec_z;
    std::vector<double> m_influence_key;
    PPPMArray<double> m_virial_sums[2];

    // per mesh point loop : GPU (one thread per point) when the FFT runs there, OpenMP otherwise
    template<class FuncT>
    inline void mesh_for( size_t n, const FuncT& func )
    {
      if( n == 0 ) return;
      onika::parallel::ParallelForOptions opts;
      opts.enable_gpu = m_gpu;
      onika::parallel::parallel_for( n , func , parallel_execution_context() , opts );
    }

    inline PPPMPairFactorFunc pair_factor( const PPPMParameters& p, PPPMBackwardKind kind, bool with_potential, const Complexd* potential, Complexd* const out[] ) const
    {
      const int nout = ( kind == PPPMBackwardKind::POTENTIAL ) ? 1 : ( ( kind == PPPMBackwardKind::FIELD ) ? 2 : 3 );
      PPPMPairFactorFunc func = {};
      func.potential = potential;
      for( int q = 0 ; q < nout ; q++ ) func.out[q] = out[q];
      const bool ad = p.diff_ad;
      func.kvec_x = ad ? p.kvec_x.data() : m_kvec_x.data(); func.kvec_y = ad ? p.kvec_y.data() : m_kvec_y.data(); func.kvec_z = ad ? p.kvec_z.data() : m_kvec_z.data();
      func.g_ewald = p.g_ewald;
      func.kind = kind;
      func.with_potential = with_potential;
      func.nx = p.nx; func.ny = p.ny; func.nz = p.nz;
      func.m_rows = ! m_gpu;
      if( p.dec.distributed ) func.krow_partner = m_krow_partner.data();
      return func;
    }

    // diff ik : influence function and k vectors, when the cell or the mesh changed
    inline void update_influence( const PPPMParameters& p )
    {
      const size_t nk = p.nk_local();
      const Mat3d & H = p.cell;
      const std::vector<double> key = { H.m11, H.m12, H.m13, H.m21, H.m22, H.m23, H.m31, H.m32, H.m33, p.g_ewald, p.slab_scale, double(p.order),
                                        double(p.nx), double(p.ny), double(p.nz), double(p.dec.nprocs), double(p.dec.rank), double(m_gpu) };
      if( key == m_influence_key && m_influence.size() == nk ) return;
      m_influence_key = key;
      for( auto * a : { &m_influence , &m_kvec_x , &m_kvec_y , &m_kvec_z } ) a->resize( nk , m_gpu );
      PPPMInfluenceFunc func( p );
      func.influence = m_influence.data(); func.kvec_x = m_kvec_x.data(); func.kvec_y = m_kvec_y.data(); func.kvec_z = m_kvec_z.data();
      if( p.dec.distributed ) func.krows = p.krows.data();
      mesh_for( nk , func );
    }

    // virial of this rank's k points, from rho(k) : sum over the particles of what the per particle virial meshes give (without COULOMB_CONSTANT/2)
    inline void virial_sum( const PPPMParameters& p, const Complexd* rho, double sums[6] )
    {
      const size_t nk = p.nk_local();
      const size_t n1 = PPPMVirialSumFunc::threads( nk ), n2 = PPPMVirialSumFunc::threads( n1 );
      m_virial_sums[0].resize( 6*n1 , m_gpu ); m_virial_sums[1].resize( 6*n2 , m_gpu );
      PPPMVirialSumFunc func = {};
      func.rho = rho; func.influence = p.diff_ad ? p.influence.data() : m_influence.data();
      func.kvec_x = p.diff_ad ? p.kvec_x.data() : m_kvec_x.data(); func.kvec_y = p.diff_ad ? p.kvec_y.data() : m_kvec_y.data(); func.kvec_z = p.diff_ad ? p.kvec_z.data() : m_kvec_z.data();
      func.g_ewald = p.g_ewald; func.n = nk; func.strided = m_gpu; func.dst = m_virial_sums[0].data();
      mesh_for( n1 , func );
      func.rho = nullptr; func.src = m_virial_sums[0].data(); func.dst = m_virial_sums[1].data(); func.n = n1;
      mesh_for( n2 , func );
      std::vector<double> h( 6*n2 );
      m_virial_sums[1].copy_to_host( h.data() );
      const double mesh_size = p.mesh_size(), scale = p.volume / ( mesh_size * mesh_size );   // 1/N of V(k), 1/inv_mesh_volume of the density
      for( int q = 0 ; q < 6 ; q++ ) { sums[q] = 0.0; for( size_t i = 0 ; i < n2 ; i++ ) sums[q] += h[6*i+q]; sums[q] *= scale; }
    }

    static inline int backward_count( PPPMBackwardKind kind ) { return ( kind == PPPMBackwardKind::POTENTIAL ) ? 1 : ( ( kind == PPPMBackwardKind::FIELD ) ? 2 : 3 ); }

    // backward FFTs of the FIELD (2 meshes out), POTENTIAL (1) or VIRIAL (3) pairs, see PPPMPairFactorFunc
    inline void backward_pairs( const PPPMParameters& p, PPPMBackwardKind kind, bool with_potential, Complexd* const out[] )
    {
      const int nout = backward_count( kind );
      const PPPMPairFactorFunc func = pair_factor( p , kind , with_potential , m_kmesh.data() , out );
      mesh_for( func.m_rows ? size_t(p.ny) * p.nz : p.mesh_size() , func );
      for( int q = 0 ; q < nout ; q++ ) m_fft.backward( out[q] );
      m_fft.sync();
    }

    // ------------------------------- distributed mesh -------------------------------

    // exchange of points made of dpp doubles each, counts given in points per peer. This rank's own points are
    // not exchanged (copied directly, see move_real_add / move_complex) : their place in the buffers is left unused.
    inline void exchange( const double* send, const std::vector<size_t>& scnt, double* recv, const std::vector<size_t>& rcnt, int dpp, int rank )
    {
      static constexpr int TAG = 7321;
      const int P = scnt.size();
      std::vector<MPI_Request> req;
      req.reserve( 2*P );
      size_t so = 0, ro = 0;
      for( int r = 0 ; r < P ; r++ )
      {
        const size_t n = rcnt[r] * dpp;
        if( n > size_t(INT_MAX) || scnt[r] * dpp > size_t(INT_MAX) ) fatal_error() << "coulombic_pppm : MPI message too large" << std::endl;
        if( r != rank && n > 0 ) { req.emplace_back(); MPI_Irecv( recv + ro , int(n) , MPI_DOUBLE , r , TAG , *mpi , & req.back() ); }
        ro += n;
      }
      for( int r = 0 ; r < P ; r++ )
      {
        const size_t n = scnt[r] * dpp;
        if( r != rank && n > 0 ) { req.emplace_back(); MPI_Isend( send + so , int(n) , MPI_DOUBLE , r , TAG , *mpi , & req.back() ); }
        so += n;
      }
      MPI_Waitall( req.size() , req.data() , MPI_STATUSES_IGNORE );
    }

    static inline size_t total( const std::vector<size_t>& c ) { size_t t = 0; for( auto x : c ) t += x; return t; }
    static inline size_t offset( const std::vector<size_t>& c, int rank ) { size_t t = 0; for( int r = 0 ; r < rank ; r++ ) t += c[r]; return t; }

    // real mesh points sidx (grouped by destination rank, counts scnt) of src added to points didx (grouped by source
    // rank, counts rcnt) of dst. Own points are added directly ; the send and receive maps list them in the same order.
    inline void move_real_add( const double* src, const size_t* sidx, const std::vector<size_t>& scnt,
                               double* dst, const size_t* didx, const std::vector<size_t>& rcnt, int rank )
    {
      const size_t ns = total( scnt ), nr = total( rcnt ), own = scnt[rank];
      const size_t so = offset( scnt , rank ), ro = offset( rcnt , rank );
      mesh_for( own , PPPMCopyAddRealFunc{ src , sidx + so , dst , didx + ro } );
      if( ns == own && nr == own ) return;
      resize_buffers( ns , nr );
      mesh_for( ns - own , PPPMPackRealFunc{ src , sidx , m_sendbuf.data() , so , own } );
      m_sendbuf.copy_to_mpi( ns , so , own );
      exchange( m_sendbuf.mpi_data() , scnt , m_recvbuf.mpi_data() , rcnt , 1 , rank );
      m_recvbuf.copy_from_mpi( nr , ro , own );
      mesh_for( nr - own , PPPMUnpackAddRealFunc{ dst , didx , m_recvbuf.data() , ro , own } );
    }

    // same for K complex meshes, destination points overwritten
    inline void move_complex( int K, const Complexd* const src[], const size_t* sidx, const std::vector<size_t>& scnt,
                              Complexd* const dst[], const size_t* didx, const std::vector<size_t>& rcnt, int rank )
    {
      const size_t ns = total( scnt ), nr = total( rcnt ), own = scnt[rank];
      const size_t so = offset( scnt , rank ), ro = offset( rcnt , rank );
      PPPMCopyComplexFunc copy = {}; copy.K = K; copy.sidx = sidx + so; copy.didx = didx + ro;
      for( int q = 0 ; q < K ; q++ ) { copy.src[q] = src[q]; copy.dst[q] = dst[q]; }
      mesh_for( own , copy );
      if( ns == own && nr == own ) return;
      resize_buffers( 2*K*ns , 2*K*nr );
      PPPMPackComplexFunc pack = {}; pack.K = K; pack.idx = sidx; pack.buf = reinterpret_cast<Complexd*>( m_sendbuf.data() ); pack.skip_lo = so; pack.skip_n = own;
      for( int q = 0 ; q < K ; q++ ) pack.src[q] = src[q];
      mesh_for( ns - own , pack );
      m_sendbuf.copy_to_mpi( 2*K*ns , 2*K*so , 2*K*own );
      exchange( m_sendbuf.mpi_data() , scnt , m_recvbuf.mpi_data() , rcnt , 2*K , rank );
      m_recvbuf.copy_from_mpi( 2*K*nr , 2*K*ro , 2*K*own );
      PPPMUnpackComplexFunc unpack = {}; unpack.K = K; unpack.idx = didx; unpack.buf = reinterpret_cast<const Complexd*>( m_recvbuf.data() ); unpack.skip_lo = ro; unpack.skip_n = own;
      for( int q = 0 ; q < K ; q++ ) unpack.dst[q] = dst[q];
      mesh_for( nr - own , unpack );
    }

    inline void resize_buffers( size_t send_doubles, size_t recv_doubles )
    {
      m_sendbuf.resize( send_doubles , m_gpu , *gpu_aware_mpi );
      m_recvbuf.resize( recv_doubles , m_gpu , *gpu_aware_mpi );
    }

    // z slab (index ((z-z0)*ny+y)*nx+x) <-> local rows (index (l*nx+x)*nz+z) : points this rank sends to / receives from each peer
    inline void build_transpose_maps( const PPPMParameters& p )
    {
      const auto& d = p.dec;
      const int key[5] = { p.nx , p.ny , p.nz , d.nprocs , d.rank };
      if( std::equal( key , key+5 , m_tmaps_key ) ) return;
      std::copy( key , key+5 , m_tmaps_key );
      m_krow_partner.resize( p.krow_partner.size() , m_gpu ); m_krow_partner.copy_from_host( p.krow_partner.data() );
      const int nx = p.nx, ny = p.ny, nz = p.nz, P = d.nprocs;
      const int z0 = d.z0(), nzl = d.nzl(), nyl = d.nyl();
      m_t_slab_cnt.assign( P , 0 ); m_t_k_cnt.assign( P , 0 );
      std::vector<size_t> sidx, kidx;
      for( int s = 0 ; s < P ; s++ )
      {
        const int* rows = d.rows(s);
        for( int i = 0 ; i < d.nyl(s) ; i++ )
          for( int z = 0 ; z < nzl ; z++ )
            for( int x = 0 ; x < nx ; x++ ) sidx.push_back( ( size_t(z) * ny + rows[i] ) * nx + x );
        m_t_slab_cnt[s] = size_t( d.nyl(s) ) * nzl * nx;
      }
      for( int t = 0 ; t < P ; t++ )
      {
        for( int l = 0 ; l < nyl ; l++ )
          for( int z = d.zlo[t] ; z < d.zlo[t+1] ; z++ )
            for( int x = 0 ; x < nx ; x++ ) kidx.push_back( ( size_t(l) * nx + x ) * nz + z );
        m_t_k_cnt[t] = size_t( nyl ) * d.nzl(t) * nx;
      }
      m_t_slab_idx.resize( sidx.size() , m_gpu ); m_t_slab_idx.copy_from_host( sidx.data() );
      m_t_k_idx.resize( kidx.size() , m_gpu ); m_t_k_idx.copy_from_host( kidx.data() );
      ldbg << "coulombic_pppm : transpose maps, slab "<< z0 <<"+"<< nzl <<" planes, "<< nyl <<" rows" << std::endl;
    }

    // local brick (unwrapped indices) <-> z slabs of the owners of its planes
    inline void build_brick_maps( const PPPMParameters& p )
    {
      const auto& d = p.dec;
      const int nx = p.nx, ny = p.ny, nz = p.nz, P = d.nprocs;
      const int z0 = d.z0(), z1 = d.z0() + d.nzl();
      const int* b = m_all_bricks.data() + 6*d.rank;
      m_b_brick_cnt.assign( P , 0 ); m_b_slab_cnt.assign( P , 0 );
      std::vector<size_t> bidx, sidx;
      for( int s = 0 ; s < P ; s++ )
      {
        const size_t before = bidx.size();
        for( int bz = 0 ; bz < b[5] ; bz++ )
        {
          if( d.z_owner( pppm_wrap( b[2] + bz , nz ) ) != s ) continue;
          for( int by = 0 ; by < b[4] ; by++ )
            for( int bx = 0 ; bx < b[3] ; bx++ ) bidx.push_back( ( size_t(bz) * b[4] + by ) * b[3] + bx );
        }
        m_b_brick_cnt[s] = bidx.size() - before;
      }
      for( int t = 0 ; t < P ; t++ )
      {
        const int* bt = m_all_bricks.data() + 6*t;
        const size_t before = sidx.size();
        for( int bz = 0 ; bz < bt[5] ; bz++ )
        {
          const int wz = pppm_wrap( bt[2] + bz , nz );
          if( wz < z0 || wz >= z1 ) continue;
          for( int by = 0 ; by < bt[4] ; by++ )
          {
            const int wy = pppm_wrap( bt[1] + by , ny );
            for( int bx = 0 ; bx < bt[3] ; bx++ ) sidx.push_back( ( size_t(wz - z0) * ny + wy ) * nx + pppm_wrap( bt[0] + bx , nx ) );
          }
        }
        m_b_slab_cnt[t] = sidx.size() - before;
      }
      m_b_brick_idx.resize( bidx.size() , m_gpu ); m_b_brick_idx.copy_from_host( bidx.data() );
      m_b_slab_idx.resize( sidx.size() , m_gpu ); m_b_slab_idx.copy_from_host( sidx.data() );
      ldbg << "coulombic_pppm : brick maps, brick "<<b[0]<<","<<b[1]<<","<<b[2]<<" + "<<b[3]<<"x"<<b[4]<<"x"<<b[5]
           <<", "<< bidx.size() <<" points sent, "<< sidx.size() <<" received" << std::endl;
    }

    // backward chain of the distributed mesh : pair factor on local rows, z FFTs, transpose to slabs, xy FFTs, slab ->
    // bricks. Outputs nout complex bricks.
    inline void backward_pairs_distributed( const PPPMParameters& p, PPPMBackwardKind kind, bool with_potential, Complexd* const brick_out[] )
    {
      const auto& d = p.dec;
      const int nout = backward_count( kind );
      const size_t nk = p.nk_local();
      const size_t nslab = size_t( d.nzl() ) * p.ny * p.nx;
      Complexd* kout[3] = { m_kout.data() , m_kout.data() + nk , m_kout.data() + 2*nk };
      Complexd* slab_out[3] = { m_slab_mesh.data() , m_slab_mesh.data() + nslab , m_slab_mesh.data() + 2*nslab };

      const PPPMPairFactorFunc func = pair_factor( p , kind , with_potential , m_kmesh_local.data() , kout );
      mesh_for( func.m_rows ? size_t( d.nyl() ) * p.nx : nk , func );
      for( int q = 0 ; q < nout ; q++ ) m_dfft.columns( kout[q] , false );
      m_dfft.sync();

      // rows -> slabs
      move_complex( nout , kout , m_t_k_idx.data() , m_t_k_cnt , slab_out , m_t_slab_idx.data() , m_t_slab_cnt , d.rank );
      for( int q = 0 ; q < nout ; q++ ) m_dfft.planes( slab_out[q] , false );
      m_dfft.sync();

      // slabs -> bricks
      move_complex( nout , slab_out , m_b_slab_idx.data() , m_b_slab_cnt , brick_out , m_b_brick_idx.data() , m_b_brick_cnt , d.rank );
    }

  public:
    inline void execute () override final
    {
      const bool log_energy = trigger_thermo_state.has_value() ? *trigger_thermo_state : false;

      if( ! pppm_config.has_value() )
      {
        ldbg << "pppm_config not set, skip coulombic_pppm" << std::endl;
        return;
      }
      const auto & p = *pppm_config;
      *rcut_max = std::max( *rcut_max , p.radius );

      if( grid->number_of_cells() == 0 ) return;

      const Mat3d cell = ewald_cell_matrix( domain->xform() , domain->bounds_size() );
      if( p.volume == 0.0 || ! ewald_same_cell( cell , p.cell ) )
      {
        fatal_error() << "coulombic_pppm : domain cell "<<cell<<" differs from the one PPPM was set up for "
                      << p.cell << ". Call coulombic_pppm_init before force computation when the cell changes." << std::endl;
      }

      int nprocs = 1, rank = 0;
      MPI_Comm_size( *mpi , &nprocs );
      MPI_Comm_rank( *mpi , &rank );
      const bool distributed = p.dec.distributed;
      if( distributed && ( p.dec.nprocs != nprocs || p.dec.rank != rank ) )
      {
        fatal_error() << "coulombic_pppm : mesh decomposition was built for "<<p.dec.nprocs<<" ranks, running on "<<nprocs << std::endl;
      }

      // GPU path when a device is available : particle kernels, mesh loops and cuFFT all run there (unified memory)
      const bool gpu_available = ( global_cuda_ctx() != nullptr ) && global_cuda_ctx()->has_devices() && PPPMFFT::gpu_support();
      void* stream = nullptr;
#     if defined(EXASTAMP_PPPM_CUFFT) || defined(EXASTAMP_PPPM_HIPFFT)
      if( gpu_available ) stream = global_cuda_ctx()->getThreadStream(0);
#     endif
      m_gpu = gpu_available;
      // virial: only if the grid has the field
      static constexpr bool has_virial_field = GridHasField<GridT,field::_virial>::value;
      const bool atom_virial = log_energy && has_virial_field && *per_atom_virial;
      const bool total_virial = log_energy && has_virial_field && ! *per_atom_virial;

      const size_t mesh_size = p.mesh_size();
      const size_t nk = p.nk_local();
      const size_t nslab = distributed ? size_t( p.dec.nzl() ) * p.ny * p.nx : 0;
      if( ! distributed )
      {
        if( m_density.size() != mesh_size )
        {
          m_density.resize( mesh_size , m_gpu );
          m_kmesh.resize( mesh_size , m_gpu );
          m_gradient.resize( 2*mesh_size , m_gpu );
        }
        m_fft.resize( p.nx , p.ny , p.nz , gpu_available , stream );
        if( atom_virial && m_virial.size() != 3*mesh_size ) m_virial.resize( 3*mesh_size , m_gpu );
      }
      else
      {
        if( m_slab_density.size() != nslab ) { m_slab_density.resize( nslab , m_gpu ); m_slab_mesh.resize( 3*nslab , m_gpu ); }
        if( m_kmesh_local.size() != nk ) { m_kmesh_local.resize( nk , m_gpu ); m_kout.resize( 3*nk , m_gpu ); }
        m_dfft.resize( p.nx , p.ny , p.nz , p.dec.nzl() , p.dec.nyl() * p.nx , gpu_available , stream );
        build_transpose_maps( p );
      }

      if( ! p.diff_ad ) update_influence( p );
      const double * influence = p.diff_ad ? p.influence.data() : m_influence.data();
      double virial_k[6] = { 0.,0.,0.,0.,0.,0. };

      ReadOnlyPPPMParameters ro( p , domain->bounds().bmin , domain->bounds_size() );

      auto rx = grid->field_accessor( field::rx );
      auto ry = grid->field_accessor( field::ry );
      auto rz = grid->field_accessor( field::rz );
      auto fx = grid->field_accessor( field::fx );
      auto fy = grid->field_accessor( field::fy );
      auto fz = grid->field_accessor( field::fz );
      auto ep = grid->field_accessor( field::ep );

      auto compute_with_charges = [&]( auto per_atom_charge_tag , auto charge_or_type )
      {
        static constexpr bool PerAtomCharge = decltype(per_atom_charge_tag)::value;

        // 0. slab correction : total dipole along z, needed by the force pass
        if( ro.slab )
        {
          double sums[2] = { 0.0 , 0.0 };
          m_slab_sum.resize( 2 , m_gpu );
          m_slab_sum.copy_from_host( sums );
          PPPMSlabDipoleFunc<PerAtomCharge> dipole_func = { *species , m_slab_sum.data() , ro.slab_z_scale };
          compute_cell_particles( *grid , false , dipole_func , onika::make_flat_tuple(rz,charge_or_type) , parallel_execution_context() );
          m_slab_sum.copy_to_host( sums );
          if( nprocs > 1 ) MPI_Allreduce( MPI_IN_PLACE , sums , 2 , MPI_DOUBLE , MPI_SUM , *mpi );
          ro.dipole = sums[0];
          ro.dipole_z2 = sums[1];
        }

        // distributed : brick of the local particles' stencils (padded, kept while particles stay inside), shared with all ranks
        if( distributed )
        {
          int bounds[6];
          for( int i = 0 ; i < 3 ; i++ ) { bounds[i] = std::numeric_limits<int>::max(); bounds[3+i] = std::numeric_limits<int>::min(); }
          m_bounds.resize( 6 , m_gpu );
          m_bounds.copy_from_host( bounds );
          PPPMBrickBoundsFunc bounds_func = { ro , m_bounds.data() };
          compute_cell_particles( *grid , false , bounds_func , onika::make_flat_tuple(rx,ry,rz,charge_or_type) , parallel_execution_context() );
          m_bounds.copy_to_host( bounds );
          int brick[6] = { 0, 0, 0, 0, 0, 0 };
          if( bounds[0] <= bounds[3] )
          {
            // a direction where the padded stencils span the whole mesh is the whole periodic mesh (lo 0, wrapped
            // indices) : no mesh point is held twice
            const int n[3] = { int(p.nx) , int(p.ny) , int(p.nz) };
            bool inside = m_brick_n > 0;
            for( int i = 0 ; i < 3 ; i++ )
              if( m_brick_dims[i] != n[i] ) inside = inside && bounds[i] >= m_brick_lo[i] && bounds[3+i] < m_brick_lo[i] + m_brick_dims[i];
            for( int i = 0 ; i < 3 ; i++ )
            {
              const int len = bounds[3+i] - bounds[i] + 1 + 2*BRICK_PAD;
              if( inside )         { brick[i] = m_brick_lo[i]; brick[3+i] = m_brick_dims[i]; }
              else if( len >= n[i] ) { brick[i] = 0; brick[3+i] = n[i]; }
              else                 { brick[i] = bounds[i] - BRICK_PAD; brick[3+i] = len; }
            }
          }
          std::vector<int> all( 6*nprocs );
          MPI_Allgather( brick , 6 , MPI_INT , all.data() , 6 , MPI_INT , *mpi );
          for( int i = 0 ; i < 3 ; i++ ) { m_brick_lo[i] = brick[i]; m_brick_dims[i] = brick[3+i]; }
          m_brick_n = size_t( brick[3] ) * brick[4] * brick[5];
          if( all != m_all_bricks )
          {
            m_all_bricks = all;
            build_brick_maps( p );
          }
          if( m_brick_density.size() != m_brick_n ) { m_brick_density.resize( m_brick_n , m_gpu ); m_brick_mesh.resize( 5*m_brick_n , m_gpu ); }
          ro.set_brick( m_brick_lo , m_brick_dims );
        }

        // 1. charge density of local particles : replicated, whole mesh summed over all ranks ; distributed, local brick
        const size_t nmesh = distributed ? m_brick_n : mesh_size;
        double * __restrict__ density = distributed ? m_brick_density.data() : m_density.data();
        const int nthreads = m_gpu ? 0 : omp_get_max_threads();
        double * thread_density = nullptr;
        if( nthreads > 1 )
        {
          if( m_thread_density.size() != nthreads * nmesh ) m_thread_density.resize( nthreads * nmesh , false );
          thread_density = m_thread_density.data();
          mesh_for( nthreads * nmesh , PPPMZeroFunc{ thread_density } );
        }
        else mesh_for( nmesh , PPPMZeroFunc{ density } );
        PPPMSpreadFunc<PerAtomCharge> spread_func = { ro , *species , density , thread_density , nthreads , nmesh };
        compute_cell_particles( *grid , false , spread_func , onika::make_flat_tuple(rx,ry,rz,charge_or_type) , parallel_execution_context() );
        if( nthreads > 1 ) mesh_for( nmesh , PPPMSumThreadMeshesFunc{ thread_density , density , nthreads , nmesh } );

        PPPMMeshes meshes = {};
        if( ! distributed )
        {
          if( nprocs > 1 )
          {
            // through plain host memory: with GPU-aware MPI, Cray MPICH fails on managed memory between two ranks of a node
            std::vector<double> sum( mesh_size );
            m_density.copy_to_host( sum.data() );
            MPI_Allreduce( MPI_IN_PLACE , sum.data() , static_cast<int>(mesh_size) , MPI_DOUBLE , MPI_SUM , *mpi );
            m_density.copy_from_host( sum.data() );
          }

          // 2. rho(k), then V(k) = G(k) rho(k) / N
          mesh_for( mesh_size , PPPMLoadDensityFunc{ density , m_kmesh.data() } );
          m_fft.forward( m_kmesh.data() );
          m_fft.sync();
          if( total_virial ) virial_sum( p , m_kmesh.data() , virial_k );
          mesh_for( mesh_size , PPPMApplyInfluenceFunc{ m_kmesh.data() , influence , 1.0 / double(mesh_size) } );

          // 3. gradient of the potential, i.k V(k) back to real space, and on energy steps the
          // potential and virial meshes, two real meshes per backward FFT
          // ad : the potential only, its gradient is taken on the particles
          if( p.diff_ad )
          {
            Complexd* const out[1] = { m_gradient.data() };
            meshes.potential = out[0];
            backward_pairs( p , PPPMBackwardKind::POTENTIAL , false , out );
          }
          else
          {
            Complexd* const out[2] = { m_gradient.data() , m_gradient.data() + mesh_size };
            meshes.grad_xy = out[0]; meshes.grad_z_pot = out[1];
            backward_pairs( p , PPPMBackwardKind::FIELD , log_energy , out );
          }
          if( atom_virial )
          {
            Complexd* const out[3] = { m_virial.data() , m_virial.data() + mesh_size , m_virial.data() + 2*mesh_size };
            for( int q = 0 ; q < 3 ; q++ ) meshes.virial[q] = out[q];
            backward_pairs( p , PPPMBackwardKind::VIRIAL , false , out );
          }
        }
        else
        {
          // 2. bricks -> z slabs (sum), rho(k) : xy FFTs, transpose to rows, z FFTs, V(k) = G(k) rho(k) / N
          mesh_for( nslab , PPPMZeroFunc{ m_slab_density.data() } );
          move_real_add( density , m_b_brick_idx.data() , m_b_brick_cnt , m_slab_density.data() , m_b_slab_idx.data() , m_b_slab_cnt , rank );
          Complexd* slab_work = m_slab_mesh.data();
          mesh_for( nslab , PPPMLoadDensityFunc{ m_slab_density.data() , slab_work } );
          m_dfft.planes( slab_work , true );
          m_dfft.sync();
          {
            const Complexd* const src[1] = { slab_work };
            Complexd* const dst[1] = { m_kmesh_local.data() };
            move_complex( 1 , src , m_t_slab_idx.data() , m_t_slab_cnt , dst , m_t_k_idx.data() , m_t_k_cnt , rank );
          }
          m_dfft.columns( m_kmesh_local.data() , true );
          m_dfft.sync();
          if( total_virial )
          {
            virial_sum( p , m_kmesh_local.data() , virial_k );
            MPI_Allreduce( MPI_IN_PLACE , virial_k , 6 , MPI_DOUBLE , MPI_SUM , *mpi );
          }
          mesh_for( nk , PPPMApplyInfluenceFunc{ m_kmesh_local.data() , influence , 1.0 / double(mesh_size) } );

          // 3. backward chains down to the bricks (same pairs as the replicated mesh)
          Complexd* b[5];
          for( int q = 0 ; q < 5 ; q++ ) b[q] = m_brick_mesh.data() + q*m_brick_n;
          if( p.diff_ad )
          {
            Complexd* const out[1] = { b[0] };
            meshes.potential = out[0];
            backward_pairs_distributed( p , PPPMBackwardKind::POTENTIAL , false , out );
          }
          else
          {
            Complexd* const out[2] = { b[0] , b[1] };
            meshes.grad_xy = out[0]; meshes.grad_z_pot = out[1];
            backward_pairs_distributed( p , PPPMBackwardKind::FIELD , log_energy , out );
          }
          if( atom_virial )
          {
            Complexd* const out[3] = { b[2] , b[3] , b[4] };
            for( int q = 0 ; q < 3 ; q++ ) meshes.virial[q] = out[q];
            backward_pairs_distributed( p , PPPMBackwardKind::VIRIAL , false , out );
          }
        }

        // 4. interpolate field (and energy, virial) back to local particles
        if( log_energy && ! has_virial_field )
        {
          PPPMForceFunc<PerAtomCharge,true,false> force_func = { ro , *species , meshes };
          compute_cell_particles( *grid , false , force_func , onika::make_flat_tuple(fx,fy,fz,ep,rx,ry,rz,charge_or_type) , parallel_execution_context() );
        }
        else if( log_energy )
        {
          if constexpr ( has_virial_field )
          {
            auto virial = grid->field_accessor( field::virial );
            if( total_virial )
            {
              // same share for each particle
              unsigned long long np = 0;
              const IJK dims = grid->dimension();
              const ssize_t gl = grid->ghost_layers();
#         pragma omp parallel for collapse(3) reduction(+:np)
              for( ssize_t kc = gl ; kc < dims.k-gl ; kc++ ) for( ssize_t jc = gl ; jc < dims.j-gl ; jc++ ) for( ssize_t ic = gl ; ic < dims.i-gl ; ic++ )
                np += grid->cell_number_of_particles( grid_ijk_to_index( dims , IJK{ic,jc,kc} ) );
              MPI_Allreduce( MPI_IN_PLACE , &np , 1 , MPI_UNSIGNED_LONG_LONG , MPI_SUM , *mpi );
              const double h = 0.5 * COULOMB_CONSTANT / double( std::max( np , 1ull ) );
              const double * v = virial_k;
              PPPMForceFunc<PerAtomCharge,true,false> force_func = { ro , *species , meshes ,
                Mat3d{ h*v[0] , h*v[3] , h*v[4] , h*v[3] , h*v[1] , h*v[5] , h*v[4] , h*v[5] , h*v[2] } };
              compute_cell_particles( *grid , false , force_func , onika::make_flat_tuple(fx,fy,fz,ep,virial,rx,ry,rz,charge_or_type) , parallel_execution_context() );
            }
            else
            {
              PPPMForceFunc<PerAtomCharge,true,true> force_func = { ro , *species , meshes };
              compute_cell_particles( *grid , false , force_func , onika::make_flat_tuple(fx,fy,fz,ep,virial,rx,ry,rz,charge_or_type) , parallel_execution_context() );
            }
          }
        }
        else
        {
          PPPMForceFunc<PerAtomCharge,false,false> force_func = { ro , *species , meshes };
          compute_cell_particles( *grid , false , force_func , onika::make_flat_tuple(fx,fy,fz,rx,ry,rz,charge_or_type) , parallel_execution_context() );
        }
      };

      if( *per_atom_charge ) compute_with_charges( std::true_type{}  , grid->field_accessor( field::charge ) );
      else                   compute_with_charges( std::false_type{} , grid->field_accessor( field::type ) );
    }

    inline std::string documentation() const override final
    {
      return R"EOF(
Reciprocal space part of PPPM long range coulomb (ik or ad differentiation), set up by coulombic_pppm_init.
Orthogonal and triclinic cells (ad : orthogonal only), with
optional slab correction (EW3DC, z non periodic). Use with coulombic_ewald_short_range for
the real space part. Computes forces, and when trigger_thermo_state is true, per particle energy (reciprocal + self +
neutralizing background) and, if the grid has a virial field, per particle reciprocal virial (per_atom_virial: false : the total only, twice as few FFTs).
Mesh decomposition (coulombic_pppm_init mesh_decomposition) : distributed (default, replicated path on a single rank), each rank spreads its particles on
a local brick, the mesh is split in z slabs for the xy FFTs and in y rows for the z FFTs (exchanges from GPU memory
with gpu_aware_mpi: true, else from host memory, the rank's own points copied directly) ; replicated, the whole mesh on every MPI rank (density summed with MPI_Allreduce,
every rank runs the full FFTs). When a GPU
is available, particle kernels, mesh loops and FFTs (cuFFT or hipFFT) run on the GPU ; otherwise on CPU with pocketfft.
)EOF";
    }
  };

  template<class GridT> using PPPMLongRangePCTmpl = PPPMLongRangePC<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(coulombic_pppm)
  {
    OperatorNodeFactory::instance()->register_factory( "coulombic_pppm" , make_grid_variant_operator<PPPMLongRangePCTmpl> );
  }

}
}

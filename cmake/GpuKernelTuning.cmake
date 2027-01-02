# GPU compile options for a plugin's HIP sources (exastamp_gpu_kernel_tuning(<plugin name>), after onika_add_plugin).
#
# Launch bound: onika is built without kernel bounds (ONIKA_CU_ENABLE_KERNEL_BOUNDS=0), so the compiler assumes up to
# 1024 threads per block and caps every kernel at 128 VGPRs on CDNA; heavy kernels then spill to scratch. Onika launches
# 1D kernels with at most ONIKA_CU_MAX_THREADS_PER_BLOCK (128) threads and 2D/3D ones with onika.gpu_block_dims
# (default 8x8x4 = 256), so a 256 bound holds for every launch of the default configuration (and smaller
# gpu_block_size / gpu_block_dims). An input that asks for more than 256 threads per block needs
# EXASTAMP_GPU_MAX_THREADS_PER_BLOCK raised (0: no bound).
#
# gfx90a (MI250X): without -munsafe-fp-atomics, FP64 atomic adds are compare-and-swap loops (gfx942 uses the hardware
# instruction anyway). The hardware atomics are exact on device-resident memory (hipMalloc, managed memory migrated to
# the GPU), not on fine-grained host memory.
set(EXASTAMP_GPU_MAX_THREADS_PER_BLOCK "256" CACHE STRING "launch bound (--gpu-max-threads-per-block) of the tuned GPU plugins, 0 for none")
option(EXASTAMP_GPU_HW_FP_ATOMICS "hardware FP64 atomics in the tuned GPU plugins on gfx90a (-munsafe-fp-atomics)" ON)

function(exastamp_gpu_kernel_tuning PluginName)
  set(lib "${${PluginName}_PLUGIN_LIB}")
  if(NOT lib OR NOT TARGET ${lib})
    return()
  endif()
  if(EXASTAMP_GPU_MAX_THREADS_PER_BLOCK GREATER 0)
    target_compile_options(${lib} PRIVATE $<$<COMPILE_LANGUAGE:HIP>:--gpu-max-threads-per-block=${EXASTAMP_GPU_MAX_THREADS_PER_BLOCK}>)
  endif()
  if(EXASTAMP_GPU_HW_FP_ATOMICS AND "${CMAKE_HIP_ARCHITECTURES}" MATCHES "gfx90a")
    target_compile_options(${lib} PRIVATE $<$<COMPILE_LANGUAGE:HIP>:-munsafe-fp-atomics>)
  endif()
endfunction()

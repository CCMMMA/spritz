# Optional dependencies of sprtzpp_core: NetCDF-C, MPI, OpenMP and CUDA.
#
# Every dependency is optional and independent.  Each helper attaches the
# dependency to ``target`` and records what was enabled in the
# ``SPRTZPP_WITH_*`` variables (parent scope), which the installed
# ``sprtzppConfig.cmake`` uses to re-find the same dependencies.

# ------------------------------------------------------------------ NetCDF-C
function(sprtzpp_use_netcdf target)
  set(SPRTZPP_WITH_NETCDF OFF PARENT_SCOPE)
  if(NOT SPRTZPP_ENABLE_NETCDF)
    return()
  endif()
  if(NOT SPRTZPP_NC_CONFIG)
    find_program(SPRTZPP_NC_CONFIG nc-config)
  endif()
  if(SPRTZPP_NC_CONFIG)
    execute_process(COMMAND ${SPRTZPP_NC_CONFIG} --cflags OUTPUT_VARIABLE _nc_cflags OUTPUT_STRIP_TRAILING_WHITESPACE)
    execute_process(COMMAND ${SPRTZPP_NC_CONFIG} --libdir OUTPUT_VARIABLE _nc_libdir OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    # Static-only NetCDF installations (libnetcdf.a without a shared library)
    # need the full dependency chain from ``--libs --static``.
    if(_nc_libdir AND EXISTS "${_nc_libdir}/libnetcdf.a" AND NOT EXISTS "${_nc_libdir}/libnetcdf.so"
       AND NOT EXISTS "${_nc_libdir}/libnetcdf.dylib")
      execute_process(COMMAND ${SPRTZPP_NC_CONFIG} --libs --static OUTPUT_VARIABLE _nc_libs OUTPUT_STRIP_TRAILING_WHITESPACE)
      set(_nc_libs "${_nc_libs} ${SPRTZPP_NETCDF_EXTRA_LIBS} -ldl")
      message(STATUS "sprtzpp: static NetCDF-C link")
    else()
      execute_process(COMMAND ${SPRTZPP_NC_CONFIG} --libs OUTPUT_VARIABLE _nc_libs OUTPUT_STRIP_TRAILING_WHITESPACE)
    endif()
    separate_arguments(_nc_cflags UNIX_COMMAND "${_nc_cflags}")
    separate_arguments(_nc_libs UNIX_COMMAND "${_nc_libs}")
    # Public headers do not include netcdf.h: compile flags stay private,
    # link flags are public because sprtzpp_core is a static library.
    target_compile_options(${target} PRIVATE ${_nc_cflags})
    target_link_libraries(${target} PUBLIC ${_nc_libs})
    message(STATUS "sprtzpp: NetCDF-C via ${SPRTZPP_NC_CONFIG}")
  else()
    find_path(NETCDF_INCLUDE_DIR netcdf.h)
    find_library(NETCDF_LIBRARY netcdf)
    if(NOT (NETCDF_INCLUDE_DIR AND NETCDF_LIBRARY))
      if(SPRTZPP_REQUIRE_NETCDF)
        message(FATAL_ERROR "sprtzpp: NetCDF-C not found; install libnetcdf-dev / netcdf, pass -DSPRTZPP_NC_CONFIG=/path/to/nc-config, or configure with -DSPRTZPP_ENABLE_NETCDF=OFF")
      endif()
      message(WARNING "sprtzpp: NetCDF-C not found; building with JSON interchange only")
      return()
    endif()
    target_include_directories(${target} PRIVATE ${NETCDF_INCLUDE_DIR})
    target_link_libraries(${target} PUBLIC ${NETCDF_LIBRARY})
    message(STATUS "sprtzpp: NetCDF-C ${NETCDF_LIBRARY}")
  endif()
  target_compile_definitions(${target} PUBLIC SPRTZPP_HAVE_NETCDF=1)
  set(SPRTZPP_WITH_NETCDF ON PARENT_SCOPE)
endfunction()

# ----------------------------------------------------------------------- MPI
function(sprtzpp_use_mpi target)
  set(SPRTZPP_WITH_MPI OFF PARENT_SCOPE)
  if(NOT SPRTZPP_ENABLE_MPI)
    return()
  endif()
  find_package(MPI COMPONENTS CXX)
  if(NOT MPI_CXX_FOUND)
    message(STATUS "sprtzpp: MPI not found; serial build")
    return()
  endif()
  target_link_libraries(${target} PUBLIC MPI::MPI_CXX)
  target_compile_definitions(${target} PUBLIC SPRTZPP_HAVE_MPI=1 OMPI_SKIP_MPICXX=1 MPICH_SKIP_MPICXX=1)
  set(SPRTZPP_WITH_MPI ON PARENT_SCOPE)
  message(STATUS "sprtzpp: MPI enabled")
endfunction()

# -------------------------------------------------------------------- OpenMP
# Apple Clang ships without OpenMP; use Homebrew's libomp when available.
macro(sprtzpp_apple_libomp_hints)
  if(APPLE AND NOT OpenMP_CXX_FLAGS)
    execute_process(COMMAND brew --prefix libomp OUTPUT_VARIABLE _sprtzpp_libomp OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(_sprtzpp_libomp AND EXISTS "${_sprtzpp_libomp}/lib/libomp.dylib")
      set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${_sprtzpp_libomp}/include")
      set(OpenMP_CXX_LIB_NAMES "omp")
      set(OpenMP_omp_LIBRARY "${_sprtzpp_libomp}/lib/libomp.dylib")
    endif()
  endif()
endmacro()

function(sprtzpp_use_openmp target)
  set(SPRTZPP_WITH_OPENMP OFF PARENT_SCOPE)
  if(NOT SPRTZPP_ENABLE_OPENMP)
    return()
  endif()
  sprtzpp_apple_libomp_hints()
  find_package(OpenMP COMPONENTS CXX)
  if(NOT OpenMP_CXX_FOUND)
    message(STATUS "sprtzpp: OpenMP not found; single-threaded ranks")
    return()
  endif()
  target_link_libraries(${target} PUBLIC OpenMP::OpenMP_CXX)
  set(SPRTZPP_WITH_OPENMP ON PARENT_SCOPE)
  set(SPRTZPP_OPENMP_CXX_FLAGS "${OpenMP_CXX_FLAGS}" PARENT_SCOPE)
  set(SPRTZPP_OPENMP_LIBRARY "${OpenMP_omp_LIBRARY}" PARENT_SCOPE)
  message(STATUS "sprtzpp: OpenMP enabled")
endfunction()

# ---------------------------------------------------------------------- CUDA
# Must be a macro: enable_language() has to run in the project's scope.
macro(sprtzpp_use_cuda target)
  set(SPRTZPP_WITH_CUDA OFF)
  if(SPRTZPP_ENABLE_CUDA)
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 17)
    set(CMAKE_CUDA_ARCHITECTURES ${SPRTZPP_CUDA_ARCHITECTURES})
    find_package(CUDAToolkit REQUIRED)
    add_library(sprtzpp_cuda STATIC cuda/kernels.cu)
    add_library(sprtzpp::cuda ALIAS sprtzpp_cuda)
    set_target_properties(sprtzpp_cuda PROPERTIES EXPORT_NAME cuda CUDA_SEPARABLE_COMPILATION OFF POSITION_INDEPENDENT_CODE ON)
    target_include_directories(sprtzpp_cuda PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
    # Bit-reproducibility with the CPU path: no fused multiply-add.
    target_compile_options(sprtzpp_cuda PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-fmad=false --expt-relaxed-constexpr>)
    target_link_libraries(sprtzpp_cuda PUBLIC CUDA::cudart)
    # The CUDA device runtime archives (cudadevrt, cudart_static) are added by
    # name on the final C++ link. Host toolchains with their own sysroot
    # (conda, Spack) do not search the toolkit directory, and CMake drops it
    # from -L when it is an implicit CUDA directory, so pass it as an option.
    if(CUDAToolkit_LIBRARY_DIR)
      target_link_options(sprtzpp_cuda INTERFACE "$<BUILD_INTERFACE:-L${CUDAToolkit_LIBRARY_DIR}>")
    endif()
    target_link_libraries(${target} PUBLIC sprtzpp_cuda)
    target_compile_definitions(${target} PUBLIC SPRTZPP_HAVE_CUDA=1)
    set(SPRTZPP_WITH_CUDA ON)
    message(STATUS "sprtzpp: CUDA enabled (${SPRTZPP_CUDA_ARCHITECTURES})")
  else()
    target_sources(${target} PRIVATE cuda/stub.cpp)
  endif()
endmacro()

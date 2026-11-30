# Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#
# Hybrid/heterogeneous build: MPI (distributed), OpenMP (shared memory) and
# CUDA (device kernels) are independent, optional components.  NetCDF-C is
# required for NetCDF-CF interchange; without it sprtzpp still builds and
# uses the JSON fallbacks, like the Python suite without netCDF4.
cmake_minimum_required(VERSION 3.18)

file(READ "${CMAKE_CURRENT_SOURCE_DIR}/../../pyproject.toml" _pyproject)
string(REGEX MATCH "version = \"([0-9.]+)\"" _ "${_pyproject}")
set(SPRTZ_VERSION "${CMAKE_MATCH_1}")
if(NOT SPRTZ_VERSION)
  set(SPRTZ_VERSION "0.0.0")
endif()

project(sprtzpp VERSION ${SPRTZ_VERSION} LANGUAGES CXX)

option(SPRTZPP_ENABLE_MPI "Build with MPI (OpenMPI/MPICH)" ON)
option(SPRTZPP_ENABLE_OPENMP "Build with OpenMP" ON)
option(SPRTZPP_ENABLE_CUDA "Build CUDA kernels" OFF)
option(SPRTZPP_ENABLE_NETCDF "Build with NetCDF-C" ON)
option(SPRTZPP_BUILD_TESTS "Build ctest unit tests" ON)
set(SPRTZPP_NC_CONFIG "" CACHE FILEPATH "nc-config executable used to locate NetCDF-C (static builds supported)")
set(SPRTZPP_NETCDF_EXTRA_LIBS "" CACHE STRING "Extra link flags for static NetCDF-C dependencies (e.g. -lssl -lcrypto)")
set(SPRTZPP_CUDA_ARCHITECTURES "70;80;90" CACHE STRING "CUDA architectures")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_library(sprtzpp_core STATIC
  src/config.cpp src/datetime.cpp src/geodesy.cpp src/json.cpp src/log.cpp src/netcdf.cpp src/netcdf_cf.cpp
  src/parallel.cpp src/particles.cpp src/rng.cpp src/spritz.cpp src/spritzfire.cpp src/spritzmet.cpp
  src/spritzmet_workflow.cpp src/spritzpost.cpp src/spritzwrf.cpp)
target_include_directories(sprtzpp_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_definitions(sprtzpp_core PUBLIC SPRTZPP_VERSION="${SPRTZ_VERSION}")
# Bit-reproducibility with the Python suite: no FMA contraction, no fast-math.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang|IntelLLVM")
  target_compile_options(sprtzpp_core PUBLIC $<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off -fno-fast-math -Wall -Wextra>)
endif()

# ---------------------------------------------------------------- NetCDF-C
if(SPRTZPP_ENABLE_NETCDF)
  if(NOT SPRTZPP_NC_CONFIG)
    find_program(SPRTZPP_NC_CONFIG nc-config)
  endif()
  if(SPRTZPP_NC_CONFIG)
    execute_process(COMMAND ${SPRTZPP_NC_CONFIG} --cflags OUTPUT_VARIABLE _nc_cflags OUTPUT_STRIP_TRAILING_WHITESPACE)
    execute_process(COMMAND ${SPRTZPP_NC_CONFIG} --libdir OUTPUT_VARIABLE _nc_libdir OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    # Static-only NetCDF installations (libnetcdf.a without a shared
    # library) need the full dependency chain from ``--libs --static``.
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
    target_compile_options(sprtzpp_core PUBLIC ${_nc_cflags})
    target_link_libraries(sprtzpp_core PUBLIC ${_nc_libs})
    target_compile_definitions(sprtzpp_core PUBLIC SPRTZPP_HAVE_NETCDF=1)
    message(STATUS "sprtzpp: NetCDF-C via ${SPRTZPP_NC_CONFIG}")
  else()
    find_path(NETCDF_INCLUDE_DIR netcdf.h)
    find_library(NETCDF_LIBRARY netcdf)
    if(NETCDF_INCLUDE_DIR AND NETCDF_LIBRARY)
      target_include_directories(sprtzpp_core PUBLIC ${NETCDF_INCLUDE_DIR})
      target_link_libraries(sprtzpp_core PUBLIC ${NETCDF_LIBRARY})
      target_compile_definitions(sprtzpp_core PUBLIC SPRTZPP_HAVE_NETCDF=1)
      message(STATUS "sprtzpp: NetCDF-C ${NETCDF_LIBRARY}")
    else()
      message(WARNING "sprtzpp: NetCDF-C not found; building with JSON interchange only")
    endif()
  endif()
endif()

# --------------------------------------------------------------------- MPI
if(SPRTZPP_ENABLE_MPI)
  find_package(MPI COMPONENTS CXX)
  if(MPI_CXX_FOUND)
    target_link_libraries(sprtzpp_core PUBLIC MPI::MPI_CXX)
    target_compile_definitions(sprtzpp_core PUBLIC SPRTZPP_HAVE_MPI=1 OMPI_SKIP_MPICXX=1 MPICH_SKIP_MPICXX=1)
    message(STATUS "sprtzpp: MPI enabled")
  else()
    message(STATUS "sprtzpp: MPI not found; serial build")
  endif()
endif()

# ------------------------------------------------------------------ OpenMP
if(SPRTZPP_ENABLE_OPENMP)
  if(APPLE AND NOT OpenMP_CXX_FLAGS)
    execute_process(COMMAND brew --prefix libomp OUTPUT_VARIABLE _libomp OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(_libomp)
      set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${_libomp}/include")
      set(OpenMP_CXX_LIB_NAMES "omp")
      set(OpenMP_omp_LIBRARY "${_libomp}/lib/libomp.dylib")
    endif()
  endif()
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(sprtzpp_core PUBLIC OpenMP::OpenMP_CXX)
    message(STATUS "sprtzpp: OpenMP enabled")
  else()
    message(STATUS "sprtzpp: OpenMP not found; single-threaded ranks")
  endif()
endif()

# -------------------------------------------------------------------- CUDA
if(SPRTZPP_ENABLE_CUDA)
  enable_language(CUDA)
  set(CMAKE_CUDA_STANDARD 17)
  set(CMAKE_CUDA_ARCHITECTURES ${SPRTZPP_CUDA_ARCHITECTURES})
  add_library(sprtzpp_cuda STATIC cuda/kernels.cu)
  target_include_directories(sprtzpp_cuda PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
  target_compile_options(sprtzpp_cuda PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-fmad=false --expt-relaxed-constexpr>)
  set_target_properties(sprtzpp_cuda PROPERTIES CUDA_SEPARABLE_COMPILATION OFF POSITION_INDEPENDENT_CODE ON)
  find_package(CUDAToolkit REQUIRED)
  target_link_libraries(sprtzpp_cuda PUBLIC CUDA::cudart)
  target_link_libraries(sprtzpp_core PUBLIC sprtzpp_cuda)
  target_compile_definitions(sprtzpp_core PUBLIC SPRTZPP_HAVE_CUDA=1)
  message(STATUS "sprtzpp: CUDA enabled (${SPRTZPP_CUDA_ARCHITECTURES})")
else()
  target_sources(sprtzpp_core PRIVATE cuda/stub.cpp)
endif()

add_executable(sprtzpp apps/sprtzpp.cpp)
target_link_libraries(sprtzpp PRIVATE sprtzpp_core)
install(TARGETS sprtzpp RUNTIME DESTINATION bin)

if(SPRTZPP_BUILD_TESTS)
  enable_testing()
  add_executable(sprtzpp_unit tests/unit_tests.cpp)
  target_link_libraries(sprtzpp_unit PRIVATE sprtzpp_core)
  add_test(NAME sprtzpp_unit COMMAND sprtzpp_unit)
  add_test(NAME sprtzpp_validate_minimal
           COMMAND sprtzpp validate ${CMAKE_CURRENT_SOURCE_DIR}/../../examples/minimal.json)
  add_test(NAME sprtzpp_run_minimal_json
           COMMAND sprtzpp run ${CMAKE_CURRENT_SOURCE_DIR}/../../examples/minimal.json
                   --output-dir ${CMAKE_CURRENT_BINARY_DIR}/smoke_json --interchange json)
endif()

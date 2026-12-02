# Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#
# Hybrid/heterogeneous build: MPI (distributed), OpenMP (shared memory) and
# CUDA (device kernels) are independent, optional components.  NetCDF-C is
# required for NetCDF-CF interchange; without it sprtzpp still builds and
# uses the JSON fallbacks, like the Python suite without netCDF4.
#
# Quick install (see README.md):
#   src/sprtzpp/install.sh --prefix "$HOME/.local"
# or with CMake presets (CMake >= 3.21):
#   cmake --preset release && cmake --build --preset release
#   ctest --preset release && cmake --install build/sprtzpp --prefix "$HOME/.local"
cmake_minimum_required(VERSION 3.18)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(SprtzppVersion)
sprtzpp_resolve_version(SPRTZ_VERSION)

project(sprtzpp VERSION ${SPRTZ_VERSION} DESCRIPTION "Sprtz clean-room C++17 puff, particle, meteorology and fire models"
        HOMEPAGE_URL "https://github.com/CCMMMA/spritz" LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# ------------------------------------------------------------------ options
option(SPRTZPP_ENABLE_MPI "Build with MPI (OpenMPI/MPICH) when found" ON)
option(SPRTZPP_ENABLE_OPENMP "Build with OpenMP when found" ON)
option(SPRTZPP_ENABLE_CUDA "Build CUDA kernels (requires the CUDA toolkit)" OFF)
option(SPRTZPP_ENABLE_NETCDF "Build with NetCDF-C when found" ON)
option(SPRTZPP_REQUIRE_NETCDF "Fail the configuration when NetCDF-C is not found" OFF)
option(SPRTZPP_ENABLE_HDF5_DIRECT "Compress NetCDF-4 map chunks in parallel (HDF5 direct chunk writes) when HDF5 is found" ON)
option(SPRTZPP_BUILD_TESTS "Build ctest unit and smoke tests" ON)
option(SPRTZPP_INSTALL_DEVELOPMENT "Install headers, the static library and the CMake package" ON)
set(SPRTZPP_NC_CONFIG "" CACHE FILEPATH "nc-config executable used to locate NetCDF-C (static builds supported)")
set(SPRTZPP_NETCDF_EXTRA_LIBS "" CACHE STRING "Extra link flags for static NetCDF-C dependencies (e.g. -lssl -lcrypto)")
set(SPRTZPP_CUDA_ARCHITECTURES "70;80;90" CACHE STRING "CUDA architectures")
set(SPRTZPP_EXAMPLES_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../examples" CACHE PATH "Sprtz examples folder used by smoke tests and installed with the binary")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Installed binaries find shared dependencies from non-system prefixes
# (conda, Spack, Homebrew, modules) without LD_LIBRARY_PATH.
if(APPLE)
  set(CMAKE_INSTALL_RPATH "@loader_path/../${CMAKE_INSTALL_LIBDIR}")
else()
  set(CMAKE_INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
endif()
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)

# ------------------------------------------------------------- core library
add_library(sprtzpp_core STATIC
  src/config.cpp src/datetime.cpp src/geodesy.cpp src/h5direct.cpp src/json.cpp src/log.cpp src/netcdf.cpp src/netcdf_cf.cpp
  src/parallel.cpp src/particles.cpp src/profile.cpp src/rng.cpp src/spritz.cpp src/spritzfire.cpp src/spritzmet.cpp
  src/spritzmet_workflow.cpp src/spritzpost.cpp src/spritzwrf.cpp)
add_library(sprtzpp::core ALIAS sprtzpp_core)
set_target_properties(sprtzpp_core PROPERTIES EXPORT_NAME core OUTPUT_NAME sprtzpp POSITION_INDEPENDENT_CODE ON)
target_include_directories(sprtzpp_core PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(sprtzpp_core PUBLIC cxx_std_17)
target_compile_definitions(sprtzpp_core PUBLIC SPRTZPP_VERSION="${SPRTZ_VERSION}")
# Bit-reproducibility with the Python suite: no FMA contraction, no fast-math.
# These flags are public so code linking sprtzpp::core keeps the same rules.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang|IntelLLVM")
  target_compile_options(sprtzpp_core PUBLIC $<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off -fno-fast-math>)
  target_compile_options(sprtzpp_core PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra>)
endif()

# Older standard libraries (GCC 8, the system compiler of many HPC modules):
# std::filesystem lives in libstdc++fs, and floating-point std::to_chars is
# missing (json.cpp then uses a correctly rounded snprintf/strtod search for
# the shortest round-trip digits, which gives the same text).
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9.1)
  target_link_libraries(sprtzpp_core PUBLIC stdc++fs)
endif()
include(CheckCXXSourceCompiles)
set(CMAKE_REQUIRED_FLAGS "${CMAKE_CXX17_STANDARD_COMPILE_OPTION}")
check_cxx_source_compiles("#include <charconv>
int main() { char b[64]; double v = 0.1; auto r = std::to_chars(b, b + 64, v, std::chars_format::scientific); return r.ptr == b; }"
  SPRTZPP_HAVE_FP_TO_CHARS)
unset(CMAKE_REQUIRED_FLAGS)
if(SPRTZPP_HAVE_FP_TO_CHARS)
  target_compile_definitions(sprtzpp_core PRIVATE SPRTZPP_HAVE_FP_TO_CHARS=1)
endif()

include(SprtzppDependencies)
sprtzpp_use_netcdf(sprtzpp_core)
sprtzpp_use_mpi(sprtzpp_core)
sprtzpp_use_openmp(sprtzpp_core)
sprtzpp_use_cuda(sprtzpp_core)

# ------------------------------------------------------------- executable
add_executable(sprtzpp apps/sprtzpp.cpp)
target_link_libraries(sprtzpp PRIVATE sprtzpp::core)

# ------------------------------------------------------------------- tests
if(SPRTZPP_BUILD_TESTS)
  enable_testing()
  add_executable(sprtzpp_unit tests/unit_tests.cpp)
  target_link_libraries(sprtzpp_unit PRIVATE sprtzpp::core)
  add_test(NAME sprtzpp_unit COMMAND sprtzpp_unit)
  add_test(NAME sprtzpp_doctor COMMAND sprtzpp doctor)
  if(EXISTS "${SPRTZPP_EXAMPLES_DIR}/minimal.json")
    add_test(NAME sprtzpp_validate_minimal COMMAND sprtzpp validate ${SPRTZPP_EXAMPLES_DIR}/minimal.json)
    add_test(NAME sprtzpp_run_minimal_json
             COMMAND sprtzpp run ${SPRTZPP_EXAMPLES_DIR}/minimal.json
                     --output-dir ${CMAKE_CURRENT_BINARY_DIR}/smoke_json --interchange json)
  else()
    message(STATUS "sprtzpp: examples not found at ${SPRTZPP_EXAMPLES_DIR}; smoke tests skipped")
  endif()
endif()

# ------------------------------------------------------------------ install
#   bin/sprtzpp                              command-line front end
#   share/sprtzpp/examples/*.json            runnable example configurations
#   share/doc/sprtzpp/{README.md,LICENSE,NOTICE}
#   include/sprtzpp/*.hpp, lib/libsprtzpp.a  development files (optional)
#   lib/cmake/sprtzpp/                       find_package(sprtzpp) support
install(TARGETS sprtzpp RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT runtime)
install(FILES README.md DESTINATION ${CMAKE_INSTALL_DOCDIR} COMPONENT runtime)
foreach(_doc LICENSE NOTICE)
  if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../../${_doc}")
    install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/../../${_doc}" DESTINATION ${CMAKE_INSTALL_DOCDIR} COMPONENT runtime)
  endif()
endforeach()
foreach(_example minimal.json wildfire_minimal.json wildfire_mpi.json)
  if(EXISTS "${SPRTZPP_EXAMPLES_DIR}/${_example}")
    install(FILES "${SPRTZPP_EXAMPLES_DIR}/${_example}" DESTINATION ${CMAKE_INSTALL_DATADIR}/sprtzpp/examples COMPONENT runtime)
  endif()
endforeach()

if(SPRTZPP_INSTALL_DEVELOPMENT)
  set(_sprtzpp_export_targets sprtzpp_core)
  if(TARGET sprtzpp_cuda)
    list(APPEND _sprtzpp_export_targets sprtzpp_cuda)
  endif()
  install(TARGETS ${_sprtzpp_export_targets} EXPORT sprtzppTargets
          ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT development
          INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
  install(DIRECTORY include/sprtzpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR} COMPONENT development
          FILES_MATCHING PATTERN "*.hpp")
  set(_sprtzpp_cmake_dir ${CMAKE_INSTALL_LIBDIR}/cmake/sprtzpp)
  install(EXPORT sprtzppTargets NAMESPACE sprtzpp:: DESTINATION ${_sprtzpp_cmake_dir} COMPONENT development)
  configure_package_config_file(cmake/sprtzppConfig.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/sprtzppConfig.cmake
                                INSTALL_DESTINATION ${_sprtzpp_cmake_dir}
                                PATH_VARS CMAKE_INSTALL_INCLUDEDIR)
  write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/sprtzppConfigVersion.cmake
                                   VERSION ${PROJECT_VERSION} COMPATIBILITY SameMinorVersion)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/sprtzppConfig.cmake ${CMAKE_CURRENT_BINARY_DIR}/sprtzppConfigVersion.cmake
          DESTINATION ${_sprtzpp_cmake_dir} COMPONENT development)
endif()

# ------------------------------------------------------------------ summary
message(STATUS "sprtzpp ${PROJECT_VERSION}: NetCDF=${SPRTZPP_WITH_NETCDF} MPI=${SPRTZPP_WITH_MPI} "
               "OpenMP=${SPRTZPP_WITH_OPENMP} CUDA=${SPRTZPP_WITH_CUDA} HDF5-direct=${SPRTZPP_WITH_HDF5_DIRECT} prefix=${CMAKE_INSTALL_PREFIX}")

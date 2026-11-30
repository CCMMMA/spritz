#!/usr/bin/env bash
# Configure, build, test and install sprtzpp in one step (MIT, clean-room).
#
# Usage (from anywhere):
#   src/sprtzpp/install.sh [options]
#
# Options:
#   --prefix DIR        installation prefix (default: $HOME/.local)
#   --build-dir DIR     build tree (default: <repo>/build/sprtzpp-install)
#   --cuda              build the CUDA kernels
#   --cuda-arch LIST    CUDA architectures, e.g. "70;80" (default: CMake cache default)
#   --no-mpi            do not use MPI even if found
#   --no-openmp         do not use OpenMP even if found
#   --no-netcdf         JSON interchange only
#   --require-netcdf    fail if NetCDF-C is not found (recommended for production)
#   --nc-config PATH    nc-config used to locate NetCDF-C
#   --runtime-only      install only the binary, examples and docs (no headers/library)
#   --skip-tests        do not run ctest before installing
#   --jobs N            parallel build jobs (default: number of CPUs)
#   --cmake-arg ARG     extra argument passed to CMake configure (repeatable)
#   -h, --help          show this help
#
# After installation, make sure <prefix>/bin is on PATH and check the build:
#   sprtzpp doctor
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

log() { printf '%s sprtzpp-install: %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }
usage() { sed -n '2,24p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

cpu_count() {
  getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 2
}

PREFIX="${HOME}/.local"
BUILD_DIR="${REPO_DIR}/build/sprtzpp-install"
JOBS="$(cpu_count)"
RUN_TESTS=1
CMAKE_ARGS=(-DCMAKE_BUILD_TYPE=Release)

while [[ $# -gt 0 ]]; do
  case "$1" in
    --prefix) PREFIX="${2:?--prefix needs a directory}"; shift 2 ;;
    --build-dir) BUILD_DIR="${2:?--build-dir needs a directory}"; shift 2 ;;
    --cuda) CMAKE_ARGS+=(-DSPRTZPP_ENABLE_CUDA=ON); shift ;;
    --cuda-arch) CMAKE_ARGS+=("-DSPRTZPP_CUDA_ARCHITECTURES=${2:?--cuda-arch needs a list}"); shift 2 ;;
    --no-mpi) CMAKE_ARGS+=(-DSPRTZPP_ENABLE_MPI=OFF); shift ;;
    --no-openmp) CMAKE_ARGS+=(-DSPRTZPP_ENABLE_OPENMP=OFF); shift ;;
    --no-netcdf) CMAKE_ARGS+=(-DSPRTZPP_ENABLE_NETCDF=OFF); shift ;;
    --require-netcdf) CMAKE_ARGS+=(-DSPRTZPP_REQUIRE_NETCDF=ON); shift ;;
    --nc-config) CMAKE_ARGS+=("-DSPRTZPP_NC_CONFIG=${2:?--nc-config needs a path}"); shift 2 ;;
    --runtime-only) CMAKE_ARGS+=(-DSPRTZPP_INSTALL_DEVELOPMENT=OFF); shift ;;
    --skip-tests) RUN_TESTS=0; CMAKE_ARGS+=(-DSPRTZPP_BUILD_TESTS=OFF); shift ;;
    --jobs) JOBS="${2:?--jobs needs a number}"; shift 2 ;;
    --cmake-arg) CMAKE_ARGS+=("${2:?--cmake-arg needs a value}"); shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) usage; die "unknown option: $1" ;;
  esac
done

command -v cmake >/dev/null 2>&1 || die "cmake not found (need CMake >= 3.18)"
command -v "${CXX:-c++}" >/dev/null 2>&1 || log "warning: C++ compiler '${CXX:-c++}' not on PATH; CMake will search for one"

START=$(date +%s)
log "source=${SCRIPT_DIR} build=${BUILD_DIR} prefix=${PREFIX} jobs=${JOBS}"

# Step 1: configure.  Optional dependencies are detected and reported.
cmake -S "${SCRIPT_DIR}" -B "${BUILD_DIR}" "-DCMAKE_INSTALL_PREFIX=${PREFIX}" "${CMAKE_ARGS[@]}"

# Step 2: build.
cmake --build "${BUILD_DIR}" --parallel "${JOBS}"

# Step 3: unit and smoke tests (the Python parity tests are separate, see docs/sprtzpp.md).
if [[ "${RUN_TESTS}" -eq 1 ]]; then
  ctest --test-dir "${BUILD_DIR}" --output-on-failure
fi

# Step 4: install and verify the installed binary.
cmake --install "${BUILD_DIR}"
"${PREFIX}/bin/sprtzpp" doctor || die "installed binary failed 'sprtzpp doctor'"

log "installed ${PREFIX}/bin/sprtzpp in $(( $(date +%s) - START )) s"
case ":${PATH}:" in
  *":${PREFIX}/bin:"*) ;;
  *) log "add ${PREFIX}/bin to PATH, e.g.: export PATH=\"${PREFIX}/bin:\$PATH\"" ;;
esac

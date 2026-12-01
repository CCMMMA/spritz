# sprtzpp

Clean-room C++17 implementation of the Sprtz numerical core: SpritzWRF,
SpritzMet (stations and WRF downscaling), Spritz Gaussian puff, Spritz
particles, SpritzFire and SpritzPost. It provides hybrid MPI + OpenMP + CUDA
parallelism and reads and writes the same configuration and NetCDF-CF/JSON/CSV
files as the Python package `sprtz`.

This folder is not part of the installable Python package. It is a standalone
CMake project.

## Install

Requirements: CMake 3.18 or newer and a C++17 compiler. NetCDF-C, MPI, OpenMP
and CUDA are optional and detected automatically. When the HDF5 library and
zlib under NetCDF-C are found, map chunks are compressed in parallel by the
OpenMP team (`SPRTZPP_ENABLE_HDF5_DIRECT`, `hdf5` line of `sprtzpp doctor`).
OpenMP scaling is measured in `docs/openmp_scaling.md`.

```bash
# Debian/Ubuntu:  sudo apt-get install cmake g++ libnetcdf-dev libopenmpi-dev openmpi-bin
# macOS:          brew install cmake netcdf libomp open-mpi
src/sprtzpp/install.sh --prefix "$HOME/.local"
export PATH="$HOME/.local/bin:$PATH"
sprtzpp doctor
sprtzpp run "$HOME/.local/share/sprtzpp/examples/minimal.json" --output-dir /tmp/sprtzpp_smoke
```

`install.sh --help` lists the options: `--cuda`, `--cuda-arch`, `--no-mpi`,
`--no-openmp`, `--no-netcdf`, `--require-netcdf`, `--nc-config`,
`--runtime-only`, `--skip-tests` and `--jobs`.

With CMake presets (CMake 3.21 or newer), run from this folder:

```bash
cmake --preset release            # cuda | minimal | debug
cmake --build --preset release
ctest --preset release
cmake --install ../../build/sprtzpp --prefix "$HOME/.local"
```

Installed files: `bin/sprtzpp`, `share/sprtzpp/examples/`,
`share/doc/sprtzpp/`, and the development files `include/sprtzpp/`,
`lib/libsprtzpp.a` and `lib/cmake/sprtzpp/` (`find_package(sprtzpp)`, target
`sprtzpp::core`; see `examples/consumer/`).

## Layout

| Path | Content |
| --- | --- |
| `CMakeLists.txt` | Targets (`sprtzpp_core` = `sprtzpp::core`, `sprtzpp`), tests and install rules. |
| `CMakePresets.json` | `release`, `cuda`, `minimal` and `debug` configure/build/test presets. |
| `install.sh` | One-step configure, build, test, install and `doctor` check. |
| `cmake/` | Version resolution (`pyproject.toml`), optional dependency detection, package config template. |
| `include/sprtzpp/` | Public headers (config, JSON, NetCDF, RNG, parallel layer, models). |
| `src/` | Implementations: `spritzwrf`, `spritzmet`, `spritzmet_workflow`, `spritz`, `particles`, `spritzfire`, `spritzpost`, I/O and support code. |
| `cuda/` | CUDA kernels (`kernels.cu`) and the CPU stub used when CUDA is disabled. |
| `apps/sprtzpp.cpp` | Command-line front end mirroring the Python console scripts. |
| `tests/unit_tests.cpp` | C++ unit tests run by `ctest`. |
| `examples/consumer/` | Minimal downstream CMake project using `find_package(sprtzpp)`. |

The version comes from the repository `pyproject.toml`. When this folder is
built outside a checkout, pass `-DSPRTZPP_VERSION_OVERRIDE=X.Y.Z` or add a
one-line `VERSION` file.

The Python suite is the reference. Any change to physics, numerics,
configuration keys or product formats must be made in both implementations and
must pass `tools/sprtzpp_compare.py` (see `AGENTS.md`). Full documentation:
`docs/sprtzpp.md`.

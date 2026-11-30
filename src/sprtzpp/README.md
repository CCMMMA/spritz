# sprtzpp

Clean-room C++17 implementation of the Sprtz numerical core: SpritzWRF,
SpritzMet (stations and WRF downscaling), Spritz Gaussian puff, Spritz
particles, SpritzFire and SpritzPost. It provides hybrid MPI + OpenMP + CUDA
parallelism and reads and writes the same configuration and NetCDF-CF/JSON/CSV
files as the Python package `sprtz`.

This folder is not part of the installable Python package. It is built with
CMake:

```bash
cmake -S src/sprtzpp -B build/sprtzpp -DCMAKE_BUILD_TYPE=Release
cmake --build build/sprtzpp -j
ctest --test-dir build/sprtzpp --output-on-failure
build/sprtzpp/sprtzpp doctor
build/sprtzpp/sprtzpp run examples/minimal.json --output-dir /tmp/sprtzpp_smoke --interchange json
```

Layout:

| Path | Content |
| --- | --- |
| `include/sprtzpp/` | Public headers (config, JSON, NetCDF, RNG, parallel layer, models). |
| `src/` | Implementations: `spritzwrf`, `spritzmet`, `spritzmet_workflow`, `spritz`, `particles`, `spritzfire`, `spritzpost`, I/O and support code. |
| `cuda/` | CUDA kernels (`kernels.cu`) and the CPU stub used when CUDA is disabled. |
| `apps/sprtzpp.cpp` | Command-line front end mirroring the Python console scripts. |
| `tests/unit_tests.cpp` | C++ unit tests run by `ctest`. |

The Python suite is the reference. Any change to physics, numerics,
configuration keys or product formats must be made in both implementations and
must pass `tools/sprtzpp_compare.py` (see `AGENTS.md`). Full documentation:
`docs/sprtzpp.md`.

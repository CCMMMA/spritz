# sprtzpp: the C++17 implementation of Sprtz

`sprtzpp` is a clean-room C++17 implementation of the Sprtz numerical core,
located in `src/sprtzpp/`. It runs the same configuration files and writes the
same NetCDF-CF, JSON and CSV products as the Python suite (`sprtz`), and adds
hybrid, heterogeneous parallelism: MPI between nodes, OpenMP threads inside each
rank, and optional CUDA kernels on NVIDIA GPUs.

The Python suite stays the reference implementation. Both implementations must
stay consistent. Any change to physics, numerics, configuration keys or product
formats must land in both, and the parity gate described below must pass (see
`AGENTS.md`).

![Python and C++ implementations sharing one contract](assets/sprtzpp_architecture.svg)

## Scientific Scope

`sprtzpp` reimplements the modules that dominate run time in operational and
didactic workflows:

| Python module | sprtzpp command | Parallel decomposition |
| --- | --- | --- |
| SpritzWRF (`sprtz.models.spritzwrf`) | `sprtzpp spritzwrf`, used inside `spritzmet-wrf` | Dimension-aware WRF extraction (`time_index`, `level_index`) |
| SpritzMet stations (`sprtz.models.spritzmet`) | `sprtzpp spritzmet` | OpenMP over grid cells |
| SpritzMet WRF downscaling (`downscale_wrf_to_local_grid`) | `sprtzpp spritzmet-wrf` | MPI/OpenMP time frames or MPI target rows, OpenMP IDW nodes, CUDA IDW apply |
| Spritz Gaussian puff (`sprtz.models.spritz`) | `sprtzpp spritz --backend gaussian` | MPI receptors or grid rows, OpenMP cells, CUDA puff grid |
| Spritz particles (`sprtz.models.particles`) | `sprtzpp particles` / `--backend particles` | MPI sources (rank partials summed as in Python), OpenMP particle advection |
| SpritzFire (`sprtz.models.firefront`) | `sprtzpp spritzfire` | MPI realizations, OpenMP or CUDA CA cells |
| SpritzPost (`sprtz.models.spritzpost`) | `sprtzpp spritzpost` | Serial (I/O bound) |
| Workflow (`sprtz.workflow`) | `sprtzpp run` | Same stages as `sprtz run` |

The following features remain Python-only. The C++ binary either consumes
their products or leaves them to the Python suite:

- Terrain, MakeGeo and CTGPROC acquisition and GeoTIFF reading. Use
  `tools/sprtzpp_terrain_inputs.py` to write the DEM and land-cover rasters
  of a use case to a small NetCDF file read by `--terrain-inputs`.
- WRF and FIRMS downloaders (network access stays in explicit Python commands).
- Backward source attribution and satellite/AI evaluation.
- CALMET.DAT and CALPUFF-style binary exports.
- Plotting (`tools/plotter.py`, `sprtz-plot`), which reads C++ products unchanged.
- The use-case-05 synthetic sailing forecast generator.

## Compatibility Contract

| Item | Rule |
| --- | --- |
| Configuration | The same `config.json` and legacy `.inp` files; unknown keys are tolerated as in Python. Use-case `--config` sections (`run`, `domain`, `terrain`, `spritzmet`) are honoured by `spritzmet-wrf`. |
| CLI | Options mirror the Python console scripts; date-time arguments use `YYYYMMDDZhhmm`. |
| NetCDF-CF | Identical dimensions, variable names, dtypes, `_FillValue`, units, CF attributes, global attributes and absolute UTC `time` units. Only `history` differs. |
| JSON / CSV | Same keys and layout; floats are written with the shortest round-trip representation, matching Python `repr`. |
| Random numbers | NumPy-identical `SeedSequence` + `PCG64` + ziggurat normal/exponential samplers, so seeded particle and fire products are bit-identical on glibc platforms. |
| Floating point | Built with `-ffp-contract=off` and `-fno-fast-math` (`-fmad=false` for CUDA); NumPy pairwise summation and float32 promotion rules are reproduced. |
| MPI | Initialised only under a launcher (`mpiexec`, `srun`); only rank 0 writes shared files; MPI output equals serial output. With the order-independent streams (`fire.rng_mode`, `run.particle_rng_mode` = `"parallel"`) the stochastic models are bit-identical to serial runs for any rank count; the documented exception is a SpritzFire MPI run in the default `numpy` mode, whose realization blocks draw from `seed + rank`. |

Fire runs offer one opt-in extension: `"rng_mode": "parallel"` in the `fire`
section of the configuration (`fire.rng_mode`, default `"numpy"`). It replaces the single sequential random stream with a
counter-based hash of (seed, step, realization, cell), so realizations and
cells can be drawn independently on OpenMP threads or CUDA. The mode is
implemented in both Python and C++ and is bit-identical between them; it is
statistically, not bitwise, equivalent to the default `numpy` mode, and it is
recorded in the NetCDF global attribute `rng_mode`. The default `numpy` mode is
bit-compatible with Python.

The particle backend has the matching opt-in extension `"particle_rng_mode":
"parallel"` in the `run` section (default `"numpy"`). Each source's particles
are cut into fixed blocks of `run.particle_rng_block_size` particles (default
4096), and block b draws its initial positions and every displacement from
`numpy.random.default_rng(SeedSequence(seed_i, spawn_key=(b,)))`, where
`seed_i` is the usual per-source, per-output seed. Blocks do not depend on
threads or ranks, so sprtzpp draws and advects whole blocks on OpenMP threads;
products are identical for any thread count and bit-identical between Python
and C++. The mode is statistically, not bitwise, equivalent to `numpy` and is
recorded in the NetCDF global attributes `particle_rng_mode` and
`particle_rng_block_size`.

## Build and Install

Requirements: CMake 3.18 or newer (3.21 for presets) and a C++17 compiler.
NetCDF-C, MPI, OpenMP and the CUDA toolkit are optional, like `netCDF4`,
`mpi4py` and CuPy in Python. Typical system packages:

| Platform | Packages |
| --- | --- |
| Debian/Ubuntu | `cmake g++ libnetcdf-dev libopenmpi-dev openmpi-bin` |
| macOS (Homebrew) | `cmake netcdf libomp open-mpi` |
| HPC modules | a C++17 compiler, `cmake`, `netcdf-c`, an MPI module, optionally `cuda` |

### One-step install

`install.sh` configures, builds, runs `ctest`, installs, and checks the
installed binary with `sprtzpp doctor`:

```bash
src/sprtzpp/install.sh --prefix "$HOME/.local"                  # NetCDF + MPI + OpenMP when found
src/sprtzpp/install.sh --prefix "$HOME/.local" --require-netcdf  # fail instead of falling back to JSON-only
src/sprtzpp/install.sh --prefix /opt/sprtzpp --cuda --cuda-arch 80
src/sprtzpp/install.sh --help
```

### CMake presets

```bash
cd src/sprtzpp
cmake --preset release            # also: cuda, minimal (no MPI/OpenMP/NetCDF), debug
cmake --build --preset release
ctest --preset release
cmake --install ../../build/sprtzpp --prefix "$HOME/.local"
```

The `release` preset builds into `build/sprtzpp` at the repository root, the
path used by `SPRTZPP_BIN=build/sprtzpp/sprtzpp` in the parity tests. Plain
CMake works without presets:

```bash
cmake -S src/sprtzpp -B build/sprtzpp -DCMAKE_BUILD_TYPE=Release
cmake --build build/sprtzpp -j
ctest --test-dir build/sprtzpp --output-on-failure
cmake --install build/sprtzpp --prefix "$HOME/.local"
```

| CMake option | Default | Effect |
| --- | --- | --- |
| `SPRTZPP_ENABLE_NETCDF` | `ON` | NetCDF-C via `nc-config` (static installations supported); without it only JSON interchange is available. |
| `SPRTZPP_REQUIRE_NETCDF` | `OFF` | Fail the configuration instead of building JSON-only when NetCDF-C is missing. |
| `SPRTZPP_ENABLE_HDF5_DIRECT` | `ON` | Compress NetCDF-4 map chunks with the OpenMP team (HDF5 direct chunk writes). Uses the `hdf5` library and zlib found in the NetCDF-C prefix (or `CONDA_PREFIX`); without them NetCDF-C compresses serially. |
| `SPRTZPP_NC_CONFIG` | auto | Path of the `nc-config` to use. |
| `SPRTZPP_NETCDF_EXTRA_LIBS` | empty | Extra flags for static NetCDF chains, e.g. `-lssl -lcrypto`. |
| `SPRTZPP_ENABLE_MPI` | `ON` | OpenMPI/MPICH distributed ranks. |
| `SPRTZPP_ENABLE_OPENMP` | `ON` | Shared-memory threads (libomp from Homebrew on macOS). |
| `SPRTZPP_ENABLE_CUDA` | `OFF` | CUDA kernels; set `SPRTZPP_CUDA_ARCHITECTURES` (default `70;80;90`). |
| `SPRTZPP_BUILD_TESTS` | `ON` | C++ unit tests and smoke ctests. |
| `SPRTZPP_INSTALL_DEVELOPMENT` | `ON` | Install headers, `libsprtzpp.a` and the CMake package. |
| `SPRTZPP_VERSION_OVERRIDE` | empty | Version for builds outside a repository checkout; otherwise read from `pyproject.toml`. |
| `SPRTZPP_EXAMPLES_DIR` | `examples/` | Examples used by the smoke tests and installed with the binary. |

The configure step ends with a one-line summary of the enabled features, for
example `sprtzpp 0.4.4: NetCDF=ON MPI=ON OpenMP=ON CUDA=OFF prefix=...`.

CUDA with conda (or Spack) toolchains. The CUDA toolkit library directory is
passed to the final link explicitly, so the static device runtime
(`cudadevrt`, `cudart_static`) is found even when the host linker uses its own
sysroot. `nvcc` accepts only host compilers up to a given GCC version (GCC 14
for CUDA 12.8); when the environment compiler is newer, configure the whole
build with a supported toolchain, for example a conda GCC 14:

```bash
CC=$GCC14/bin/x86_64-conda-linux-gnu-gcc CXX=$GCC14/bin/x86_64-conda-linux-gnu-g++ \
  cmake -S src/sprtzpp -B build/sprtzpp_cuda -DCMAKE_BUILD_TYPE=Release \
  -DSPRTZPP_ENABLE_CUDA=ON -DSPRTZPP_CUDA_ARCHITECTURES=70 \
  -DCMAKE_CUDA_HOST_COMPILER=$GCC14/bin/x86_64-conda-linux-gnu-g++
```

Do not mix a system GCC 8 CUDA host compiler with a newer C++ compiler: the
old `libstdc++` on the CUDA implicit link path lacks `std::filesystem`.

GCC 8 builds (for example GCC 8.5 with an Open MPI 5 module on an HPC
cluster) are supported. GCC 8 keeps `std::filesystem` in a separate library,
so CMake links `stdc++fs` for GCC < 9.1. GCC 8 has no floating-point
`std::to_chars`; a configure-time check (`SPRTZPP_HAVE_FP_TO_CHARS`) then
selects a fallback that formats floats with the shortest `%.*e` precision
that round-trips through `strtod`, which gives the same shortest
representation as Python `repr`. When NetCDF-C and HDF5 come from a conda
environment, two details matter. First, point `CMAKE_PREFIX_PATH` at a
directory that holds only the NetCDF/HDF5/zlib headers and libraries
(symbolic links), not at the whole environment, so that the conda `mpi.h`
does not shadow the cluster MPI. Second, conda NetCDF-C pulls in libraries
(ICU, libxml2) built against a newer `libstdc++`; link and run with the conda
`libstdc++.so.6`, which stays backward compatible with GCC 8 code. Keep CUDA
`lib64/stubs` off `LD_LIBRARY_PATH` at run time: the stub NVML and CUDA
driver libraries are meant for linking only, and on GPU-less nodes they make
every rank of Open MPI/UCX/hwloc probe CUDA and spawn `lsof`, which raised
the 32-rank `MPI_Init` time from 1.9 s to 7.8 s in
[mpi_scaling.md](mpi_scaling.md).

### Installed layout

| Path under the prefix | Content |
| --- | --- |
| `bin/sprtzpp` | Command-line front end, with an RPATH to the dependency libraries found at build time. |
| `share/sprtzpp/examples/` | `minimal.json`, `wildfire_minimal.json`, `wildfire_mpi.json`. |
| `share/doc/sprtzpp/` | `README.md`, `LICENSE`, `NOTICE`. |
| `include/sprtzpp/`, `lib/libsprtzpp.a` | Development files (`SPRTZPP_INSTALL_DEVELOPMENT`). |
| `lib/cmake/sprtzpp/` | `find_package(sprtzpp)` package; it finds again the MPI, OpenMP and CUDA dependencies used by the build. |

Using the library from another CMake project
(`src/sprtzpp/examples/consumer` is a complete example):

```cmake
find_package(sprtzpp 0.4 REQUIRED)        # -DCMAKE_PREFIX_PATH=<prefix>
target_link_libraries(my_tool PRIVATE sprtzpp::core)
```

`sprtzpp::core` propagates `-ffp-contract=off -fno-fast-math`, so code built on top of it
keeps the bit-reproducibility rules.

`sprtzpp doctor` reports the compiled-in features, the NetCDF-C version, MPI
ranks, OpenMP threads and visible CUDA devices.

## Command Line

```bash
build/sprtzpp/sprtzpp validate examples/minimal.json
build/sprtzpp/sprtzpp run examples/minimal.json --output-dir /tmp/sprtzpp_smoke --interchange netcdf
build/sprtzpp/sprtzpp run examples/wildfire_minimal.json --backend firefront --output-dir /tmp/sprtzpp_fire
OMP_NUM_THREADS=8 mpiexec -n 4 build/sprtzpp/sprtzpp run examples/minimal.json --output-dir /tmp/sprtzpp_mpi --parallel mpi
build/sprtzpp/sprtzpp spritzfire --config examples/wildfire_minimal.json --output-dir /tmp/fire_gpu --gpu-backend cuda
```

WRF downscaling for use case 01, with DEM and land cover written once by the
Python helper:

```bash
BBOX="--south 40.78 --north 40.85 --west 14.18 --east 14.33 --dx 100 --dy 100"
python tools/sprtzpp_terrain_inputs.py $BBOX \
  --dem data/output/high_resolution_wind_field/dem/cop30_naples.tif \
  --land-cover data/output/high_resolution_wind_field/landcover/lc100_naples.tif \
  --output data/output/high_resolution_wind_field/terrain_inputs.nc
build/sprtzpp/sprtzpp spritzmet-wrf --config usecases/01_high_resolution_wind_field/demo/config.json $BBOX \
  --date 20260621Z0000 --hours 24 --download-dir data/wrf/d03 \
  --terrain-inputs data/output/high_resolution_wind_field/terrain_inputs.nc \
  --output data/output/high_resolution_wind_field/wind_cpp.nc
```

Time-frame parallel runs (results identical to serial):

```bash
# 12 OpenMP threads over frames, checkpoint every 6 frames (appended)
OMP_NUM_THREADS=12 build/sprtzpp/sprtzpp spritzmet-wrf --config usecases/01_high_resolution_wind_field/demo/config.json $BBOX \
  --date 20260621Z0000 --hours 24 --download-dir data/wrf/d03 --output /scratch/wind_cpp.nc \
  --decomposition frames --checkpoint-interval 6 --netcdf-deflate-level 1
# 4 ranks x 3 threads
OMP_NUM_THREADS=3 mpiexec -n 4 build/sprtzpp/sprtzpp spritzmet-wrf ... --parallel mpi
```

`spritzmet-wrf` options shared with the Python use-case CLI:
`--decomposition auto|frames|rows`, `--checkpoint-interval N` (default 6,
0 = final write only), `--netcdf-deflate-level 0..9` (default 4).

Every subcommand accepts `--verbose`, `--threads N` (OpenMP threads per rank)
and `--gpu-device ID`. Logs use the same timestamped format as the Python
suite and include elapsed milliseconds, so the wall-clock time of each stage
can be read from the logs.

## Parallel Execution Model

![Hybrid execution model](assets/sprtzpp_parallelism.svg)

- **MPI.** SpritzMet partitions target rows. After the IDW stage the rows are
  gathered and all post-IDW operators (terrain wind adjustment, diagnostic
  10 m wind, thermodynamics, ai/diffusion modes, station residuals, mass
  consistency, log-law profile, below-ground mask) run on the full grid on rank
  0, so the product does not depend on the number of ranks. The Gaussian backend
  partitions receptors (receptor mode) or grid rows (gridded puff mode) and
  gathers on rank 0. The particle backend with the default `numpy` streams
  gives each rank whole sources, using the same per-source seeded streams as
  Python, and sums rank partials in rank order. SpritzFire with the default
  `numpy` streams splits realizations into ceil-sized chunks with seed + rank,
  exactly like the Python MPI path; these fire ensembles are statistically
  equivalent to serial ensembles, and bit-identical between Python and C++ MPI
  runs. With the order-independent streams both stochastic models split the
  work exactly, in Python and C++ alike:
  - Particles (`run.particle_rng_mode = "parallel"`): every rank advects a
    contiguous range of the particle blocks of every source. Point-receptor
    hits are gathered to rank 0 in global particle order and summed pairwise.
    The grid tally is cut into units (grid row, level) of equal cost from
    the global per-row particle counts, each particle is routed (`alltoallv`)
    to the ranks owning its row, and every unit sums its particles in global
    order. The products are bit-identical to serial runs for any rank count.
  - SpritzFire (`fire.rng_mode = "parallel"`): ranks hold balanced blocks of
    global realizations (`FireFront::set_realization_offset`, so every draw
    is keyed by the global realization). Each step whose intensity is read
    (spotting steps, snapshots, the result) max-reduces the rate of spread
    grid over the burning row band (`MPI_Allreduce` with `MPI_MAX`,
    order-free hence exact); other steps need no collective. Snapshots are
    merged from integer burning counts. The products are bit-identical to
    serial runs; ranks without realizations still join every reduction
    (`FireFront::ros_reduction_count`).

  The dense NetCDF-CF products are compressed by all ranks rather than rank 0
  (C++ only; the file content is the same as a serial write).
  - Gaussian grid: the 3 × nz concentration, dry and wet flux maps of each
    output time are dealt cyclically to the ranks and transposed with one
    `alltoallv`. The owners mask and compress them with the variables' own
    filter pipeline (byte shuffle + deflate), and rank 0 stores the encoded
    chunks with HDF5 direct chunk writes.
  - Particle grid (parallel streams): level k is owned by rank k mod size,
    which accumulates the level's cells over the sources in source order and
    compresses its maps.
  - SpritzFire: rank 0 deals the snapshot maps of `fire_probability` and
    `intensity` to the ranks for compression.
  - SpritzMet frames: every rank compresses the map chunks of the frames it
    computed and sends rank 0 those chunks with the frame's shapes and
    metadata only (no raw fields). Rank 0 derives wind speed and direction
    only when it has to encode them itself.

  See [mpi_scaling.md](mpi_scaling.md) for measured multi-node scaling.
  The binary calls `MPI_Init` only when a launcher reports more than one rank
  (or `SPRTZPP_FORCE_MPI_INIT` is set), so a plain or single-task `srun`
  invocation runs serially without an MPI runtime.
- **OpenMP.** Loops over receptors, IDW target nodes, Gaussian grid cells and
  the grid reorder, particle advection, tallies (receptors, bins, levels) and
  fire CA cells, slices of the mass-consistency operator (each slice runs all
  its Jacobi iterations while its planes stay in cache, with unchanged
  per-cell arithmetic), divergence/gradient slices,
  wind speed/direction diagnostics, NetCDF chunk compression and SpritzFire
  CSV formatting. Every loop writes to disjoint cells or uses ordered
  reductions, so results do not depend on the thread count. With the opt-in
  order-independent streams (`run.particle_rng_mode = "parallel"`,
  `fire.rng_mode = "parallel"`) no random stream is serial: each thread draws
  and advects whole particle blocks through all steps, and the SpritzFire
  sweep gives each thread whole rows of the active window across all
  realizations, keeping the per-cell maximum rate of spread in place. The
  default sequential NumPy streams stay serial but are overlapped with
  parallel work without changing the draw order: the particle backend draws
  the displacements of step s + 1 on one thread while the others advect step
  s, and the SpritzFire CA step consumes realization candidate lists in
  realization order while the rest of the team builds the next lists. See
  [openmp_scaling.md](openmp_scaling.md).
- **CUDA.** `puff_grid_kernel` (Gaussian puff concentration grid), `idw_kernel`
  (IDW weight application with the same pairwise summation order) and
  `fire_kernel` (CA step; used only with `fire.rng_mode = "parallel"`, otherwise the
  NumPy-compatible CPU stream is kept). `--gpu-backend auto` falls
  back to the CPU when no device is present, like the Python backend resolver.
- **Time frames.** `spritzmet-wrf` schedules hourly WRF frames: with
  `--decomposition frames` (the `auto` default when frames ≥ ranks, or with
  `--advanced-physics` and more than one frame)
  each rank owns `min(OMP_NUM_THREADS, ceil(frames / ranks))` frames per batch
  (Python applies the same cap to worker processes), downscales them in an
  OpenMP loop over frames (`proc_bind(spread)`), and sends them to rank 0 (MPI
  point-to-point, tag 7100). When there are more threads than frames, each
  frame gets a nested team of `OMP_NUM_THREADS / frames` threads for its own
  kernel loops (Jacobi sweeps, IDW, divergence), so 4 frames still use 8 or 16
  cores. `--decomposition rows` keeps the target-row partition described
  above. The frames of a batch are also read concurrently. NetCDF-C and HDF5
  are not thread-safe, so every `NcFile` call holds one process-wide lock
  (`netcdf_mutex()`), while `NcFile::prefetch` fetches the compressed chunks
  of the gridded WRF variables with HDF5 direct chunk reads under that lock
  and inflates, unshuffles and converts them on the OpenMP team without it
  (`h5direct::read_variables`). The values are those of `nc_get_var_double`;
  variables with other filters, unallocated chunks or non-native types, and
  builds without HDF5, use the ordinary NetCDF-C read.
  The IDW neighbour plan is cached across frames by exact geometry (a
  mutex-protected cache of 8 plans, as Python's LRU). See
  [parallelization.md](parallelization.md#spritzwrf--spritzmet-time-frame-scheduling).
- **I/O.** Rank 0 writes NetCDF atomically (temporary file plus rename). Map
  variables are chunked `(1, 1, ny, nx)` (SpritzFire snapshots `(1, ny, nx)`,
  in Python too), so each chunk holds exactly one map. When sprtzpp is built
  with HDF5 (`hdf5` line of `sprtzpp doctor`, CMake option
  `SPRTZPP_ENABLE_HDF5_DIRECT`, on by default and found next to NetCDF-C),
  NetCDF-C defines the file and writes coordinates and metadata, then the
  map chunks of SpritzMet products, dense concentration fields and SpritzFire
  snapshots are shuffled and deflated by the OpenMP team and stored with HDF5
  direct chunk writes (`include/sprtzpp/h5direct.hpp`). The encoded chunks
  are those of the HDF5 filter pipeline (same filters, level and allocated
  size), so readers see the same file; unsupported pipelines fall back to
  HDF5/NetCDF-C writes. Dense dispersion fields use zlib level 2; a
  single-threaded run, or a build without HDF5, keeps the asynchronous writer
  (`std::async`, one outstanding frame) that overlaps compression of frame t
  with the computation of frame t + 1. `spritzmet-wrf`
  checkpoints every `--checkpoint-interval` frames (default 6, 0 = final only):
  the first write creates the product, later ones append the new frames to the
  unlimited `time` dimension (`append_local_meteorology`), so output I/O is
  O(frames) rather than a rewrite of the growing file. Frames are combined
  with one pre-sized parallel copy per field and the product items refer to
  the combined arrays instead of copying them. Checkpoint appends are
  still compressed by NetCDF-C on one thread; `--netcdf-deflate-level 0`
  removes that cost at the cost of larger files (see
  [performance.md](performance.md)).
- **Profiling.** `--verbose` logs the wall-clock seconds of every model phase
  at the end of a command (`phase spritzmet.write_chunks: 2.1 s (1 calls)`,
  `include/sprtzpp/profile.hpp`); phases that do not shrink with threads are
  the serial fraction.
- **Failures.** An exception on any rank calls `MPI_Abort`
  (`Parallel::abort`), so peers never hang in a collective.

## Results

<!-- sprtzpp-results:begin -->
All eleven use cases were run with both implementations by
`tools/sprtzpp_usecase_parity.sh` and summarised with `tools/sprtzpp_report.py`.
The parity column compares every product (NetCDF, JSON, CSV, GeoJSON) of every
C++ variant against the Python serial product, and the Python MPI product where one exists,
with the default `rtol = atol = 1e-9`.

| Platform | CPU / GPU | Variants | Comparisons | Result |
| --- | --- | --- | ---: | --- |
| Apple M4 Max | 16 cores, macOS, Open MPI | serial, OpenMP 16, MPI 2 | 100 | all pass |
| Xeon Gold 5218 | 2 x 16 cores, Linux, SLURM | serial, OpenMP 32, MPI 4, Python MPI 4 | 100 | all pass |
| Xeon + V100 | 16 cores + Tesla V100-SXM2-32GB, Linux, SLURM | serial, OpenMP 16, CUDA | 33 | all pass |

![Python versus C++ wall-clock time](assets/sprtzpp_timings.png)

#### Apple M4 Max

| Use case | Python serial (s) | C++ serial (s) | C++ OpenMP (s) | C++ MPI (s) | C++ GPU (s) | Best speed-up | Parity | Products | Max abs. diff |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| uc01 | 249.1 | 21.2 | 20.9 | 21.4 | - | 11.9x | pass | 3 | 2.5e-07 |
| uc02 | 33.7 | 20.7 | 20.5 | 21.2 | - | 1.6x | pass | 12 | 7.6e-13 |
| uc02_particles | 34.1 | 17.1 | 17.0 | 17.8 | - | 2.0x | pass | 12 | 7.6e-13 |
| uc03 | 812.2 | 55.9 | 50.8 | 52.5 | - | 16.0x | pass | 3 | 2.5e-06 |
| uc04 | 0.4 | 0.1 | 0.1 | 0.1 | - | 5.6x | pass | 12 | 0.0e+00 |
| uc06a | 0.6 | 0.1 | 0.1 | 0.1 | - | 8.4x | pass | 12 | 0.0e+00 |
| uc06f | 0.4 | 0.1 | 0.1 | 0.1 | - | 6.6x | pass | 9 | 0.0e+00 |
| uc07 | 0.4 | 0.1 | 0.1 | 0.1 | - | 5.6x | pass | 18 | 0.0e+00 |
| uc09 | 0.4 | 0.1 | 0.1 | 0.1 | - | 6.8x | pass | 9 | 0.0e+00 |
| uc10 | 0.3 | 0.1 | - | - | - | 5.2x | pass | 1 | 0.0e+00 |
| uc11 | 0.4 | 0.1 | 0.1 | 0.1 | - | 6.2x | pass | 9 | 0.0e+00 |

#### Xeon Gold 5218

| Use case | Python serial (s) | C++ serial (s) | C++ OpenMP (s) | C++ MPI (s) | C++ GPU (s) | Best speed-up | Parity | Products | Max abs. diff |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| uc01 | 850.0 | 46.7 | 46.9 | 47.6 | - | 18.2x | pass | 3 | 2.5e-07 |
| uc02 | 54.3 | 50.7 | 50.0 | 52.9 | - | 1.1x | pass | 12 | 7.6e-13 |
| uc02_particles | 62.2 | 44.7 | 44.8 | 49.5 | - | 1.4x | pass | 12 | 7.6e-13 |
| uc03 | 2697.0 | 114.1 | 102.8 | 108.5 | - | 26.2x | pass | 3 | 2.5e-06 |
| uc04 | 0.4 | 0.1 | 0.1 | 0.6 | - | 6.7x | pass | 12 | 3.1e-33 |
| uc06a | 1.1 | 0.1 | 0.1 | 0.6 | - | 12.4x | pass | 12 | 0.0e+00 |
| uc06f | 0.5 | 0.1 | 0.0 | 0.6 | - | 14.2x | pass | 9 | 0.0e+00 |
| uc07 | 0.5 | 0.1 | 0.1 | 0.6 | - | 6.5x | pass | 18 | 0.0e+00 |
| uc09 | 0.5 | 0.1 | 0.0 | 0.5 | - | 11.8x | pass | 9 | 0.0e+00 |
| uc10 | 0.4 | 0.0 | - | - | - | 7.2x | pass | 1 | 0.0e+00 |
| uc11 | 0.4 | 0.0 | 0.0 | 0.5 | - | 9.2x | pass | 9 | 0.0e+00 |

#### Xeon + V100

| Use case | Python serial (s) | C++ serial (s) | C++ OpenMP (s) | C++ MPI (s) | C++ GPU (s) | Best speed-up | Parity | Products | Max abs. diff |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| uc01 | 856.0 | 46.7 | 46.8 | - | 47.6 | 18.3x | pass | 3 | 2.5e-07 |
| uc02 | 54.2 | 50.6 | 50.2 | - | 50.2 | 1.1x | pass | 9 | 7.6e-13 |
| uc02_particles | 61.7 | 45.1 | 44.6 | - | 44.8 | 1.4x | pass | 9 | 7.6e-13 |
| uc03 | 2680.8 | 113.9 | 102.2 | - | 106.0 | 26.2x | pass | 3 | 2.5e-06 |
| uc06f | 0.4 | 0.1 | 0.1 | - | 0.2 | 8.3x | pass | 9 | 0.0e+00 |

Reading the tables:

- "Max abs. diff" is the largest absolute difference over all products of a
  case. It mixes units: the 2.5e-7 (use case 01) and 2.5e-6 (use case 03)
  values are wind directions in degrees at near-calm cells, which pass the
  angle-aware test because the wind components agree within 1e-9. Concentration and
  particle products differ by at most 7.6e-13, and seeded fire products are
  identical.
- Use cases 04-11 finish in well under a second in both implementations, so
  their times measure process start-up (interpreter and imports against a
  native binary). MPI start-up dominates their MPI column.
- Use cases 01 and 03 (SpritzWRF/SpritzMet) gain 12-26x from the compiled kernels. Use case 02 is
  bound by zlib compression of the dense 3-D products, which is identical in
  both implementations by design (see I/O above).
- With the default `fire.rng_mode = "numpy"`, the CUDA variant of use case 06f
  logs that the CA kernel requires `rng_mode = "parallel"` and runs the
  bit-compatible CPU stream; its extra 0.1 s is CUDA context creation. The
  parity script now runs use case 09 with `examples/wildfire_scenario_parallel.json`,
  so its CUDA variant exercises the kernel.

#### SpritzFire GPU benchmark

An earlier version of the CUDA CA step allocated device buffers and copied the
whole realizations x ny x nx state at every step, so on a V100 it was no
faster than 16 OpenMP threads (13.4 s for 401 x 401 cells, 64 realizations,
4 h). The step now keeps persistent device buffers, uploads the static fields
once and transfers only the rows of the burning bounding box; the CPU path
gained the same active-window and front-only restrictions. Current Python,
C++ OpenMP, MPI and CUDA timings on macOS, rainbow (RTX 4080 SUPER), sunbow
(RTX PRO 6000 Blackwell) and the E4 V100 node are in
`docs/wildfire_performance.md`; all GPU products are bit-identical to the
Python `parallel`-mode product.

#### Difference maps and products

C++ minus Python for representative fields (all within the parity tolerance):

| Use case 01, 10 m wind speed | Use case 03, `u` |
| --- | --- |
| ![UC01 difference](assets/sprtzpp_diff_uc01_wind10m.png) | ![UC03 difference](assets/sprtzpp_diff_uc03_u.png) |
| **Use case 02, puff concentration** | **Use case 02, particle concentration** |
| ![UC02 puff difference](assets/sprtzpp_diff_uc02_puff.png) | ![UC02 particle difference](assets/sprtzpp_diff_uc02_particles.png) |

![Fire probability difference, 121 x 121, 32 realizations](assets/sprtzpp_diff_fire.png)

C++ products rendered with the unchanged Python `tools/plotter.py`:

| Use case 01, 10 m wind | Use case 02, concentration |
| --- | --- |
| ![UC01 plot](assets/sprtzpp_plot_uc01_wind10m.png) | ![UC02 plot](assets/sprtzpp_plot_uc02_concentration.png) |
<!-- sprtzpp-results:end -->

Multi-node strong scaling on 1–64 MPI processes over two PurpleJeans nodes,
with and without V100 GPUs, is reported in [mpi_scaling.md](mpi_scaling.md):
64 processes run the particle model 11.1×, the Gaussian model 9.1× and
SpritzMet 9.0× faster than one, with every product identical to the serial
one.

## Issues Found and Fixed by the Use-Case Campaign

| Issue | Affected | Fix |
| --- | --- | --- |
| Dense gridded NetCDF output was disabled under MPI: Gaussian and particle runs fell back to one receptor row per grid cell (1,414,116 rows for use case 02), changing the product layout and making SpritzPost very slow. | Python and C++ (C++ Gaussian already gathered rows) | Gaussian: row partition + ordered gather on rank 0. Particles: per-rank dense partials summed on rank 0 in rank order. Both write the serial product (`tests/test_mpi_dense_output.py`). |
| SpritzPost built its receptor object with a linear key lookup per insert (quadratic). | C++ | Receptor keys are unique and sorted, so they are appended directly. |
| Wind direction failed parity in near-calm cells (rel. 3.7e-6) although wind components agreed within 1e-9: direction is ill-conditioned as speed tends to 0, and a relative test is meaningless for angles near 0 degrees. | Parity tool | Direction variables are compared as wrapped angles with the tolerance implied by the component tolerance, `degrees(sqrt(2) (atol + rtol |U|) / |U|)`. |
| `spritzmet_parallel` (`serial` / `mpi-domain`) flagged as a difference between serial and MPI products. | Parity tool | Treated as execution metadata; both implementations write it identically. |
| `MPIEXEC="mpiexec --bind-to none"` was run as one command name. | Parity script | The launcher string is split into words. |
| The opt-in `fire.rng_mode = "parallel"` was not recorded in the product. | C++ | Written as the NetCDF global attribute `rng_mode`. |
| A single-task `srun` set `SLURM_STEP_NUM_TASKS=1` and the binary called `MPI_Init` outside an MPI launch, which aborted on the cluster. | C++ | MPI is initialised only when a launcher reports more than one rank (`OMPI_COMM_WORLD_SIZE`, `PMI_SIZE`, `PMIX_SIZE`, `MV2_COMM_WORLD_SIZE`, `MPI_LOCALNRANKS`, `SLURM_STEP_NUM_TASKS`) or `SPRTZPP_FORCE_MPI_INIT` is set. |
| Every checkpoint rewrote the whole growing product (O(N²) I/O, 2.5× the final write for 24 frames with interval 6). | Python and C++ | Unlimited `time`; checkpoints append only new frames (`append_local_meteorology`), falling back to a rewrite if the file does not match. |
| Default HDF5 chunks spanned eight time steps, so every streamed dense-field write recompressed earlier frames. | Python and C++ | Chunks `(1, 1, ny, nx)`; dense fields at zlib level 2. |
| A rank-local exception under MPI left the other ranks blocked in a collective until the wall-clock limit. | Python and C++ | `MPIContext.abort` / `Parallel::abort` in the CLI error path (`tests/test_parallel_equivalence.py`). |
| Python MPI `rows` applied the row-coupled physics (mass consistency, shear) to row slabs, which changed the field (max abs 171) and its metadata. | Python | Rows are gathered before all post-IDW operators, as in C++. |
| The Python NetCDF writer converted every field to Python lists (`to_payload`) even when writing NetCDF, and wrote in place (a failed checkpoint destroyed the previous one). | Python | Payload built only for JSON; temporary file plus rename as in C++. |
| With fewer frames than `ranks × OMP_NUM_THREADS`, `spritzmet-wrf` ran frames one at a time and used the threads only inside the kernels: 25.7 s with 32 threads vs 9.8 s serial on the E4 Xeon Gold 5218 node (now 3.7 s). | C++ (Python started idle workers) | Frame workers = `min(threads, ceil(frames / ranks))` in both implementations. |
| The resolved GPU backend was not logged, so a silent CPU fallback looked like a slow GPU run. | C++ | `GPU backend: requested=... resolved=... device=...` is logged per rank, including the `auto` to CPU fallback. |
| The MPI fire path used a fixed 4 m/s wind, zero intensity, no snapshots (empty GeoJSON), always NetCDF, and skipped the puff stage of `fire+puff`; under serial fire, every MPI rank wrote the products. | Python, mirrored in C++ | Configured wind, rank-0 intensity, realization-weighted snapshots, interchange honoured, puff stage run, rank-0-only writes. Python MPI and C++ MPI products are bit-identical. |

## Assumptions and Limitations

- Parity is defined against the Python suite of the same version
  (`pyproject.toml` is the single version source, also used by CMake).
- `parallel` fire RNG mode is an opt-in extension implemented in both
  languages (bit-identical between them). It is statistically, not bitwise,
  equivalent to the default `numpy` mode.
- GeoTIFF terrain reading, downloads, backward attribution, satellite
  evaluation and binary legacy exports are Python-only (see above).
- CUDA kernels are compiled with `-fmad=false` to keep bit-reproducibility
  with the CPU path; enabling FMA would be faster but break parity.
- Neither implementation is a regulatory-equivalent model; validation
  requirements in `docs/validation.md` apply to both.

## Production Checklist

1. Build with the same compiler flags used in CI (no fast-math, no FMA contraction).
2. Run `sprtzpp doctor --require-netcdf` (add `--require-mpi` / `--require-cuda` as needed).
3. Run `ctest` and `tests/test_sprtzpp_parity.py` with `SPRTZPP_BIN` set.
4. Run `tools/sprtzpp_usecase_parity.sh` for the use cases you operate and keep `parity.csv`.
5. Archive the `sprtzpp` version and the Python version together with the products.

## References

- Message Passing Interface Forum. (1994). MPI: A message-passing interface standard. International Journal of Supercomputer Applications, 8(3-4), 159-416.
- Dagum, L., and Menon, R. (1998). OpenMP: an industry-standard API for shared-memory programming. IEEE Computational Science and Engineering, 5(1), 46-55.
- Nickolls, J., Buck, I., Garland, M., and Skadron, K. (2008). Scalable parallel programming with CUDA. Queue, 6(2), 40-53.
- Rew, R., and Davis, G. (1990). NetCDF: an interface for scientific data access. IEEE Computer Graphics and Applications, 10(4), 76-82. https://doi.org/10.1109/38.56302
- Marsaglia, G., and Tsang, W. W. (2000). The ziggurat method for generating random variables. Journal of Statistical Software, 5(8), 1-7. https://doi.org/10.18637/jss.v005.i08
- Salmon, J. K., Moraes, M. A., Dror, R. O., and Shaw, D. E. (2011). Parallel random numbers: as easy as 1, 2, 3. Proceedings of the International Conference for High Performance Computing, Networking, Storage and Analysis (SC11). https://doi.org/10.1145/2063384.2063405
- Higham, N. J. (1993). The accuracy of floating point summation. SIAM Journal on Scientific Computing, 14(4), 783-799. https://doi.org/10.1137/0914050
- Goldberg, D. (1991). What every computer scientist should know about floating-point arithmetic. ACM Computing Surveys, 23(1), 5-48. https://doi.org/10.1145/103162.103163
- Sandve, G. K., Nekrutenko, A., Taylor, J., and Hovig, E. (2013). Ten simple rules for reproducible computational research. PLOS Computational Biology, 9(10), e1003285. https://doi.org/10.1371/journal.pcbi.1003285

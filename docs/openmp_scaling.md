# OpenMP scaling of the C++ models

## Scientific scope

This page measures shared-memory strong scaling of four `sprtzpp` models on one
Slurm compute node:

- SpritzWRF → SpritzMet three-dimensional WRF downscaling;
- the Spritz Lagrangian particle backend;
- the Spritz Gaussian puff model;
- the SpritzFire cellular-automaton ensemble.

Each model runs with 1, 2, 4 and 8 OpenMP threads, one thread per physical
core. The page explains what limited the speed-up, how the parallel
implementation was changed, and how much each change gained. Two rounds of
work are reported: the first kept every random stream sequential; the second
([Order-independent random streams and concurrent WRF reads](#order-independent-random-streams-and-concurrent-wrf-reads))
adds opt-in parallel random streams for the particle and fire models and
reads WRF frames concurrently. Every
multi-threaded product is compared with the single-threaded one, and every
optimised product is compared with the product of the unmodified code. All
of them are identical. The results describe computational performance only
and say nothing about the scientific skill of the models.

## Host and method

| Item | Value |
| --- | --- |
| Host | Rainbow: AMD Ryzen 9 9900X, 12 cores (SMT off), 62 GB RAM, Linux |
| Scheduler | Slurm 23.11, `--nodes=1 --ntasks=1 --cpus-per-task=8 --exclusive` |
| Toolchain | GCC, CMake `Release`, no fast-math or FMA contraction; NetCDF-C and HDF5 from conda-forge |
| Pinning | `OMP_PROC_BIND=close`, `OMP_PLACES=cores(N)`, `OMP_DYNAMIC=false`; affinity logged with `OMP_DISPLAY_AFFINITY=TRUE` |
| Statistic | median wall-clock time of 3 runs per thread count |
| Parity | `tools/sprtzpp_compare.py` (`rtol = atol = 1e-9`) between N-thread and 1-thread products, and between optimised and baseline 1-thread products |

Slurm on this host does not bind tasks to CPUs (`TaskPlugin=task/none`), so
OpenMP does the pinning. The second round also confines each benchmark to an
explicit core mask (`taskset -c`) of eight cores that no foreign process is
using; libgomp builds `cores(N)` from that mask, so thread i runs on the i-th
core of the mask. Each listed core runs exactly one thread, and with
SMT disabled every thread has a physical core of its own.
Rainbow is shared, and other users can start processes outside Slurm.
The batch script therefore waits until no foreign process uses more than
half a core before it starts measuring, and logs the load average before
and after. A round measured while 8 foreign processes were running was
discarded; it showed SpritzFire taking 6.6 s at 8 threads instead of 1.6 s.
Even one foreign process is enough to skew results, because the kernel can
place it on a pinned core.

The workloads are set by `tools/sprtzpp_openmp_scaling.py`:

| Model | Command | Workload |
| --- | --- | --- |
| `spritzmet` | `sprtzpp spritzmet-wrf` | Use case 03 domain: 601 × 351 cells at 100 m, 55 levels, advanced physics, 80 mass-consistency iterations, 4 hourly meteo@uniparthenope WRF d03 frames from `20240619Z1000` |
| `particles` | `sprtzpp run --backend particles` | Use case 02: 401 × 401 cells, 35 levels, 24 hourly outputs, 500 000 particles per output |
| `gaussian` | `sprtzpp run --backend gaussian` | Use case 02 grid as above, dense NetCDF-CF concentration, dry and wet deposition fields |
| `spritzfire` | `sprtzpp run --backend firefront` | `examples/wildfire_scenario.json` scaled to 801 × 801 cells, 128 realizations, 12 h |

`--rng-mode` selects the random streams of the particle and fire workloads:
`numpy` (the NumPy-compatible sequential streams, the default of both models)
or `parallel` (`run.particle_rng_mode = "parallel"` and
`fire.rng_mode = "parallel"`, the default of the tool). The first round used
the sequential streams throughout.

## Results of the first round (sequential random streams)

Median wall-clock seconds, speed-up `S(N) = T(1) / T(N)` and efficiency
`E(N) = S(N) / N`. Both rows were measured in the same Slurm job on a quiet
node. The baseline is the code before this work (commit `883f552`). Parity is
`ok` for every N > 1, and the optimised single-threaded products equal the
baseline products (`max_abs = 0` for every file).

| Model | Code | 1 | 2 | 4 | 8 | S(8) | E(8) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SpritzMet (WRF) | baseline | 30.07 | 25.11 | 22.89 | 22.79 | 1.32 | 0.16 |
| SpritzMet (WRF) | optimised | 30.14 | 16.55 | 9.99 | **6.91** | **4.36** | 0.55 |
| Spritz particles | baseline | 22.31 | 18.38 | 16.35 | 15.53 | 1.44 | 0.18 |
| Spritz particles | optimised | 18.27 | 10.13 | 6.07 | **5.27** | **3.47** | 0.43 |
| Spritz Gaussian | baseline | 21.65 | 14.71 | 11.66 | 9.83 | 2.20 | 0.28 |
| Spritz Gaussian | optimised | 20.21 | 10.45 | 6.10 | **3.81** | **5.30** | 0.66 |
| SpritzFire | baseline | 4.25 | 3.12 | 2.47 | 2.25 | 1.89 | 0.24 |
| SpritzFire | optimised | 4.36 | 2.75 | 1.97 | **1.62** | **2.69** | 0.34 |

At 8 threads the optimised code is 3.3× (SpritzMet), 2.9× (particles), 2.6×
(Gaussian) and 1.4× (SpritzFire) faster than the baseline. The serial runs
are unchanged or faster.

![Speed-up, baseline and optimised](assets/openmp_scaling/rainbow_speedup.png)

![Parallel efficiency, baseline and optimised](assets/openmp_scaling/rainbow_efficiency.png)

A first optimisation round reached 3.81× for SpritzMet and 3.79× for
Gaussian. Its 8-thread profiles exposed a memory-bound Jacobi solver and a
serial buffer reset, and the second round (items 4 and 5 below) removed both.
After that, the remaining serial phases are a few tenths of a second each and
most of them are bound by the random streams, so further rounds would gain
little.

## Order-independent random streams and concurrent WRF reads

The first round left three serial phases: the sequential random streams of
the particle and fire models and the WRF read of SpritzMet. The second round
removed them.

1. **Particle block streams** (`run.particle_rng_mode = "parallel"`). The
   particles of each source and output are cut into fixed blocks of
   `run.particle_rng_block_size` particles (default 4096). Block b draws from
   its own NumPy `Generator(PCG64(SeedSequence(seed, spawn_key=(b,))))`
   (Salmon et al., 2011; L'Ecuyer et al., 2017), first the initial
   travel/height/spread values and then the three displacements of every
   step. Block boundaries depend only on the particle count, so a block is
   drawn and advected by one OpenMP thread, start to finish, and the result
   does not depend on the thread count. The Python reference draws the same
   blocks in the same order, so Python and C++ products are identical. The
   mode changes the random numbers (the results are statistically equivalent
   to the sequential stream), so it is opt-in and recorded in the NetCDF
   global attributes `particle_rng_mode` and `particle_rng_block_size`.
2. **Fire sweep by rows.** `fire.rng_mode = "parallel"` (counter-based draws,
   already available) now sweeps the burning window by rows: each thread
   owns whole rows and keeps the per-cell maximum rate of spread in place, so
   the per-realization buffer that was allocated, zeroed and reduced at every
   step is gone. The slope tables and the latitude/longitude grid of the fire
   domain are built in parallel. Results are unchanged.
3. **Concurrent WRF reads.** The frames of a SpritzMet batch load on
   concurrent threads. NetCDF-C and HDF5 are not thread-safe, so every
   library call takes one process-wide lock. The large WRF variables are
   prefetched under that lock as raw compressed chunks
   (`H5Dread_chunk`), and the team then inflates, unshuffles and converts
   them to double outside the lock. The decoded values are the values
   NetCDF-C returns (same filters, same scale/offset handling), so the
   products are byte-identical. Variables with other filters or layouts use
   the ordinary NetCDF-C path.
4. **Fewer copies.** Frame fields are moved, not copied, into the batch, the
   4-D product arrays are assembled with parallel block copies, and fire
   snapshots are moved into the result and concatenated in parallel.

All four models were measured in one Slurm job on a quiet node (no foreign
process used more than half a core) with cores 0–7 as the core mask:
the previous code (commit `61cc868`), the new code with sequential NumPy
streams, and the new code with parallel streams. Median of 3 runs, seconds:

| Model | Code | 1 | 2 | 4 | 8 | S(8) | E(8) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SpritzMet (WRF) | previous | 30.09 | 16.55 | 9.93 | 6.83 | 4.40 | 0.55 |
| SpritzMet (WRF) | new | 29.44 | 15.61 | 8.85 | **5.75** | **5.12** | 0.64 |
| Spritz particles | previous | 18.24 | 10.11 | 6.06 | 5.26 | 3.47 | 0.43 |
| Spritz particles | new, NumPy streams | 17.60 | 9.54 | 5.52 | 4.77 | 3.69 | 0.46 |
| Spritz particles | new, parallel streams | 17.60 | 9.37 | 5.16 | **3.26** | **5.40** | 0.68 |
| Spritz Gaussian | previous | 20.23 | 10.45 | 6.09 | 3.81 | 5.31 | 0.66 |
| Spritz Gaussian | new | 20.27 | 10.44 | 6.09 | 3.81 | 5.31 | 0.66 |
| SpritzFire | previous | 4.35 | 2.75 | 1.96 | 1.61 | 2.71 | 0.34 |
| SpritzFire | new, NumPy streams | 4.23 | 2.55 | 1.72 | 1.37 | 3.09 | 0.39 |
| SpritzFire | new, parallel streams | 3.21 | 2.02 | 1.43 | **1.24** | 2.59 | 0.32 |

SpritzMet and Gaussian have no random streams, so the "new" rows use the
parallel setting without effect. Parity is `ok` for every N > 1: each
multi-threaded product equals the 1-thread product, also with parallel
streams. The new code with sequential streams (and SpritzMet and Gaussian)
gives products identical to the previous code (`max_abs = 0` for every
file), and `tests/test_sprtzpp_parity.py` passes on Rainbow, so the parallel
particle streams are bit-identical between Python and C++ on Linux.

![Speed-up: previous code, new code with NumPy and parallel streams](assets/openmp_scaling/rainbow_rng_speedup.png)

![Parallel efficiency: previous code, new code with NumPy and parallel streams](assets/openmp_scaling/rainbow_rng_efficiency.png)

At 8 threads the parallel particle streams cut the run from 5.26 s to
3.26 s (1.6× faster) and raise the speed-up from 3.47 to 5.40: advection
falls from 2.66 s to 1.37 s, because no thread waits for a sequential draw.
SpritzMet gains 1.19× at 8 threads: the read of 4 frames falls from
0.95 s to 0.34 s and the product write from 3.41 s to 3.07 s. The SpritzFire parallel mode is
the fastest at every thread count (1.24 s against 1.61 s at 8 threads), but
its speed-up is lower: the row sweep also made the single-threaded run 26 %
faster (3.21 s against 4.35 s), and about 0.4 s of the 8-thread wall time is
process start, configuration and meteorology setup that does not scale. The
Gaussian model was not changed in this round.

Per-phase profiles of the new code, 1 → 8 threads (seconds):

| Model | Phase | Previous code | New code |
| --- | --- | ---: | ---: |
| SpritzMet | WRF read, 4 frames (wall) | 0.96 → 0.95 | 0.91 → 0.34 |
| SpritzMet | product write | 18.31 → 3.41 | 17.90 → 3.07 |
| Particles (parallel streams) | advection | 10.30 → 2.66 | 10.19 → 1.37 |
| Particles (parallel streams) | release | in advection | 0.31 → 0.07 |
| SpritzFire (parallel streams) | CA sweep | 2.29 → 0.48 | 1.58 → 0.32 |
| SpritzFire | product write | 0.65 → 0.25 | 0.57 → 0.20 |

The remaining serial work at 8 threads is the NetCDF definition and the
small variables (SpritzMet), the tally and dense output of each step
(about 1.4 s for particles), and process start-up plus the ordered commit of the fire
transitions.

## Where the time went (first round)

`--verbose` makes sprtzpp log the wall-clock time of every model phase
(`include/sprtzpp/profile.hpp`), for example
`phase spritzmet.write_chunks: 2.5 s (1 calls)`. A phase that does not shrink
as threads are added belongs to the serial fraction `s`, which bounds the
speed-up at `1 / (s + (1 - s) / N)` (Amdahl, 1967). The baseline profiles at
1 → 8 threads showed these serial phases:

| Model | Phase | Baseline 1 → 8 threads (s) | Optimised 1 → 8 threads (s) |
| --- | --- | ---: | ---: |
| SpritzMet | NetCDF write (compression) | 18.1 → 18.1 | 18.3 → 3.4 |
| SpritzMet | downscaling of 4 frames (wall) | 10.3 → 3.0 | 10.2 → 1.9 |
| SpritzMet | WRF read | 0.97 → 0.97 | 0.97 → 0.97 |
| Gaussian | grid evaluation | 19.2 → 5.0 | 18.5 → 2.2 |
| Gaussian | grid reorder | 1.4 → 2.8 | 0.73 → 0.19 |
| Particles | setup | 3.9 → 3.9 | 0.06 → 0.06 |
| Particles | advection | 10.4 → 3.7 | 10.3 → 2.6 |
| Particles | tally | 2.8 → 2.8 | 3.0 → 0.51 |
| Particles | output | 3.6 → 3.6 | 3.4 → 0.59 |
| SpritzFire | CA candidates + draws | 2.35 → 0.63 | 2.54 → 0.48 |
| SpritzFire | product write | 0.72 → 0.72 | 0.65 → 0.26 |

The baseline column comes from the profiler added to the unmodified kernels.
SpritzMet's remaining serial part at 8 threads is about 2.3 s of 6.5 s: the
WRF read, assembling the 4-D fields and the NetCDF definition. That part caps
its speed-up near 5 on this workload. The particle model is capped by its
sequential random stream: at 8 threads, advection takes about as long as one
thread needs to draw the displacements.

## Optimisations (first round)

All changes keep the arithmetic of every cell and the order of every
reduction and random draw. Products are therefore bit-identical for any
thread count and identical to those of the code before optimisation. The
Python reference implementation is unchanged except for SpritzFire chunking,
which keeps the storage layout of both implementations the same.

1. **Parallel NetCDF-4 compression.** NetCDF-C, through the HDF5 filter
   pipeline, deflates every chunk on the calling thread. This was the largest
   serial phase: 18 s of SpritzMet's 30 s single-threaded run, and the whole
   SpritzFire product write. Sprtz products store one horizontal `(ny, nx)`
   map per chunk, so the chunks are independent. sprtzpp now works as
   follows:
   - NetCDF-C defines the file (dimensions, CF attributes, coordinates,
     filters) and closes it;
   - `h5direct::MapWriter` reopens it with HDF5;
   - the OpenMP team byte-shuffles and zlib-deflates batches of map chunks in
     parallel;
   - the encoded chunks are stored with `H5Dwrite_chunk` in map order.

   The encoding is the one the HDF5 shuffle and deflate filters apply, so
   the file has the same values, layout, filters and allocated size, and any
   NetCDF/HDF5 reader opens it unchanged (Rew and Davis, 1990; Folk et al.,
   2011). Datasets with another filter pipeline, chunk shape or element type
   fall back to ordinary HDF5 writes. Builds without HDF5 keep the NetCDF-C
   path. This is controlled by the CMake option `SPRTZPP_ENABLE_HDF5_DIRECT`
   (on by default) and reported on the `hdf5` line of `sprtzpp doctor`.
2. **No writer thread competing for cores.** The Gaussian model overlapped the
   compression of frame t with the computation of frame t + 1 on a
   `std::async` thread. That thread inherits the binding of the master thread
   and shares core 0 with OpenMP thread 0, which slowed the whole team (the
   grid reorder took 2.8 s at 8 threads against 1.4 s serial). With parallel
   compression, frames are written synchronously by the team. Single-threaded
   runs keep the overlapped writer, because they have no team to share the
   compression with.
3. **SpritzMet frames with nested teams.** Four WRF frames on eight threads
   left four cores idle. Frames now run on spread places (`proc_bind(spread)`)
   with a nested team of `threads / frames` threads each
   (`omp_set_max_active_levels(2)`). The wind-speed and wind-direction
   diagnostics, the divergence and the potential-gradient subtraction run in
   parallel over `(y, x)` slices.
4. **Cache-blocked Jacobi relaxation.** The mass-consistency solver (Sherman, 1978) swept the
   whole 3-D potential once per iteration (80 times per frame). That is
   memory-bound, and two threads per frame gained nothing. The stencil couples
   cells of one slice only, so each slice now runs all its iterations while
   its planes stay in cache. The per-cell arithmetic is unchanged. Wind
   operator time at 8 threads fell from 8.5 s to 5.4 s (summed over frames).
5. **Gaussian grid buffers.** Each output step allocated, zeroed and copied
   six full `(ny, nz, nx)` buffers on one thread. Rank-local buffers are now
   reused across steps, and the reorder reads them directly when there is a
   single MPI rank. The grid reorder fell from 1.39 s to 0.19 s at 8 threads.
6. **Particle backend.** Dense grid output used to build 5.6 million grid
   receptor objects and a string set to tell grid receptors from point
   receptors; it now uses an id test. The following work is now parallel:
   - plume rise, particle weights and the bin coordinates;
   - point receptors (summed serially in receptor order);
   - the per-level dense tally.

   Particle displacements come from one sequential NumPy-compatible random
   stream. One thread draws the numbers for step s + 1 while the rest of the
   team advects step s (`omp single nowait` with double-buffered draws), so
   the draw order is unchanged.
7. **SpritzFire pipeline.** The CA sweep now precomputes the transition
   probability, rate of spread and arrival time of each candidate. The
   sequential realization draws no longer run after the sweep. An ordered
   consumer applies realization r as soon as its candidate list is ready.
   Meanwhile, the other threads claim later realizations from an atomic
   counter, and the consumer builds lists itself while it waits.
   `fire_probability` and `intensity` are chunked one snapshot per chunk in
   both implementations, so they use the parallel compression of item 1. The
   CSV rows are formatted in parallel blocks and written in order, which
   gives a byte-identical file.

## Output maps and animations

The maps below were drawn by `tools/plotter.py` from the single-threaded
products of the final run; every multi-threaded product is identical to them.

| Model | Map (last output) | Animation |
| --- | --- | --- |
| SpritzMet 10 m wind speed and vectors, UC03 domain, 2024-06-19 10–13 UTC | ![SpritzMet wind](assets/openmp_scaling/spritzmet_wind_speed_10m.png) | [GIF](assets/openmp_scaling/spritzmet_wind_speed_10m.gif) |
| Spritz Gaussian near-ground concentration (log scale), UC02 | ![Gaussian concentration](assets/openmp_scaling/gaussian_concentration.png) | [GIF](assets/openmp_scaling/gaussian_concentration.gif) |
| Spritz particles near-ground concentration (log scale), UC02 | ![Particle concentration](assets/openmp_scaling/particles_concentration.png) | [GIF](assets/openmp_scaling/particles_concentration.gif) |
| SpritzFire probability of fire arrival, 128 realizations | ![Fire probability](assets/openmp_scaling/spritzfire_probability.png) | [GIF](assets/openmp_scaling/spritzfire_probability.gif) |
| SpritzFire ensemble arrival time | ![Fire arrival time](assets/openmp_scaling/spritzfire_arrival_time.png) | |

![SpritzMet 10 m wind animation](assets/openmp_scaling/spritzmet_wind_speed_10m.gif)

![SpritzFire probability animation](assets/openmp_scaling/spritzfire_probability.gif)

## Reproduce

Build, then run the benchmark on one node (repository root, data under `data/`):

```bash
cmake -S src/sprtzpp -B build/sprtzpp -DCMAKE_BUILD_TYPE=Release
cmake --build build/sprtzpp -j
```

```bash
srun -N1 -c 8 --exclusive taskset -c 0-7 python tools/sprtzpp_openmp_scaling.py --sprtzpp build/sprtzpp/sprtzpp --threads 1,2,4,8 --repeat 3 --rng-mode parallel --output-dir data/output/openmp_scaling/rng-parallel --label rainbow-parallel-rng --plot
```

The tool writes `scaling.csv`, `scaling.json`, `scaling.md`, the two charts
and one log per run into the output directory, and keeps the 1-thread
products. Without WRF files in `--wrf-dir` it writes a synthetic WRF-like
series, so the benchmark runs offline. Charts that compare several runs come
from `report` mode:

```bash
python tools/sprtzpp_openmp_scaling.py report docs/assets/data/openmp_scaling_rainbow_previous.csv docs/assets/data/openmp_scaling_rainbow_rng_numpy.csv docs/assets/data/openmp_scaling_rainbow_rng_parallel.csv --output docs/assets/openmp_scaling/rainbow_rng --title "sprtzpp OpenMP, Rainbow"
```

A batch script for the full measurement:

```bash
#!/usr/bin/env bash
#SBATCH --job-name=sprtzpp-omp
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --exclusive
#SBATCH --time=02:00:00
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export PYTHONPATH="$PWD/src" MPLBACKEND=Agg
# One thread per core of an explicit mask; the tool sets OMP_PROC_BIND=close
# and OMP_PLACES=cores(N), which libgomp builds from this mask.
CORES=0-7
for mode in parallel numpy; do
  taskset -c "$CORES" python tools/sprtzpp_openmp_scaling.py --sprtzpp build/sprtzpp/sprtzpp --threads 1,2,4,8 --repeat 3 \
    --rng-mode "$mode" --output-dir "data/output/openmp_scaling/rng-$mode" --label "$(hostname -s)-$mode" --plot
done
for f in data/output/openmp_scaling/rng-*/*_omp[18]_r0.log; do grep phase "$f"; done
```

The data behind this page is in `docs/assets/data/openmp_scaling_*.csv`.

## Assumptions and limitations

- Strong scaling on one node with fixed problem sizes. Larger grids, more
  particles or more realizations raise the parallel fraction (Gustafson,
  1988).
- The default random streams of the particle and fire models stay sequential
  and NumPy-compatible, so default results do not change. They are
  overlapped with parallel work but set the floor of the particle model at
  8 threads. The opt-in `run.particle_rng_mode = "parallel"` and
  `fire.rng_mode = "parallel"` remove that floor; they give different,
  statistically equivalent results, recorded in the NetCDF metadata,
  identical for every thread count and between Python and C++.
- WRF library calls are serialised by one lock (NetCDF-C/HDF5 is not
  thread-safe); only the chunk decoding of large shuffle/deflate variables
  runs in parallel. The NetCDF definition step and small variables are
  written by one thread.
- Checkpoint appends of `spritzmet-wrf` still compress through NetCDF-C on
  one thread.
- Parallel compression needs the HDF5 library that NetCDF-C uses, at version
  1.10.3 or newer. Without it, results are the same and only the write is
  serial.
- Measurements come from one shared host. Timings on other CPUs, memory
  systems or file systems will differ.

## Production checklist

- Check `sprtzpp doctor` for the `hdf5 ok … direct chunk writes` line.
- Pin threads (`OMP_PROC_BIND=close`, `OMP_PLACES=cores`) and request whole
  cores (`--cpus-per-task`, `--exclusive`).
- Run the benchmark once on the target node; keep the thread count where the
  efficiency stays above about 0.5.
- Confirm parity (`parity = ok` in `scaling.md`) before trusting a new build.
- Use `--verbose` phase profiles to find the serial fraction of a new
  workload.

## References

- Amdahl, G. M. (1967). Validity of the single processor approach to achieving large scale computing capabilities. Proceedings of the AFIPS Spring Joint Computer Conference, 30, 483-485.
- L'Ecuyer, P., Munger, D., Oreshkin, B., and Simard, R. (2017). Random numbers for parallel computers: requirements and methods, with emphasis on GPUs. Mathematics and Computers in Simulation, 135, 3-17.
- Salmon, J. K., Moraes, M. A., Dror, R. O., and Shaw, D. E. (2011). Parallel random numbers: as easy as 1, 2, 3. Proceedings of the International Conference for High Performance Computing, Networking, Storage and Analysis (SC11), 16:1-16:12.
- Gustafson, J. L. (1988). Reevaluating Amdahl's law. Communications of the ACM, 31(5), 532-533.
- Dagum, L., and Menon, R. (1998). OpenMP: an industry-standard API for shared-memory programming. IEEE Computational Science and Engineering, 5(1), 46-55.
- Rew, R., and Davis, G. (1990). NetCDF: an interface for scientific data access. IEEE Computer Graphics and Applications, 10(4), 76-82.
- Folk, M., Heber, G., Koziol, Q., Pourmal, E., and Robinson, D. (2011). An overview of the HDF5 technology suite and its applications. Proceedings of the EDBT/ICDT 2011 Workshop on Array Databases, 36-47.
- Sherman, C. A. (1978). A mass-consistent model for wind fields over complex terrain. Journal of Applied Meteorology, 17(3), 312-319.

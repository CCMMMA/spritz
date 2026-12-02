# Performance and parallel scaling

## Scientific Scope

This page reports measured wall-clock performance of the Python reference
suite (`sprtz`) and the C++17 implementation (`sprtzpp`) on the didactic use
cases and on a controlled SpritzWRF → SpritzMet scaling benchmark. It also
explains where the time goes and how to configure parallel runs. Performance
work never changes results: every timing below comes from a product that
passed the parity gate (bit-identical across Python execution modes,
`rtol = atol = 1e-9` for C++), and the CI workflows re-check this on every
change.

![Frame decomposition](assets/spritzmet_frame_decomposition.svg)

## Hosts and method

| Host | CPU | Logical CPUs | Memory / GPU | Toolchain |
|---|---|---:|---|---|
| Apple M4 Max | Apple M4 Max (12 performance + 4 efficiency cores) | 16 | macOS, Homebrew Open MPI, netCDF-C | Python 3.14 venv, AppleClang + libomp |
| rainbow | AMD Ryzen 9 9900X | 24 | RTX 4080 SUPER | micromamba conda-forge env (Python 3.12, netCDF-C 4.10, Open MPI, GCC) |
| sunbow | AMD Ryzen 9 9900X | 12 | RTX PRO 6000 Blackwell | same micromamba env |
| E4 cluster, node `wn01` | 2 × Intel Xeon Gold 5218 (16 cores each) | 32 | SLURM `norm-wn`, exclusive node | same micromamba env, `sbatch` job |

The remote environments are user-local (no root): `micromamba` installs
conda-forge `libnetcdf`, `hdf5`, `openmpi`, `cmake`, a C++ compiler, and the
Python dependencies under `~/sprtz-bench`. `sprtzpp` is built with
`-DCMAKE_PREFIX_PATH=$CONDA_PREFIX`. On every host, the same script builds
`sprtzpp`, runs `ctest`, `tests/test_sprtzpp_parity.py`,
`tests/test_parallel_equivalence.py`, and `tests/test_spritzmet_idw_plan.py`,
then runs the benchmark. All tests passed on all four hosts.

**Benchmark workload** (`tools/sprtz_parallel_benchmark.py`, offline): a
synthetic 24-hour WRF-like series on an 80 × 80 × 6 grid with structured
winds, T2, RH2 and rain is downscaled to a 241 × 201 × 6 local grid at 250 m
with the advanced physics (shear constraint, Richardson scaling, mass
consistency). Two regimes are measured:

* **default product**: 50 mass-consistency iterations, zlib level 4,
  checkpoint every 6 frames, i.e. what a user gets without tuning;
* **compute-bound**: 400 mass-consistency iterations and
  `--netcdf-deflate-level 0`, which isolates the parallel compute.

Each variant runs as a fresh process (interpreter or MPI launch included) and
its product is compared with the Python serial product.

## Use-case results: before and after

![Use-case wall-clock before and after](assets/performance_usecases.png)

| Use case | Implementation | Before | After | Main changes |
|---|---|---:|---:|---|
| UC01, 24 h WRF → 100 m grid | Python serial | 258.7 s | 12.6 s | exact tiled IDW search, geometry-keyed plan cache, frame pipeline |
| UC01, 12 h | C++ serial | 7.1 s | 3.6 s | IDW plan cache, map chunking, frame pipeline |
| UC02 Gaussian puff, 24 h, 201 × 201 × 35 field | Python / C++ serial | 35.3 s / 21.7 s | 2.3 s / 2.1 s | one HDF5 chunk per map, zlib level 2, asynchronous writer, vectorised PROJ |
| UC02 particles | Python / C++ serial | 35.8 s / 17.9 s | 4.9 s / 2.2 s | same output path changes |
| UC05 sailing forecast | Python | 218 s | 18 s | NetCDF written from arrays; JSON is a manifest instead of 4 GB of nested lists |

UC03 (601 × 351 grid, 4 frames, 1.2 GB product) is dominated by compression:
Python 41 s at level 4 vs 21.5 s at level 0 (14.9 s with 4 frame processes).
C++ takes 7.6 s serial, 3.1 s with OpenMP 12, and 2.3 s with MPI 4 at level 0.
UC04 and UC06–UC11 are sub-second configurations; their pipelines run end to
end in about 12 s each, mostly interpreter start-up and plotting.

## Parallel scaling

### Default product

![Default product matrix](assets/performance_matrix.png)

![Default product scaling](assets/performance_scaling.png)

With the default product, all parallel modes are bounded by serial work on
rank 0: reading WRF files (serial in Python; sprtzpp now reads frames
concurrently and inflates their chunks in parallel) and above all
zlib compression in HDF5, which takes 1.7 s of the 2.05 s C++ OpenMP run on
the M4 Max (12 h case; 0.33 s at deflate level 0). C++ OpenMP still gains
1.4–1.8×. These matrix runs predate the parallel chunk compression of
sprtzpp; see [openmp_scaling.md](openmp_scaling.md) for C++ OpenMP scaling
with it. Python worker processes gain up to 1.2× because each worker
rebuilds the IDW plan and frames are pickled back to the parent. MPI on a
single node pays launcher start-up (about 1 s) and frame transfer, so it is
slower than OpenMP or processes on one node. The E4 MPI rows of the default matrix were re-run with the shared-memory transport (`matrix_ob1` in the data directory). With the UCX default, every launch was about 21 s slower. MPI is the tool for multi-node
jobs and for workloads whose per-frame compute dominates.

### Compute-bound

![Compute-bound matrix](assets/performance_compute_matrix.png)

![Compute-bound scaling](assets/performance_compute_scaling.png)

When per-frame compute dominates, the frame decomposition scales as intended:

| Host | Python serial | Python processes | Python MPI frames 4 | C++ serial | C++ OpenMP | C++ MPI frames 4 | C++ hybrid |
|---|---:|---:|---:|---:|---:|---:|---:|
| Apple M4 Max | 9.99 s | 2.49 s (4.0×, 12 w) | 3.76 s (2.7×) | 4.37 s (2.3×) | **0.81 s (12.3×, 12 t)** | 1.41 s (7.1×) | 0.82 s (12.3×, 4 × 3) |
| rainbow | 8.07 s | 3.54 s (2.3×, 16 w) | 5.75 s (1.4×) | 7.35 s (1.1×) | 1.72 s (4.7×, 16 t) | 4.64 s (1.7×) | 3.78 s (2.1×, 4 × 4) |
| sunbow | 8.09 s | 3.19 s (2.5×, 12 w) | 5.93 s (1.4×) | 7.30 s (1.1×) | 1.61 s (5.0×, 12 t) | 4.78 s (1.7×) | 3.62 s (2.2×, 4 × 3) |
| E4 wn01 | 27.36 s | 6.22 s (4.4×, 16 w) | 10.80 s (2.5×) | 11.87 s (2.3×) | 3.13 s (8.7×, 16 t) | 4.68 s (5.8×) | 3.24 s (8.4×, 4 × 4) |

Speed-ups are relative to Python serial on the same host. C++ OpenMP is
5.4× faster than C++ serial on the M4 Max and 3.8× on the Xeon node. On the
Xeon node, MPI runs used the shared-memory transport described in the
tuning guide. On the Ryzen hosts the C++ serial
kernel gains less over NumPy (1.1× vs 2.3× on the M4 Max). This was not
profiled further; a likely cause is that NumPy's runtime SIMD dispatch uses
the Zen 5 AVX-512 units for the array sweeps, while `sprtzpp` is built for
generic x86-64 without FMA or fast-math to keep bit-level parity. OpenMP still
gives 4–5× over C++ serial. `rows` decomposition does not help here, by
design: only the IDW stage is row-parallel, and the mass-consistency solver
runs on the gathered grid on rank 0. Use `rows` only for a few very large
frames; inside a rank, Python kernel threads parallelise the solver planes.
Frames are processed in batches of `ranks × workers`, so use a worker count
that divides the number of frames. With 24 frames, 16 workers leave a 16 + 8
imbalance that is visible on rainbow; 8 or 12 workers do not.

## Where the time goes

![Batch pipeline and costs](assets/spritzmet_streaming_pipeline.svg)

The serial fraction is the sum of the WRF read, the IDW plan build (once per
geometry), the rank-0 gather, and the compressed write. By Amdahl's law
(Amdahl, 1967), it caps the speed-up at `1 / (s + (1 - s)/p)`. For the default
product, `s ≈ 0.6`, which matches the measured 1.4–1.7×. Raising the compute
per frame (larger grids, more solver iterations, DEM/land-cover physics) or
removing compression lowers `s`, and the frame decomposition then scales with
the worker count (Gustafson, 1988).

Profiling the original code identified these bottlenecks, all fixed in both
implementations unless noted:

1. **IDW neighbour search** (Python): a dense distance matrix per field and
   frame. It is now an exact tiled k-NN search with a geometry-keyed plan cache
   ([numerical_model.md](numerical_model.md#spritzmet-wrf-downscaling)).
2. **Checkpoint rewrites**: the product was rewritten after every frame, which
   is O(N²) I/O. Checkpoints now append to an unlimited `time` dimension, so
   I/O is O(N). Rainbow, Python serial: 10.8 s → 5.8 s; C++ serial: 10.3 s → 5.1 s.
3. **HDF5 chunking**: default chunks spanned eight time steps, so streamed
   writes recompressed earlier frames. Chunks are now `(1, 1, ny, nx)`.
4. **Python MPI rows**: physics ran on row slabs (wrong field, max abs error
   171). Rows are now gathered before the physics, as in C++.
5. **Mass consistency** (Python): the Jacobi planes run in parallel threads
   with bit-identical arithmetic (2.45 s → 0.57 s with 12 threads in UC03).
6. **Unused payload** (Python): every NetCDF write also converted all
   fields to Python lists.
7. **MPI failure handling**: a rank-local exception left the other ranks
   blocked. The CLI now aborts the job.
8. **Frame-worker cap**: with fewer frames than `ranks × threads`, C++ fell
   back to fine-grained kernel threading, which took 25.7 s with 32 threads vs
   9.8 s serial on E4. Workers are now `min(threads, ceil(frames / ranks))`;
   8 frames on 12 threads run at 9.9× Python serial on the M4 Max.
9. **UC05**: 4 GB of pretty-printed JSON written twice, then parsed back to
   build the NetCDF file.
10. **Serial HDF5 compression** (C++): NetCDF-C deflates every chunk on the
    calling thread. sprtzpp now compresses the `(ny, nx)` map chunks of
    SpritzMet, dense concentration and SpritzFire products with the OpenMP
    team and stores them with HDF5 direct chunk writes, giving byte-identical
    encoded chunks. Together with the other OpenMP changes listed in
    [openmp_scaling.md](openmp_scaling.md), this moves the C++ speed-up at
    8 threads on Rainbow from 1.3–2.2× to 2.7–5.3×. Python still compresses
    serially through netCDF4.
11. **Sequential random streams and WRF reads** (C++): the opt-in
    `run.particle_rng_mode = "parallel"` block streams and the row-parallel
    `fire.rng_mode = "parallel"` sweep remove the sequential draws, and WRF
    frames are read concurrently with chunk decoding on the OpenMP team. At
    8 threads on Rainbow the particle model reaches 5.4× (3.26 s, against
    5.26 s with the sequential stream), SpritzMet 5.1× (5.75 s, against
    6.83 s) and SpritzFire 1.24 s (against 1.61 s); see
    [openmp_scaling.md](openmp_scaling.md).
12. **Multi-node MPI** (C++): exact MPI splits for the particle and fire
    models, output maps compressed by all ranks and stored with HDF5 direct
    chunk writes, shape-only SpritzMet frames, a deferred SpritzFire rate of
    spread reduction and a start-up fix (CUDA stubs off the run-time path).
    On two 32-core PurpleJeans nodes, 64 processes run the particle model
    11.1×, the Gaussian model 9.1× and SpritzMet 9.0× faster than one; see
    [mpi_scaling.md](mpi_scaling.md).

## Tuning guide

| Situation | Python | C++ |
|---|---|---|
| Laptop or workstation, many hours | `--thread-backend processes --threads-per-rank N` | `OMP_NUM_THREADS=N` |
| One long frame, large grid | `--thread-backend threads` (mass-consistency planes) | `OMP_NUM_THREADS=N --decomposition rows` |
| Multi-node | `srun -n R … --parallel mpi --decomposition frames`, one rank per node, processes inside | `OMP_NUM_THREADS=N srun -n R … --parallel mpi` |
| Scratch output, archive later | `--netcdf-deflate-level 0`, then `nccopy -d 4` | same |
| Resilience vs speed | `--checkpoint-interval 6` (append, cheap); `0` for final write only | same |

Results are identical in every row, so choose by wall-clock and memory alone.

**MPI start-up with conda-forge Open MPI.** On the E4 cluster node, the
conda-forge Open MPI 5 defaults to the UCX transport, which probes CUDA and
InfiniBand devices in `MPI_Init`. That added about 20 s to every launch on the
compute node (2.6 s vs 0.58 s on the login node). For single-node runs, select
the shared-memory transport:

```bash
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader OMPI_MCA_mtl=^ofi
```

For multi-node runs, use the site's MPI module and `srun` rather than the conda
launcher.
Rank 0 holds the full time series in memory (one `time × z × y × x` cube per
field) before the final metadata pass.

## Reproduce

```bash
# Matrix and chart on the current machine (Python + C++)
python tools/sprtz_parallel_benchmark.py --output-dir data/output/parallel_benchmark/$(hostname -s)/matrix \
  --hours 24 --wrf-nx 80 --wrf-ny 80 --nx 241 --ny 201 --workers 12 --ranks 4 \
  --sprtzpp build/sprtzpp/sprtzpp --plot
# Compute-bound regime
python tools/sprtz_parallel_benchmark.py --output-dir data/output/parallel_benchmark/$(hostname -s)/compute_matrix \
  --hours 24 --wrf-nx 80 --wrf-ny 80 --nx 241 --ny 201 --workers 12 --ranks 4 \
  --mass-consistency-iterations 400 --extra-args "--netcdf-deflate-level 0" --sprtzpp build/sprtzpp/sprtzpp
# Charts and tables of this page
python tools/sprtz_benchmark_report.py data/output/parallel_benchmark/mac_m4max="Apple M4 Max" \
  data/output/parallel_benchmark/rainbow="rainbow (Ryzen 9 9900X)" --output-dir docs/assets
```

The raw `benchmark.csv`/`benchmark.json` files behind the charts are in
`docs/assets/data/benchmarks/`, and the per-host tables of every variant are in
[assets/performance_tables.md](assets/performance_tables.md). The `benchmark` GitHub Actions workflow runs
a smaller matrix weekly and on demand, and publishes the table in the job
summary. Shared CI runners are noisy, so use those numbers for trends only.

## Continuous integration

| Workflow | Jobs |
|---|---|
| `python.yml` | Python 3.10–3.13 on Linux plus macOS: compile, pytest, smoke runs, release hygiene. Parallel-equivalence job with Open MPI + mpi4py and a small benchmark. Offline use-case pipelines. Serial fallback without optional dependencies. |
| `cpp.yml` | Linux build with MPI, OpenMP and NetCDF: ctest, Python parity, parallel equivalence (OpenMP/MPI/hybrid/abort), benchmark artifact, install and `find_package` consumer, minimal preset. ASan + UBSan job. macOS OpenMP build. CUDA compile check. |
| `release.yml` | Calls `python.yml` and `cpp.yml` and publishes the sdist, wheel and Linux `sprtzpp` tarball only if both pass. |
| `benchmark.yml` | Weekly/manual Python vs C++ scaling benchmark with the table in the job summary. |

## Assumptions and Limitations

- Timings are single runs on otherwise idle machines; the remote hosts were
  shared, so expect ±10 % run-to-run variation.
- The synthetic benchmark has no DEM or land cover. Terrain physics adds
  per-frame compute and improves parallel efficiency.
- Compression remains a serial floor in both implementations. HDF5 does not
  compress chunks in parallel through netCDF-C, and parallel NetCDF (PnetCDF
  or HDF5 MPI-IO) is not used because rank-0 writing keeps products
  bit-identical and simple to validate.
- Python frame workers rebuild the IDW plan in each process. Plans are cheap
  relative to a 24-frame run but visible on short runs.

## Production checklist

- Run `tests/test_parallel_equivalence.py` (with `SPRTZPP_BIN` for C++) on the
  target system before production.
- Benchmark one representative day with `tools/sprtz_parallel_benchmark.py` or
  the real case, then choose the mode from the tuning guide.
- Keep `--checkpoint-interval` at or above 1 for long jobs. The append path
  makes it cheap.
- Archive with compression even when computing uncompressed.

## References

- Amdahl, G. M. (1967). Validity of the single processor approach to achieving large scale computing capabilities. Proceedings of the AFIPS Spring Joint Computer Conference, 30, 483-485.
- Gustafson, J. L. (1988). Reevaluating Amdahl's law. Communications of the ACM, 31(5), 532-533.
- Shepard, D. (1968). A two-dimensional interpolation function for irregularly-spaced data. Proceedings of the 1968 23rd ACM National Conference, 517-524.
- Sherman, C. A. (1978). A mass-consistent model for wind fields over complex terrain. Journal of Applied Meteorology, 17(3), 312-319.
- Rew, R., and Davis, G. (1990). NetCDF: an interface for scientific data access. IEEE Computer Graphics and Applications, 10(4), 76-82.
- Dagum, L., and Menon, R. (1998). OpenMP: an industry-standard API for shared-memory programming. IEEE Computational Science and Engineering, 5(1), 46-55.
- Gropp, W., Lusk, E., Doss, N., and Skjellum, A. (1996). A high-performance, portable implementation of the MPI message passing interface standard. Parallel Computing, 22(6), 789-828.
- Dalcin, L., Paz, R., and Storti, M. (2005). MPI for Python. Journal of Parallel and Distributed Computing, 65(9), 1108-1115.
- Harris, C. R., Millman, K. J., van der Walt, S. J., et al. (2020). Array programming with NumPy. Nature, 585, 357-362.

# MPI scaling of the C++ models

## Scientific scope

This page measures distributed-memory strong scaling of four `sprtzpp`
models on up to 64 MPI processes over two Slurm compute nodes, with and
without GPUs:

- SpritzWRF → SpritzMet three-dimensional WRF downscaling;
- the Spritz Lagrangian particle backend;
- the Spritz Gaussian puff model;
- the SpritzFire cellular-automaton ensemble.

Each model runs on 1, 2, 4, 8, 16, 32 and 64 MPI processes with one OpenMP
thread each, so every process owns one physical core. The page explains what
limited the speed-up, how the parallel implementation was changed, and how much
each change gained. Every N-process product is compared with the 1-process
product, and every GPU product with the CPU one. All of them agree within the
parity tolerance, and the stochastic models are bit-identical. The results
describe computational performance only and say nothing about the scientific
skill of the models.

## Host and method

| Item | Value |
| --- | --- |
| Host | PurpleJeans cluster (E4): `wn01`-`wn04` and `gn01`-`gn04`, each 2 × Intel Xeon Gold 5218 (2 × 16 cores, SMT off), the `gn` nodes with 4 × NVIDIA Tesla V100-SXM2-32GB |
| Partitions | `low-wn` for the CPU runs (2 nodes), `low-gn` for the GPU runs (2 nodes, 4 GPUs each) |
| Scheduler | Slurm 23.11, `--nodes=2 --ntasks-per-node=32 --exclusive` |
| Toolchain | module `gcc-8.5.0/ompi-5.0.11` (system GCC 8.5, Open MPI 5.0.11, UCX 1.23, PMIx 5.0.1), CUDA 12.8 (`sm_70`) for the GPU build, CMake `Release`, no fast-math or FMA contraction; NetCDF-C 4.10.1 and HDF5 2.2.0 from conda-forge |
| Launcher | `mpiexec --map-by core --bind-to core -n N`: ranks fill the cores of the first node, then the second (N = 64) |
| GPUs | `--gpu-backend cuda`; rank r uses device `r mod 4` of its node |
| Statistic | median wall-clock time of 3 runs per process count, including MPI start-up and all output |
| Parity | `tools/sprtzpp_compare.py` (`rtol = atol = 1e-9`) between N-process and 1-process products, and between GPU and CPU 1-process products |
| Storage | products on the NFS home file system (`/home`, NFS 4.2), as in production |

The workloads are those of `tools/sprtzpp_mpi_scaling.py` (the same inputs as
[openmp_scaling.md](openmp_scaling.md), with larger ensembles):

| Model | Command | Workload |
| --- | --- | --- |
| `spritzmet` | `sprtzpp spritzmet-wrf` | Use case 03 domain: 601 × 351 cells at 100 m, 55 levels, advanced physics, 80 mass-consistency iterations, 24 hourly meteo@uniparthenope WRF d03 frames from `20240731Z1000` (3.3 GB NetCDF-CF product) |
| `particles` | `sprtzpp run --backend particles` | Use case 02: 401 × 401 cells, 35 levels, 24 hourly outputs, 2 000 000 particles per output |
| `gaussian` | `sprtzpp run --backend gaussian` | Use case 02 grid as above, dense NetCDF-CF concentration, dry and wet deposition fields |
| `spritzfire` | `sprtzpp run --backend firefront` | `examples/wildfire_scenario.json` scaled to 801 × 801 cells, 128 realizations, 12 h |

The particle and fire workloads use the order-independent random streams
(`run.particle_rng_mode = "parallel"`, `fire.rng_mode = "parallel"`), so
their MPI splits are exact (see below). The particle model has no CUDA
kernels and is not part of the GPU sweep.

The `low-wn` partition was fully occupied by another user's jobs when the
work started. The tuning runs below therefore used single free nodes
(`gn` nodes through `low-gn`, then `wn02`), which have the same CPUs; the
final CPU sweep ran on `low-wn` as planned.

## What limited the speed-up, and what changed

The first runs (1, 2 and 4 processes on small workloads) exposed one
correctness problem and several serial sections. Each change below was
measured, kept only if all products stayed identical, and the test repeated.

1. **SpritzFire MPI products differed from serial runs.** Each rank drew its
   realizations from `seed + rank`, which is statistically, not bitwise,
   equivalent to a serial ensemble. With `fire.rng_mode = "parallel"` the
   draws are now keyed by the global realization: ranks hold balanced blocks
   of realizations, max-reduce the per-step rate of spread grid over the
   burning row band, and merge snapshots from integer burning counts
   ([firefront_mpi.md](firefront_mpi.md)). The products are bit-identical to
   serial runs for any number of processes, in Python and C++. The default
   `numpy` mode keeps the documented `seed + rank` exception.
2. **The particle model did not use MPI for one source.** Ranks owned whole
   sources, so the single UC02 source ran on rank 0 and the run got slower
   with more ranks (14.4 s, 17.2 s and 19.3 s on 1, 2 and 4 processes). With
   parallel streams the ranks now split the particle blocks of every source.
   Point receptors are summed in global particle order, and the grid tally is
   cut into (row, level) units of equal cost whose particles are routed to
   their owners with one `alltoallv`. The products are bit-identical to
   serial runs ([parallelization.md](parallelization.md#exact-block-split-with-parallel-streams)).
3. **Rank 0 compressed every output map.** NetCDF-4 stores each `(y, x)` map
   as one deflated chunk. Under MPI, rank 0 gathered all values and
   compressed every map on its single core while the other ranks waited.
   This cost 12.2 s of a 20.9 s particle run on 32 processes, and it gave
   the Gaussian model a speed-up of only 1.7 on 8 processes. Now every rank
   compresses the maps it owns with the variables' own filter pipeline (byte
   shuffle + deflate), and rank 0 stores the encoded chunks with HDF5 direct
   chunk writes:
   - Gaussian: 3 × 35 maps per output, dealt cyclically and transposed from
     row blocks with one `alltoallv`;
   - particles: level k on rank k mod N;
   - SpritzFire: snapshot maps dealt by rank 0;
   - SpritzMet: each rank compresses the frames it computed.

   The stored bytes are those of a serial write. On 32 processes the
   Gaussian model ran in 3.9 s inside the program against 54.3 s on one
   process.
4. **MPI start-up took 7.8 s on 32 processes.** The CUDA module puts
   `cuda-12.8.0/lib64/stubs` on `LD_LIBRARY_PATH`. On nodes without a GPU
   driver, Open MPI, UCX and hwloc then load the stub `libnvidia-ml.so` in
   every rank, which prints a warning, runs `lsof` and probes CUDA. A single
   process took 0.44 s without MPI and 1.7 s with `MPI_Init`. With the stub
   directory removed from the run-time path (it is needed only for linking),
   32 processes start in 1.9 s. Transport settings (`pml ob1`, `UCX_TLS`,
   `accelerator null`) changed little. The Gaussian time on 32 processes
   fell from 11.7 s to 6.0 s.
5. **SpritzMet rank 0 handled raw values it did not need.** With 24
   frames on 24 processes, rank 0 spent 85 s writing while the others
   waited. Three things happened on its single core:
   - it computed `wind_speed` and `wind_from_direction` (an `atan2` per
     element, 278 million values for 24 frames), although the ranks had
     already sent those maps compressed;
   - it received the raw fields of every frame next to their encoded chunks
     (10.4 s for 23 frames on 16 processes);
   - it concatenated them in memory (2 s).

   The derived fields are now computed only when their values are needed.
   When every map of a frame travels encoded, the ranks send only the
   frame's shapes and metadata. A write that would still need the missing
   values (a refused direct chunk write) stops with an error instead of
   writing wrong data.
6. **SpritzMet frame decomposition** (`--decomposition auto`) now picks whole
   frames whenever the row-coupled advanced physics is enabled and there is
   more than one frame. A row split would run that physics on rank 0 alone.
7. **SpritzFire reduced the rate of spread grid after every CA step.** The
   max-reduced grid is read only by the fireline intensity, which only
   spotting, snapshots and the result use. The reduction now runs when a
   step's intensity is first read: without spotting, 49 reductions (one per
   15 min snapshot) instead of 721. Ranks without realizations replay the
   same count (`FireFront.ros_reduction_count`). On 64 processes the
   reduction time fell from 0.96 s to 0.16 s and the run from 5.9–7.7 s to
   5.0 s; on 8 processes the run fell from 5.4 s to 4.5 s. The products are
   unchanged, in Python and C++.
8. **A launch could hang.** Once, 4 of 64 ranks stayed in MPI start-up and
   the run never began. `tools/sprtzpp_mpi_scaling.py` now stops a run after
   `--timeout` seconds (SIGTERM, then SIGKILL) and repeats it up to
   `--retries` times without timing it. In the first SpritzFire sweep with
   change 7, the three 64-process runs took 22–25 s, all of it waiting in
   the reduction on every rank, while four later runs on the same nodes
   took 5.0 s. The point was measured again and the transient is not
   reported as a result.

## Results

Median wall-clock seconds of 3 runs (`docs/assets/data/mpi_scaling_purplejeans_cpu.csv`
and `_gpu.csv`). S(64) is the speed-up and E(64) the parallel efficiency on
64 processes, both against 1 process of the same variant. Every N-process
product matched the 1-process product (`parity ok`), and every GPU 1-process
product matched the CPU one. SpritzMet was also measured on 24 processes,
one per frame.

| Model (CPU, `low-wn`) | 1 | 2 | 4 | 8 | 16 | 24 | 32 | 64 | S(64) | E(64) | parity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| SpritzMet (WRF) | 335.22 | 182.79 | 101.75 | 63.76 | 55.26 | 38.22 | 39.07 | 37.32 | 8.98 | 0.14 | ok |
| Spritz particles | 134.75 | 81.25 | 43.34 | 28.09 | 19.47 | – | 14.14 | 12.14 | 11.10 | 0.17 | ok |
| Spritz Gaussian | 54.87 | 32.41 | 18.77 | 11.45 | 8.39 | – | 6.38 | 6.03 | 9.11 | 0.14 | ok |
| SpritzFire | 8.44 | 6.48 | 5.08 | 4.52 | 4.62 | – | 4.82 | 5.07 | 1.66 | 0.03 | ok |

| Model (GPU, `low-gn`) | 1 | 2 | 4 | 8 | 16 | 32 | 64 | S(64) | E(64) | vs CPU 1 process (best) | parity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| SpritzMet (WRF) | 353.59 | 191.92 | 108.69 | 69.52 | 66.48 | 50.82 | 50.39 | 7.02 | 0.11 | 6.65 (64) | ok |
| Spritz Gaussian | 17.01 | 13.50 | 9.24 | 7.04 | 7.08 | 8.44 | 8.43 | 2.02 | 0.03 | 7.80 (8) | ok |
| SpritzFire | 10.80 | 8.94 | 7.79 | 7.59 | 9.29 | 12.84 | 12.75 | 0.85 | 0.01 | 1.11 (8) | ok |

![Speed-up](assets/mpi_scaling/purplejeans_speedup.png)

![Parallel efficiency](assets/mpi_scaling/purplejeans_efficiency.png)

![Wall-clock time](assets/mpi_scaling/purplejeans_time.png)

How to read the results:

- **Fixed cost.** Every run pays about 1 s for MPI start-up and input reading
  and 1–2 s for launching and finalising ranks on the second node. That is
  2–3 s whatever the work, which bounds the short runs: the Gaussian model
  spends 4.4 s inside the program on 64 processes, of a 6.0 s wall time.
- **Particles** scale best (11.1× on 64 processes). On 32 processes, rank 0
  spends 3.5 s advecting, 4.2 s in the tally (0.7 s point receptors, 1.4 s
  routing with `alltoallv`, 1.6 s kernel sums, 0.4 s cell sums) and 0.8 s
  compressing output.
- **SpritzMet** gains 5.3× up to 8 processes. With 24 frames, 16 processes
  hold 1 or 2 frames each, so 16 is barely faster than 8. 24 processes hold
  one frame each (38 s), and more processes cannot help because the
  decomposition is by whole frames. The rest is the rank-0 write of the
  3.3 GB product to NFS.
- **SpritzFire** is short (8.4 s serial, 5.5 s of it CA sweeps and output).
  It is fastest on 8 processes (4.5 s); beyond that the fixed cost
  dominates.
- **GPUs.** The Gaussian kernel runs 3.2× faster on one V100 than on one
  core and reaches 7.8× the CPU 1-process time on 8 processes (one per GPU
  over two nodes). It slows down when 8 or 16 ranks share each GPU (context
  creation, serialised kernels). The CUDA paths of SpritzMet and SpritzFire
  cover only part of each step, and host-device copies cancel the gain on
  this workload. Their GPU runs take 1.05–1.35× (SpritzMet) and
  1.3–2.5× (SpritzFire) the CPU times at the same process count. Use
  one rank per GPU, and the CPU build for SpritzMet and SpritzFire on
  these nodes.

## Output maps and animations

The maps below were drawn by `tools/plotter.py` from the 1-process products;
every N-process and GPU product agrees with them within the parity tolerance
(the particle and fire products bit for bit).

| Model | Map (last output) | Animation |
| --- | --- | --- |
| SpritzMet 10 m wind speed and vectors, UC03 domain, 2024-07-31 10 UTC to 2024-08-01 09 UTC | ![SpritzMet wind](assets/mpi_scaling/spritzmet_wind_speed_10m.png) | [GIF](assets/mpi_scaling/spritzmet_wind_speed_10m.gif) |
| Spritz Gaussian near-ground concentration (log scale), UC02 | ![Gaussian concentration](assets/mpi_scaling/gaussian_concentration.png) | [GIF](assets/mpi_scaling/gaussian_concentration.gif) |
| Spritz particles near-ground concentration (log scale), UC02, 2 000 000 particles per output | ![Particle concentration](assets/mpi_scaling/particles_concentration.png) | [GIF](assets/mpi_scaling/particles_concentration.gif) |
| SpritzFire probability of fire arrival, 128 realizations | ![Fire probability](assets/mpi_scaling/spritzfire_probability.png) | [GIF](assets/mpi_scaling/spritzfire_probability.gif) |
| SpritzFire ensemble mean arrival time | ![Fire arrival time](assets/mpi_scaling/spritzfire_arrival_time.png) | |

![SpritzMet 10 m wind animation](assets/mpi_scaling/spritzmet_wind_speed_10m.gif)

![Spritz particles concentration animation](assets/mpi_scaling/particles_concentration.gif)

![SpritzFire probability animation](assets/mpi_scaling/spritzfire_probability.gif)

## Reproduce

Build the CPU and CUDA variants (GCC 8 notes in [sprtzpp.md](sprtzpp.md#build-and-install)):

```bash
cmake -S src/sprtzpp -B build/sprtzpp -DCMAKE_BUILD_TYPE=Release
cmake --build build/sprtzpp -j
```

```bash
cmake -S src/sprtzpp -B build/sprtzpp_cuda -DCMAKE_BUILD_TYPE=Release -DSPRTZPP_ENABLE_CUDA=ON -DSPRTZPP_CUDA_ARCHITECTURES=70
cmake --build build/sprtzpp_cuda -j
```

Run the CPU sweep, then the GPU sweep, inside two-node allocations:

```bash
sbatch -p low-wn -N 2 --ntasks-per-node=32 --exclusive --wrap "python tools/sprtzpp_mpi_scaling.py --sprtzpp build/sprtzpp/sprtzpp --ranks 1,2,4,8,16,32,64 --repeat 3 --output-dir data/output/mpi_scaling/cpu --label purplejeans"
```

```bash
sbatch -p low-gn -N 2 --ntasks-per-node=32 --exclusive --gres=gpu:4 --wrap "python tools/sprtzpp_mpi_scaling.py --sprtzpp build/sprtzpp_cuda/sprtzpp --gpu --cpu-reference data/output/mpi_scaling/cpu/scaling.csv --ranks 1,2,4,8,16,32,64 --repeat 3 --output-dir data/output/mpi_scaling/gpu --label purplejeans"
```

Draw the charts from both tables:

```bash
python tools/sprtzpp_mpi_scaling.py report data/output/mpi_scaling/cpu/scaling.csv data/output/mpi_scaling/gpu/scaling.csv --output docs/assets/mpi_scaling/purplejeans --title "sprtzpp MPI scaling, PurpleJeans"
```

The tool writes `scaling.csv`, `scaling.json`, `scaling.md` and one log per
run (with per-rank phase profiles from `--verbose`) into the output
directory, and keeps the 1-process products (`--keep-products` keeps all).
Keep CUDA `lib64/stubs` off `LD_LIBRARY_PATH` at run time. A run that
exceeds `--timeout` seconds (default 1800) is stopped and repeated up to
`--retries` times (default 2) without being timed.

## Assumptions and limitations

- Times include MPI start-up, input reading and all output on NFS, so they
  are end-to-end wall-clock times, not kernel times.
- SpritzMet distributes whole frames, so it cannot use more processes than
  frames (24 here). Its single rank-0 writer is limited by the file-system
  bandwidth for the 3.3 GB product. Hybrid runs (ranks × OpenMP threads,
  [openmp_scaling.md](openmp_scaling.md)) use the remaining cores.
- The exact MPI splits of the particle and fire models need the opt-in
  `parallel` random streams. With the default `numpy` streams the particle
  model distributes whole sources, and SpritzFire uses `seed + rank`.
- One measurement campaign on one cluster; other interconnects, MPI
  libraries and file systems will move the balance between compute,
  communication and I/O.

## References

- Message Passing Interface Forum. (1994). MPI: A message-passing interface standard. International Journal of Supercomputer Applications, 8(3-4), 159-416.
- Gropp, W., Lusk, E., Doss, N., and Skjellum, A. (1996). A high-performance, portable implementation of the MPI message passing interface standard. Parallel Computing, 22(6), 789-828.
- Gabriel, E., Fagg, G. E., Bosilca, G., Angskun, T., Dongarra, J. J., Squyres, J. M., Sahay, V., Kambadur, P., Barrett, B., Lumsdaine, A., Castain, R. H., Daniel, D. J., Graham, R. L., and Woodall, T. S. (2004). Open MPI: Goals, concept, and design of a next generation MPI implementation. Recent Advances in Parallel Virtual Machine and Message Passing Interface (EuroPVM/MPI 2004), Lecture Notes in Computer Science, 3241, 97-104. https://doi.org/10.1007/978-3-540-30218-6_19
- Amdahl, G. M. (1967). Validity of the single processor approach to achieving large scale computing capabilities. Proceedings of the AFIPS Spring Joint Computer Conference, 30, 483-485. https://doi.org/10.1145/1465482.1465560
- Gustafson, J. L. (1988). Reevaluating Amdahl's law. Communications of the ACM, 31(5), 532-533. https://doi.org/10.1145/42411.42415
- Salmon, J. K., Moraes, M. A., Dror, R. O., and Shaw, D. E. (2011). Parallel random numbers: as easy as 1, 2, 3. Proceedings of the International Conference for High Performance Computing, Networking, Storage and Analysis (SC11). https://doi.org/10.1145/2063384.2063405
- Rew, R., and Davis, G. (1990). NetCDF: an interface for scientific data access. IEEE Computer Graphics and Applications, 10(4), 76-82. https://doi.org/10.1109/38.56302
- Li, J., Liao, W.-k., Choudhary, A., Ross, R., Thakur, R., Gropp, W., Latham, R., Siegel, A., Gallagher, B., and Zingale, M. (2003). Parallel netCDF: A high-performance scientific I/O interface. Proceedings of the ACM/IEEE Supercomputing Conference.
- Trucchia, A., D'Andrea, M., Baghino, F., Fiorucci, P., Ferraris, L., Negro, D., Gollini, A., and Severino, M. (2020). PROPAGATOR: An operational cellular-automata based wildfire simulator. Fire, 3(3), 26. https://doi.org/10.3390/fire3030026

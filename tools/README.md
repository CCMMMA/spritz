# Tools

Miscellaneous developer and maintenance scripts live here when they are not part
of the installable `sprtz` package, documented examples, or public CLI.

| Tool | Purpose |
| --- | --- |
| `plotter.py` | Plot NetCDF-CF products of either implementation (see `docs/plotter.md`). |
| `sprtzpp_compare.py` | Compare Python and C++ (`sprtzpp`) products: dimensions, variables, dtypes, attributes and values (`--rtol`, `--atol`, `--json-report`). Float32 latitude/longitude coordinates accept one float32 ulp (independent geodesy implementations). |
| `sprtzpp_terrain_inputs.py` | Write the DEM and land-cover rasters of a use-case grid to a NetCDF file read by `sprtzpp spritzmet-wrf --terrain-inputs`. |
| `sprtzpp_usecase_parity.sh` | Run use cases with Python and C++ (serial, OpenMP, MPI, CUDA), compare products and record `timings.csv` and `parity.csv`. |
| `sprtzpp_report.py` | `summary`: Markdown tables and timing chart from parity results; `diffmap`: Python/C++/difference maps of a NetCDF variable. |
| `sprtz_parallel_benchmark.py` | Offline SpritzWRF → SpritzMet scaling benchmark on a synthetic WRF series: Python serial/threads/processes/MPI and C++ serial/OpenMP/MPI/hybrid, with parity checks, CSV/JSON results and an optional chart (see `docs/performance.md`). |
| `sprtz_fire_benchmark.py` | SpritzFire scaling benchmark on a resized `examples/wildfire_scenario.json` (`--nx`, `--realizations`, `--hours`): Python serial / parallel RNG / MPI and C++ serial, OpenMP sweep, MPI, MPI x OpenMP and CUDA (`--gpu cuda`), each checked against its Python reference; writes `fire_benchmark.csv`, `.json` and, with `--plot`, a chart (see `docs/wildfire_performance.md`). |
| `sprtzpp_openmp_scaling.py` | OpenMP strong scaling of the C++ SpritzMet (WRF), Spritz particles, Spritz Gaussian and SpritzFire on one node (`--threads 1,2,4,8`, `OMP_PLACES=cores`, `OMP_PROC_BIND=close`): median of `--repeat` runs, parity of every N-thread product with the 1-thread one, per-phase profiles in the logs, `scaling.csv`/`.json`/`.md` and, with `--plot`, speed-up and efficiency charts; `report` redraws charts from several CSVs (see `docs/openmp_scaling.md`). |
| `sprtzpp_mpi_scaling.py` | MPI strong scaling of the C++ SpritzMet (WRF), Spritz particles, Spritz Gaussian and SpritzFire (`--ranks 1,2,4,8,16,32,64`, `--threads-per-rank`, `--launcher`, default `mpiexec --map-by core --bind-to core`): median of `--repeat` runs, parity of every N-rank product with the 1-rank one, `--gpu` with `--cpu-reference` for the CUDA build (GPU-vs-CPU parity and speed-up), per-phase profiles in the logs, `scaling.csv`/`.json`/`.md`; `report` draws speed-up, efficiency and time charts from several CSVs (see `docs/mpi_scaling.md`). |
| `sprtz_benchmark_report.py` | Charts and Markdown tables of `docs/performance.md` from per-host benchmark directories and `docs/assets/data/usecase_before_after.csv`. |

None of these tools access the network. See `docs/sprtzpp.md`.

# Spritz didactic use cases

This folder contains executable, step-by-step tutorials. They are intentionally **outside** the `src/sprtz` package and are not installed as suite modules. Each use case imports the production Spritz APIs, but the scenario logic remains here so users can read, copy, adapt, and teach from it without changing the core suite.

## Prerequisites

From the repository root:

```bash
python -m pip install -e .[netcdf,viz]
sprtz doctor --require-netcdf
```

## C++ execution

The numerical stages of the use cases can also be run with the C++
implementation `sprtzpp` (`docs/sprtzpp.md`). To run a use case with both
implementations, compare the products and time them:

```bash
cmake -S src/sprtzpp -B build/sprtzpp && cmake --build build/sprtzpp -j
SPRTZPP_BIN=build/sprtzpp/sprtzpp UCS="uc01 uc02" tools/sprtzpp_usecase_parity.sh data/output/sprtzpp_parity
```

## Shared vertical-coordinate convention

WRF/SpritzMet-driven dispersion use cases keep gridded concentration
`field_z_levels` in the meteorological vertical reference, normally altitude
above mean sea level. Source `height_agl_m` remains a release height above local
ground and is converted with the DEM when a terrain/GEO product is supplied.
Terrain-aware gridded outputs write zero concentration where an ASL `field_z`
level is below the local DEM.

## Shared-memory and multicore execution

The use cases can run on laptops, workstations, and single-node servers without
MPI by using the shared-memory execution path. This is the recommended mode for
teaching, debugging, small production tests, and multicore workstation runs.

Install the scientific extras first:

```bash
python -m pip install -e .[netcdf,viz]
sprtz doctor --require-netcdf
```

For CPU-only multicore runs, pin BLAS/OpenMP libraries so they do not
oversubscribe the cores used by Spritz workers:

```bash
export SPRITZ_THREADS=8
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
```

Run a use-case step in shared-memory mode:

```bash
python usecases/01_high_resolution_wind_field/demo/step_01_downscale_wind.py \
  --parallel serial \
  --thread-backend auto \
  --threads-per-rank ${SPRITZ_THREADS:-8}
```

Run the wildfire/arson concentration step on multicore CPU:

```bash
python usecases/02_wildfire_arson_effects/demo/step_03_run_model.py \
  --backend particles \
  --parallel serial \
  --thread-backend auto \
  --threads-per-rank ${SPRITZ_THREADS:-8} \
  --gpu-backend numpy
```

On a single workstation with one CUDA GPU, keep the process count at one and use
CUDA for dense array kernels:

```bash
python usecases/02_wildfire_arson_effects/demo/step_03_run_model.py \
  --backend particles \
  --parallel serial \
  --thread-backend auto \
  --threads-per-rank ${SPRITZ_THREADS:-8} \
  --gpu-backend auto
```

For multi-GPU or multi-node runs, use MPI and normally assign one MPI rank per
GPU:

```bash
mpiexec -n 4 python usecases/02_wildfire_arson_effects/demo/step_03_run_model.py \
  --backend particles \
  --parallel mpi \
  --thread-backend serial \
  --gpu-backend auto
```

Recommended execution modes:

| Environment | `--parallel` | `--thread-backend` | `--gpu-backend` | Notes |
|---|---|---|---|---|
| laptop, small test | `serial` | `serial` or `auto` | `numpy` | Most reproducible debugging mode. |
| multicore workstation | `serial` | `auto` | `numpy` | Shared-memory CPU execution. |
| workstation with one GPU | `serial` | `auto` | `auto` | GPU kernels where available; CPU fallback otherwise. |
| single node, many CPU cores | `mpi` or `serial` | `auto` | `numpy` | Avoid core oversubscription. |
| multi-GPU node | `mpi` | `serial` or `auto` | `auto` | Prefer one MPI rank per GPU. |
| HPC cluster | `mpi` | `auto` | `auto` | Use scheduler `cpus-per-task` and GPU binding. |

For deterministic comparisons, first run a small serial baseline and then
compare a parallel run:

```bash
python usecases/02_wildfire_arson_effects/demo/step_03_run_model.py \
  --backend gaussian \
  --parallel serial \
  --thread-backend serial \
  --gpu-backend numpy

mpiexec -n 2 python usecases/02_wildfire_arson_effects/demo/step_03_run_model.py \
  --backend gaussian \
  --parallel mpi \
  --thread-backend auto \
  --threads-per-rank 2 \
  --gpu-backend numpy
```

Use shared-memory mode when the complete input and output products fit
comfortably in one node's memory. Use MPI when the receptor grid, source
catalog, particle count, SpritzMet grid, or Firefront ensemble is too large for
one process or when a cluster scheduler allocates multiple nodes/GPUs.

For lightweight tests or classroom demonstrations without WRF data, each relevant script provides a synthetic-data option. For real runs, use the meteo@uniparthenope WRF5 d03 archive URL pattern documented in the use-case folders.

High-resolution WRF/SpritzMet preparation workflows can also save a
`CALMET.DAT`-compatible binary export for model evaluation. Use case 01 exposes
this with `--calmet-dat`. Use case 02 reuses the prepared SpritzMet NetCDF
meteorology for both particle and Gaussian dispersion, and can write
clean-room CALPUFF-style concentration binary sidecars with `--calpuff-binary`
when external comparison workflows need a binary concentration grid.

Script-facing date-time values use compact UTC `YYYYMMDDZhhmm` format, for
example `20260601Z0000`. Internal JSON configuration files may still contain
ISO-8601 fields where the Sprtz schema requires them.

All use-case NetCDF products follow the repository's strict NetCDF-CF
convention. Time-dependent NetCDF products must carry a CF `time(time)`
coordinate with absolute UTC units when physical time is known. WRF valid time
comes only from SpritzWRF reading WRF/CF metadata (`Times`, CF `time`, or
explicit global time attributes); use cases must not infer scientific datetimes
from filenames or download paths.

## Data preparation

Use the repository download helpers to prepare shared inputs under `data/`
before running real-area use cases:

```bash
tools/meteouniparthenope-wrf-download.py 20260601Z0000 \
  --hours 24 \
  --domain d03 \
  --data-root data/wrf/d03

python3 tools/copernicus-cop30-dem-download.py \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/dem/cop30_naples.tif

python3 tools/copernicus-lc100-download.py \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/landcover/lc100_naples.tif
```

The WRF downloader prepares NetCDF files for SpritzWRF and SpritzMet. The COP30
downloader prepares a GeoTIFF DEM, and the LC100 downloader prepares the
matching categorical land-cover GeoTIFF. Use both rasters with `--dem` and
`--land-cover` in WRF/SpritzMet downscaling use cases, or through
`sprtz-terrain fetch` when generating standalone GEO products. Install
`sprtz[geo]` when using GeoTIFF inputs.
On shared-IP HPC systems, use the resumable LC100 cache workflow documented in
`docs/copernicus-lc100-download.md`, then pass the cached global TIFF through
`--source-url` for each local crop. Do not commit or package that 1.7 GB source
raster.
For best `geo.nc` quality, pass the same center, spacing, node count, and
projection to the download helpers and to `sprtz-terrain fetch`; keep
`--buffer-m` positive so the downloaded DEM and land-cover rasters extend beyond
the model-domain edge.

Before a use case calls `tools/plotter.py render3d --terrain .../geo.nc`, build that
GEO file from the same DEM and land-cover rasters and with the same grid center,
spacing, and node count used by the model product:

```bash
sprtz-terrain fetch \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --dem data/dem/cop30_naples.tif \
  --landuse data/landcover/lc100_naples.tif \
  --landuse-mapping copernicus-lc100 \
  --cache-dir output/terrain-cache \
  --output data/output/geo.nc
```

Use-case scripts plot NetCDF intermediate and final products with
`tools/plotter.py` whenever a plottable NetCDF is produced. Workflows with
three-dimensional plume outputs also call `tools/plotter.py render3d` to render the
plume above a DEM-shaped ground surface. The 3-D renderer colors the ground with
a terrain elevation scale by default, can use land-cover classes with
`--ground-color land-cover`, and accepts `--vertical-exaggeration N` with
`N >= 1` for display-only vertical scaling. Generated maps, profile figures,
and 3-D renders are written beside the corresponding use-case outputs. Zero mass
concentration is transparent in plume maps, profile heatmaps, and 3-D renders;
products with longitude/latitude coordinates use those coordinates for 3-D
horizontal tick labels.
See `docs/plotter.md` for direct plotter commands, Cartopy Natural Earth/GSHHS
coastline behavior, 3-D terrain/plume rendering, and optional dependency notes.

## Use-case sequence

## Folder organization

Use cases are organized as numbered scenario folders:

```text
usecases/
  README.md
  common/
    datetime_args.py
    plotting.py
  NN_descriptive_use_case_name/
    demo/
      README.md
      step_*.py
      scenario helper modules and tiny local demo inputs
    pipeline/
      README.md
      pipeline.sh
    workflow/
      README.md
      usecase.wcl
    dagonstar/
      README.md
      workflow.py
```

The `common/` folder contains shared didactic helpers used by multiple
scenarios, such as compact UTC datetime parsing and optional plotting hooks.
Scenario-specific Python modules live inside the matching `demo/` folder next
to the runnable `step_*.py` scripts. Large meteorological, terrain, satellite,
NetCDF, rendered, or operational products belong under `data/` or `output/`,
not in the use-case source tree.

Each numbered use case may contain these subfolders:

| Subfolder | Purpose |
|---|---|
| `demo/` | Runnable, step-by-step local scripts and tiny deterministic inputs for tests and teaching. |
| `pipeline/` | Shell-oriented pipeline entry points for batch or scripted execution from the repository root. |
| `workflow/` | Workflow-control examples for workflow engines or production-style orchestration. |
| `dagonstar/` | Dagonstar workflow adapters and documentation where that execution mode is demonstrated. |

The current numbered use cases are:

1. `01_high_resolution_wind_field` — download or read WRF 1 km data, extract near-surface wind with SpritzWRF, and downscale it to a 100 m SpritzMet grid using both DEM and land cover when supplied.
2. `02_wildfire_arson_effects` — build single- or multi-fire arson/wildfire source scenarios using DEM/LC-aware WRF/SpritzMet wind and precipitation, material presets, source heights, time windows, firefighter actions, side-by-side particle/Gaussian Spritz dispersion, comparison metrics, vertical profile plots, 3-D plume-over-terrain renders, and optional CALPUFF-style concentration binary sidecars.
3. `03_satellite_ai_evaluation` — compare model output with a satellite-derived mask and compute deterministic skill metrics plus a lightweight AI calibration diagnostic.
4. `04_production_incidents` — build catalog-driven production-style incident cases with receptor latitude/longitude and geographic maps.
5. `05_sailing_wind_forecast` — build a high-resolution space-height-time wind forecast product for professional sailing race planning.
6. `06_acerra_waste_to_energy` — run a 12-hour Acerra waste-to-energy chimney screening case starting on 2026-06-01 with a 110 m release height.
7. `06_wildfire_fire_spread` — run a focused SpritzFire cellular-automata fire-spread demonstration.
8. `07_wildfire_fire_and_smoke` — couple fire spread with smoke dispersion in a didactic two-step workflow.
9. `08_firms_satellite_ignition` — demonstrate FIRMS-style satellite ignition inputs without hard-coding credentials.
10. `09_gpu_accelerated_spread` — exercise the optional GPU fire-spread backend with NumPy fallback behavior.
11. `10_backward_plume_origin` — estimate likely plume source regions from concentration evidence.
12. `11_backward_fire_origin` — estimate likely fire ignition regions from observed spread state.

Run the step scripts directly:

```bash
python usecases/01_high_resolution_wind_field/demo/step_01_downscale_wind.py --help
python usecases/02_wildfire_arson_effects/demo/step_01_downscale_wind.py --help
python usecases/02_wildfire_arson_effects/demo/step_02_build_config.py --help
python usecases/02_wildfire_arson_effects/demo/step_03_run_model.py --help
python usecases/03_satellite_ai_evaluation/demo/step_02_evaluate.py --help
python usecases/04_production_incidents/demo/step_01_build_config.py --help
python usecases/04_production_incidents/demo/step_02_run_model.py --help
python usecases/05_sailing_wind_forecast/demo/step_01_build_forecast.py --help
python usecases/06_acerra_waste_to_energy/demo/step_01_build_config.py --help
python usecases/06_acerra_waste_to_energy/demo/step_02_run_model.py --help
```

## Repository boundary

Do not import use cases from `sprtz.usecases`; that namespace does not exist. New didactic cases should be added here as folders with a `README.md`, explicit `step_*.py` scripts, and any tiny synthetic helpers needed for automated tests. Large meteorological, satellite, or NetCDF products must not be committed.

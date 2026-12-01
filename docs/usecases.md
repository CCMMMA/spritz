# Operational use cases

Physics-aware experiments should remain under `usecases/`, call the production
API with explicit `physics_options`, and record divergence metadata as
provenance. See [`spritzmet_physics.md`](spritzmet_physics.md).

## Scientific Scope

This document catalogs Sprtz use cases as didactic scientific workflows. Each use case is treated as an executable example with explicit data requirements, assumptions, and production-readiness limits.

The root-level `usecases/` directory contains documented operational templates. They are meant to be copied into project-specific case folders and version-controlled with event metadata. Each folder exposes explicit `step_*.py` scripts rather than one script that runs the whole case.

## Data Preparation

Operational use cases should prepare meteorology and terrain explicitly under
the repository `data/` tree:

```bash
tools/meteouniparthenope-wrf-download.py 20260601Z0000 \
  --hours 24 \
  --domain d03 \
  --data-root data/wrf/d03

python3 tools/copernicus-cop30-dem-download.py \
  --center-lat 40.85 \
  --center-lon 14.27 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/dem/cop30_naples.tif

python3 tools/copernicus-lc100-download.py \
  --center-lat 40.85 \
  --center-lon 14.27 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/landcover/lc100_naples.tif
```

The WRF files feed SpritzWRF/SpritzMet. Pass the COP30 GeoTIFF as `--dem` and
the LC100 GeoTIFF as `--land-cover` whenever a use case downscales WRF wind and
precipitation; the same rasters also feed `sprtz-terrain fetch` with
`target_categories: "copernicus-lc100"` for standalone GEO products. See
`docs/meteouniparthenope-wrf-download.md`,
`docs/copernicus-cop30-dem-download.md`, and
`docs/copernicus-lc100-download.md`.
On HPC systems where users share an outbound IP, download the global LC100
source once into `data/cache/copernicus-lc100/` and supply that local TIFF with
`--source-url`. This avoids Zenodo per-IP rate limits during GDAL range reads;
the complete resumable procedure is in `docs/copernicus-lc100-download.md`.
For best `geo.nc` quality, use the same grid definition for raster downloads
and `sprtz-terrain fetch`, and keep `--buffer-m` positive so the source rasters
cover the model edges during DEM interpolation and land-cover sampling.

All date-time values passed as script arguments or script parameters use compact
UTC `YYYYMMDDZhhmm` format, such as `20260601Z0000`.

Use-case scripts call `tools/plotter.py` for NetCDF intermediate and final
products when a map can be derived locally. The generated PNG maps are written
beside the use-case outputs; see `docs/plotter.md` for direct commands and
Cartopy coastline options, including Natural Earth and GSHHS coastline sources.

## 01 - High-resolution wind and precipitation downscaling

This use case implements the meteorological preprocessing chain:

```text
meteo@uniparthenope WRF5 d03 or local WRF NetCDF + DEM + land cover -> SpritzWRF -> SpritzMet -> 100 m NetCDF-CF wind and precipitation-rate field
```

It supports direct downloads from:

```text
https://data.meteo.uniparthenope.it/files/wrf5/d03/history/YYYY/MM/DD/wrf5_d03_YYYYMMDDZhh00.nc
```

The default domain is the Bay of Naples bounding box
`14.18,40.78,14.33,40.85` at 100 m spacing, conservatively expanded to exact
grid spacing. Pass `--center-lat --center-lon --nx --ny` when an exact
node-count grid centered on one coordinate is needed. Pass `--dem` and
`--land-cover` to use COP30/LC100-style raster inputs in the SpritzMet wind and
precipitation downscaling step. Pass
`--station-measurements stations.csv` to apply optional weather-station residual
corrections after the selected deterministic, AI, or diffusion downscaling mode.

## 02 - Arson or wildfire effects

This use case consumes the same DEM/LC-aware WRF/SpritzWRF/SpritzMet path as
use case 01, then builds a Spritz scenario from event location, burning
material, source height above ground, start/end datetimes, area,
firefighter-action windows, and emission assumptions. It accepts `generic`,
`paper`, and `plastic` material presets and can expand a JSON list of multiple
fire events into multiple Spritz source records. Step 3 can run particle and
Gaussian backends side by side against the same high-resolution SpritzMet
meteorology, validates matching `time/field_z/field_y/field_x` grids before
comparison, and can write clean-room CALPUFF-style concentration binary
sidecars with `--calpuff-binary`. In the default centered-grid setup, the fire
location is the local projection origin, the middle field cell is `x=0, y=0`,
and both particle and Gaussian gridded concentration outputs carry the same
center-cell geographic coordinates.

## 03 - Satellite and AI-supported model evaluation

This use case evaluates Spritz concentration/deposition output against a satellite-derived mask and reports confusion-matrix metrics, CSI/threat score, false-alarm ratio, probability of detection, and deterministic AI-style calibration output.

## 04 - Production incident catalog

This use case reads a semicolon-delimited incident catalog and builds validated
Spritz configurations with event metadata, local receptors, WGS84 receptor
coordinates, and optional geographic concentration maps. The bundled rows cover
the supplied Acerra `2021_44` incident on 30/07/2021 at 14:00 for 3 hours and
the San Marcellino `2023_14` incident on 14/07/2023 at 15:00 for 3 hours.

## 05 - High-resolution sailing wind forecast

This use case creates a forecast-ready wind product over a latitude/longitude
bounding box, with explicit initialization date at Z00, outlook in hours,
horizontal resolution, vertical resolution, and time resolution. The default
example targets a Bay of Naples race area for precision top class professional
sailing: current UTC day at Z00, 24 hour outlook, bounding box
`14.18,40.78,14.33,40.85`, 100 m horizontal resolution, 10 m vertical
resolution, and 10 minute temporal resolution. The bundled implementation is deterministic and
offline so downstream race-planning tooling can validate the full
space-height-time schema before authoritative forecast data are connected.

## 06 - Acerra waste-to-energy chimney screening

This use case creates a 12-hour point-source chimney scenario for the
waste-to-energy plant in Acerra, starting on 2026-06-01. The source location is
`40.978473 N, 14.384058 E`, the chimney release height is 110 m above local
ground level, hourly outputs are enabled, and precipitation washout is enabled
in the JSON configuration. The scenario uses transparent placeholder emissions
and stack parameters for workflow testing; operational interpretation requires
plant-specific data and validation.

## 06-11 - Wildfire spread, fire and smoke, FIRMS ignition, GPU spread and backward attribution

Use cases 06 (wildfire fire spread) to 11 share the georeferenced wildfire
scenario `examples/wildfire_scenario.json` (two ignitions at different places
and UTC times, 32 realizations over 6 h) or its parallel-RNG variant, plus the
backward configurations `examples/backward_plume.json` and
`examples/backward_firefront.json`. `docs/wildfire_performance.md` documents
their products with maps and animations, the defects fixed while running them,
and Python/C++ serial, OpenMP, MPI and CUDA performance on four hosts.

![UC06f fire probability](assets/uc06plus/uc06f_fire_probability_final.png)

## Documentation standard

Each use case README contains purpose, workflow, inputs, commands, outputs, assumptions, and validation checks. Commands use the same coordinate examples and WRF archive pattern so the use cases remain consistent.
# Use Cases

Use cases are runnable teaching and production templates under `usecases/`.

For SLURM, wrap each command in a batch file with environment setup:

```bash
#!/bin/bash
#SBATCH --job-name=sprtz_usecase
#SBATCH --ntasks=4
#SBATCH --time=00:20:00
module load python/3.11 openmpi/4.1
source .venv/bin/activate
python usecases/10_backward_plume_origin/demo/step_01_prepare_meteorology.py
mpiexec -n $SLURM_NTASKS python usecases/10_backward_plume_origin/demo/step_02_estimate_source.py
```

See `docs/hpc.md` for full SLURM templates.

## C++ execution of the use cases

Every use case whose numerical stages exist in `sprtzpp` (01, 02, 03, 04, 06,
07, 09, 10, 11) can run its SpritzMet, dispersion and fire stages with the C++
binary. Terrain preparation, downloads, plotting and Python-only stages stay in
Python. `tools/sprtzpp_usecase_parity.sh` runs each case with Python and C++
(serial, OpenMP, MPI, CUDA), compares the products and records timings. The
results are summarised in `docs/sprtzpp.md`; use cases 06-11 are covered in
`docs/wildfire_performance.md`.

## References

- Wilson, G., Aruliah, D. A., Brown, C. T., Hong, N. P. C., Davis, M., Guy, R. T., Haddock, S. H. D., Huff, K. D., Mitchell, I. M., Plumbley, M. D., Waugh, B., White, E. P., and Wilson, P. (2014). Best practices for scientific computing. PLOS Biology, 12(1), e1001745. https://doi.org/10.1371/journal.pbio.1001745
- Sandve, G. K., Nekrutenko, A., Taylor, J., and Hovig, E. (2013). Ten simple rules for reproducible computational research. PLOS Computational Biology, 9(10), e1003285. https://doi.org/10.1371/journal.pcbi.1003285
- Hanna, S. R. (1989). Confidence limits for air quality model evaluations, as estimated by bootstrap and jackknife resampling methods. Journal of the Air and Waste Management Association, 39(9), 1170-1175.
- Chang, J. C., and Hanna, S. R. (2004). Air quality model performance evaluation. Meteorology and Atmospheric Physics, 87, 167-196.

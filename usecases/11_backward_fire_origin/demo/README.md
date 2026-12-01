# Use Case 11: Backward Fire Origin

Estimate likely ignition locations from observed burned/fire points and wind direction.

NetCDF/time convention: backward fire-origin sidecars follow strict CF
coordinate metadata. Any physical meteorology time must come from upstream
SpritzWRF/SpritzMet WRF/CF metadata, not from filenames.

## Data Preparation

Prepare meteorology and terrain for the fire-origin analysis area:

```bash
tools/meteouniparthenope-wrf-download.py 20260601Z0000 --hours 6 --domain d03 --data-root data/wrf/d03
python3 tools/copernicus-cop30-dem-download.py \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/dem/cop30_backward_fire_area.tif
python3 tools/copernicus-lc100-download.py \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/landcover/lc100_backward_fire_area.tif
```

On shared-IP HPC systems, follow the reusable LC100 source-cache procedure in
[`docs/copernicus-lc100-download.md`](../../../docs/copernicus-lc100-download.md)
and pass the cached TIFF through `--source-url`; direct GDAL range reads can
exhaust Zenodo's per-IP request limit.

Use the COP30 and LC100 GeoTIFFs as SpritzMet `--dem`/`--land-cover` inputs
when preparing WRF-derived wind and precipitation, and through
`sprtz-terrain fetch` with matching domain settings when terrain or land cover
affects ignition plausibility or spread interpretation.

Create the backward-fire GEO product before 3-D ignition-likelihood rendering:

```bash
sprtz-terrain fetch \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --dem data/dem/cop30_backward_fire_area.tif \
  --landuse data/landcover/lc100_backward_fire_area.tif \
  --landuse-mapping copernicus-lc100 \
  --cache-dir output/terrain-cache \
  --output data/11_backward_fire_origin/demo/geo.nc
```

## Run the demo

The demo scripts default to `examples/backward_firefront.json` and write under `data/11_backward_fire_origin/demo/`
(override with `--config` and `--output-dir`):

```bash
python usecases/11_backward_fire_origin/demo/step_01_estimate_ignition.py
```

Equivalent public CLI command:

```bash
sprtz-backward --config examples/backward_firefront.json --model firefront --output data/11_backward_fire_origin/demo/ignition_likelihood.nc --format netcdf
```

Backward attribution is Python-only (see `docs/sprtzpp.md`); the C++
implementation reproduces the forward fire context bit-identically:

```bash
build/sprtzpp/sprtzpp run examples/backward_firefront.json --backend firefront --output-dir data/11_backward_fire_origin/cpp
```

The complete scripts-only procedure, including all figures and animations, is
`usecases/11_backward_fire_origin/pipeline/pipeline.sh`.

## Results

Observed burned points at (row 15, col 20) and (row 16, col 21) with an eastward wind (`default_fire_wind_dir_rad = pi/2`, blowing to the east) produce a likelihood that extends upwind, to the west, of the observations.

| uc11 ignition likelihood map |
| --- |
| ![uc11_ignition_likelihood_map.png](../../../docs/assets/uc06plus/uc11_ignition_likelihood_map.png) |

## Plot the NetCDF products

```bash
python tools/plotter.py data/11_backward_fire_origin/demo/ignition_likelihood.nc \
  --variable ignition_likelihood --time-index -1 --no-vectors \
  --output data/11_backward_fire_origin/demo/ignition_likelihood_map.png
```

Use `--animate --output ....gif` for a simulation-long animation (frames are
rendered in parallel, `--jobs 0` uses every CPU). When a matching terrain/GEO
NetCDF is available, `tools/plotter.py render3d ... --terrain data/11_backward_fire_origin/demo/geo.nc`
renders the field over the terrain surface.

See `docs/wildfire_performance.md` for timings of this use case on macOS and
the three Linux test hosts.

SLURM sketch:

```bash
#!/bin/bash
#SBATCH --job-name=sprtz_backward_fire
#SBATCH --ntasks=1
#SBATCH --time=00:05:00
module load python/3.11
source .venv/bin/activate
python usecases/11_backward_fire_origin/demo/step_01_estimate_ignition.py
```

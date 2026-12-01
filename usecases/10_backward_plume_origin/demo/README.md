# Use Case 10: Backward Plume Origin

Estimate possible upwind source locations from one or more odor, smoke, or pollutant detections.

NetCDF/time convention: backward meteorology and likelihood sidecars follow
strict CF coordinate metadata. Any physical meteorology time must come from
upstream SpritzWRF/SpritzMet WRF/CF metadata, not from filenames.

## Data Preparation

Prepare the forward meteorology and terrain evidence used to interpret backward
likelihood maps:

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
  --output data/dem/cop30_backward_plume_area.tif
python3 tools/copernicus-lc100-download.py \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/landcover/lc100_backward_plume_area.tif
```

On shared-IP HPC systems, follow the reusable LC100 source-cache procedure in
[`docs/copernicus-lc100-download.md`](../../../docs/copernicus-lc100-download.md)
and pass the cached TIFF through `--source-url`; direct GDAL range reads can
exhaust Zenodo's per-IP request limit.

Backward outputs should be reviewed against the archived WRF cycle, the
DEM/LC-aware derived SpritzMet field, COP30 terrain, LC100 land cover, and
independent observations.

Create the backward-plume GEO product before 3-D likelihood rendering:

```bash
sprtz-terrain fetch \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --dem data/dem/cop30_backward_plume_area.tif \
  --landuse data/landcover/lc100_backward_plume_area.tif \
  --landuse-mapping copernicus-lc100 \
  --cache-dir output/terrain-cache \
  --output data/10_backward_plume_origin/demo/geo.nc
```

## Run the demo

The demo scripts default to `examples/backward_plume.json` and write under `data/10_backward_plume_origin/demo/`
(override with `--config` and `--output-dir`):

```bash
python usecases/10_backward_plume_origin/demo/step_01_prepare_meteorology.py
python usecases/10_backward_plume_origin/demo/step_02_estimate_source.py
```

Equivalent public CLI command:

```bash
sprtz-backward --config examples/backward_plume.json --model gaussian --output data/10_backward_plume_origin/demo/source_likelihood.nc --format netcdf
```

Backward attribution is Python-only (see `docs/sprtzpp.md`); the C++
implementation reproduces the SpritzMet meteorology bit-identically:

```bash
build/sprtzpp/sprtzpp spritzmet --config examples/backward_plume.json --output data/10_backward_plume_origin/cpp/meteo.nc --format netcdf
```

The complete scripts-only procedure, including all figures and animations, is
`usecases/10_backward_plume_origin/pipeline/pipeline.sh`.

## Results

Receptor observations are inverted against SpritzMet mean wind: cells upwind of the receptors with plume footprints consistent with the observed concentrations receive the highest normalised likelihood.

| uc10 source likelihood map |
| --- |
| ![uc10_source_likelihood_map.png](../../../docs/assets/uc06plus/uc10_source_likelihood_map.png) |

## Plot the NetCDF products

```bash
python tools/plotter.py data/10_backward_plume_origin/demo/source_likelihood.nc \
  --variable source_likelihood --time-index -1 --no-vectors \
  --output data/10_backward_plume_origin/demo/source_likelihood_map.png
```

Use `--animate --output ....gif` for a simulation-long animation (frames are
rendered in parallel, `--jobs 0` uses every CPU). When a matching terrain/GEO
NetCDF is available, `tools/plotter.py render3d ... --terrain data/10_backward_plume_origin/demo/geo.nc`
renders the field over the terrain surface.

See `docs/wildfire_performance.md` for timings of this use case on macOS and
the three Linux test hosts.

SLURM sketch:

```bash
#!/bin/bash
#SBATCH --job-name=sprtz_backward_plume
#SBATCH --ntasks=4
#SBATCH --time=00:10:00
module load python/3.11 openmpi
source .venv/bin/activate
python usecases/10_backward_plume_origin/demo/step_01_prepare_meteorology.py
python usecases/10_backward_plume_origin/demo/step_02_estimate_source.py
```

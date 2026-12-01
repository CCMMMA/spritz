# Use Case 07: Wildfire Fire And Smoke

Demonstrates the documented `fire+puff` workflow: fire spread outputs are generated first, then the standard Spritz puff workflow can be run on the same configuration.

NetCDF/time convention: fire, meteorology, and smoke NetCDF products follow
strict CF coordinate metadata. Production WRF valid time must come through
SpritzWRF WRF/CF metadata and must not be inferred from filenames.

## Data Preparation

Prepare external meteorology and terrain before replacing the bundled synthetic
configuration:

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
  --output data/dem/cop30_fire_smoke_area.tif
python3 tools/copernicus-lc100-download.py \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/landcover/lc100_fire_smoke_area.tif
```

On shared-IP HPC systems, follow the reusable LC100 source-cache procedure in
[`docs/copernicus-lc100-download.md`](../../../docs/copernicus-lc100-download.md)
and pass the cached TIFF through `--source-url`; direct GDAL range reads can
exhaust Zenodo's per-IP request limit.

The WRF files feed SpritzWRF/SpritzMet. Pass the DEM and LC100 land cover into
the SpritzMet downscaling step with `--dem` and `--land-cover`; use the same
rasters with `sprtz-terrain fetch` and make sure they cover the coupled fire and
smoke grid.

Create the coupled fire-smoke GEO product before 3-D smoke rendering:

```bash
sprtz-terrain fetch \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --dem data/dem/cop30_fire_smoke_area.tif \
  --landuse data/landcover/lc100_fire_smoke_area.tif \
  --landuse-mapping copernicus-lc100 \
  --cache-dir output/terrain-cache \
  --output data/07_wildfire_fire_and_smoke/demo/fire_smoke/geo.nc
```

## Run the demo

The demo scripts default to `examples/wildfire_scenario.json` and write under `data/07_wildfire_fire_and_smoke/demo/fire_smoke/`
(override with `--config` and `--output-dir`):

```bash
python usecases/07_wildfire_fire_and_smoke/demo/step_01_run_fire_spread.py
python usecases/07_wildfire_fire_and_smoke/demo/step_02_run_smoke.py
```

Equivalent public CLI command:

```bash
sprtz run examples/wildfire_scenario.json --backend fire+puff --output-dir data/07_wildfire_fire_and_smoke/demo/fire_smoke --interchange netcdf
```

The C++ implementation produces the same files (bit-identical seeded fire
products; see `docs/sprtzpp.md`):

```bash
build/sprtzpp/sprtzpp run examples/wildfire_scenario.json --output-dir data/07_wildfire_fire_and_smoke/cpp
```

The complete scripts-only procedure, including all figures and animations, is
`usecases/07_wildfire_fire_and_smoke/pipeline/pipeline.sh`.

## Results

The fire ensemble of use case 06 feeds a 5 g/s smoke source (10 m release) to the puff model. Ground-level (2 m) concentration is written every 30 min on the 161 x 161 grid; the log-scale map shows six decades below the peak.

| uc06f fire probability final | uc07 smoke concentration |
| --- | --- |
| ![uc06f_fire_probability_final.png](../../../docs/assets/uc06plus/uc06f_fire_probability_final.png) | ![uc07_smoke_concentration.png](../../../docs/assets/uc06plus/uc07_smoke_concentration.png) |

![animation](../../../docs/assets/animations/uc07_smoke_concentration.gif)

## Plot the NetCDF products

```bash
python tools/plotter.py data/07_wildfire_fire_and_smoke/demo/fire_smoke/concentration.nc \
  --variable concentration_field --time-index -1 --no-vectors \
  --output data/07_wildfire_fire_and_smoke/demo/fire_smoke/concentration_field_map.png
```

Use `--animate --output ....gif` for a simulation-long animation (frames are
rendered in parallel, `--jobs 0` uses every CPU). When a matching terrain/GEO
NetCDF is available, `tools/plotter.py render3d ... --terrain data/07_wildfire_fire_and_smoke/demo/fire_smoke/geo.nc`
renders the field over the terrain surface.

See `docs/wildfire_performance.md` for timings of this use case on macOS and
the three Linux test hosts.

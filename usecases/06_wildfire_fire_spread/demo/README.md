# Use Case 06: Wildfire Fire Spread

Runs SpritzFire on a small synthetic domain to demonstrate stochastic fire arrival probability, mean arrival time, and perimeter export.

NetCDF/time convention: SpritzFire NetCDF products follow strict CF coordinate
metadata. For production meteorology inputs, WRF valid time must come through
SpritzWRF WRF/CF metadata and must not be inferred from filenames.

## Data Preparation

The default configuration is synthetic, but real-area fire studies should prepare
WRF forcing and COP30 terrain first:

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
  --output data/dem/cop30_fire_area.tif
python3 tools/copernicus-lc100-download.py \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/landcover/lc100_fire_area.tif
```

On shared-IP HPC systems, follow the reusable LC100 source-cache procedure in
[`docs/copernicus-lc100-download.md`](../../../docs/copernicus-lc100-download.md)
and pass the cached TIFF through `--source-url`; direct GDAL range reads can
exhaust Zenodo's per-IP request limit.

Use the DEM and LC100 land cover as SpritzMet `--dem`/`--land-cover` inputs
when preparing WRF-derived wind and precipitation, and as local
`sprtz-terrain fetch` inputs before coupling terrain-aware fire spread or smoke
workflows.

Create the fire-domain GEO product before 3-D fire-surface rendering:

```bash
sprtz-terrain fetch \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --dem data/dem/cop30_fire_area.tif \
  --landuse data/landcover/lc100_fire_area.tif \
  --landuse-mapping copernicus-lc100 \
  --cache-dir output/terrain-cache \
  --output data/06_wildfire_fire_spread/demo/geo.nc
```

## Run the demo

The demo scripts default to `examples/wildfire_scenario.json` and write under `data/06_wildfire_fire_spread/demo/`
(override with `--config` and `--output-dir`):

```bash
python usecases/06_wildfire_fire_spread/demo/step_01_run_fire_spread.py
```

Equivalent public CLI command:

```bash
sprtzfire --config examples/wildfire_scenario.json --output-dir data/06_wildfire_fire_spread/demo --interchange netcdf
```

The C++ implementation produces the same files (bit-identical seeded fire
products; see `docs/sprtzpp.md`):

```bash
build/sprtzpp/sprtzpp run examples/wildfire_scenario.json --output-dir data/06_wildfire_fire_spread/cpp
```

The complete scripts-only procedure, including all figures and animations, is
`usecases/06_wildfire_fire_spread/pipeline/pipeline.sh`.

## Results

Two ignitions are scheduled: one at 40.803 N, 14.402 E at 12:00 UTC (the run start) and one at grid cell (row 70, col 95) at 13:30 UTC. A south-westerly 8 m/s wind drives both fronts north-east over 6 h; 32 realizations give the fire-arrival probability.

| uc06f fire probability final | uc06f fire arrival time |
| --- | --- |
| ![uc06f_fire_probability_final.png](../../../docs/assets/uc06plus/uc06f_fire_probability_final.png) | ![uc06f_fire_arrival_time.png](../../../docs/assets/uc06plus/uc06f_fire_arrival_time.png) |

![animation](../../../docs/assets/animations/uc06f_fire_probability.gif)

## Plot the NetCDF products

```bash
python tools/plotter.py data/06_wildfire_fire_spread/demo/firefront.nc \
  --variable fire_probability --time-index -1 --no-vectors \
  --output data/06_wildfire_fire_spread/demo/fire_probability_map.png
```

Use `--animate --output ....gif` for a simulation-long animation (frames are
rendered in parallel, `--jobs 0` uses every CPU). When a matching terrain/GEO
NetCDF is available, `tools/plotter.py render3d ... --terrain data/06_wildfire_fire_spread/demo/geo.nc`
renders the field over the terrain surface.

See `docs/wildfire_performance.md` for timings of this use case on macOS and
the three Linux test hosts.

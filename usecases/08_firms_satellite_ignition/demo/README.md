# Use Case 08: FIRMS Satellite Ignition

Uses NASA FIRMS/VIIRS detections as ignition points. Network access is explicit and requires `FIRMS_MAP_KEY`.

NetCDF/time convention: ignition and fire NetCDF products follow strict CF
coordinate metadata. Operational meteorology used with FIRMS detections must
carry WRF/CF time metadata through SpritzWRF; filenames are not used as
scientific datetime sources.

## Data Preparation

Prepare meteorology and terrain around the FIRMS area of interest before running
an operational ignition study:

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
  --output data/dem/cop30_firms_area.tif
python3 tools/copernicus-lc100-download.py \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/landcover/lc100_firms_area.tif
```

On shared-IP HPC systems, follow the reusable LC100 source-cache procedure in
[`docs/copernicus-lc100-download.md`](../../../docs/copernicus-lc100-download.md)
and pass the cached TIFF through `--source-url`; direct GDAL range reads can
exhaust Zenodo's per-IP request limit.

The FIRMS key is separate from the OpenTopography key used by the COP30
downloader. LC100 can use GDAL `/vsicurl/` against the public source or a local
shared-cache TIFF. Never hard-code credentials in configuration files.

Create the FIRMS-domain GEO product before 3-D fire-surface rendering:

```bash
sprtz-terrain fetch \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --dem data/dem/cop30_firms_area.tif \
  --landuse data/landcover/lc100_firms_area.tif \
  --landuse-mapping copernicus-lc100 \
  --cache-dir output/terrain-cache \
  --output data/08_firms_satellite_ignition/demo/geo.nc
```

## Run the demo

The demo scripts default to `examples/wildfire_scenario.json` and write under `data/08_firms_satellite_ignition/demo/`
(override with `--config` and `--output-dir`):

```bash
python usecases/08_firms_satellite_ignition/demo/step_01_run_firms_ignition.py
```

Equivalent public CLI command:

```bash
FIRMS_MAP_KEY=... sprtzfire --firms --config examples/wildfire_scenario.json --output-dir data/08_firms_satellite_ignition/demo --interchange netcdf
```

The C++ implementation produces the same files (bit-identical seeded fire
products; see `docs/sprtzpp.md`):

```bash
build/sprtzpp/sprtzpp run examples/wildfire_scenario.json --output-dir data/08_firms_satellite_ignition/cpp
```

The complete scripts-only procedure, including all figures and animations, is
`usecases/08_firms_satellite_ignition/pipeline/pipeline.sh`.

## Results

Without a FIRMS key the demo runs offline with the configured ignitions as a surrogate for satellite detections (the key is never logged). With `--firms`, detections inside the domain replace them.

| uc08 fire probability final |
| --- |
| ![uc08_fire_probability_final.png](../../../docs/assets/uc06plus/uc08_fire_probability_final.png) |

## Plot the NetCDF products

```bash
python tools/plotter.py data/08_firms_satellite_ignition/demo/firefront.nc \
  --variable fire_probability --time-index -1 --no-vectors \
  --output data/08_firms_satellite_ignition/demo/fire_probability_map.png
```

Use `--animate --output ....gif` for a simulation-long animation (frames are
rendered in parallel, `--jobs 0` uses every CPU). When a matching terrain/GEO
NetCDF is available, `tools/plotter.py render3d ... --terrain data/08_firms_satellite_ignition/demo/geo.nc`
renders the field over the terrain surface.

See `docs/wildfire_performance.md` for timings of this use case on macOS and
the three Linux test hosts.

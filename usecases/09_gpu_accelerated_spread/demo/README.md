# Use Case 09: GPU Accelerated Spread

Documents the optional GPU backend. CPU remains the default fallback when CuPy or Numba CUDA are unavailable.

NetCDF/time convention: GPU acceleration does not change CF metadata
requirements. NetCDF products keep strict CF coordinates, and any production WRF
valid time must come from SpritzWRF WRF/CF metadata rather than filenames.

## Data Preparation

GPU acceleration changes execution, not input provenance. Prepare the same WRF
and COP30 terrain products before large real-area runs:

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
  --output data/dem/cop30_gpu_fire_area.tif
python3 tools/copernicus-lc100-download.py \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --buffer-m 1000 \
  --output data/landcover/lc100_gpu_fire_area.tif
```

On shared-IP HPC systems, follow the reusable LC100 source-cache procedure in
[`docs/copernicus-lc100-download.md`](../../../docs/copernicus-lc100-download.md)
and pass the cached TIFF through `--source-url`; direct GDAL range reads can
exhaust Zenodo's per-IP request limit.

Use the DEM and LC100 land cover as SpritzMet `--dem`/`--land-cover` inputs
when preparing WRF-derived wind and precipitation, and through
`sprtz-terrain fetch` for fire-spread terrain products. GPU backend detection
remains lazy and falls back to CPU if optional libraries are unavailable.

Create the GPU fire-domain GEO product before 3-D fire-surface rendering:

```bash
sprtz-terrain fetch \
  --center-lat 40.75 \
  --center-lon 14.30 \
  --nx 101 \
  --ny 101 \
  --dx 100 \
  --dy 100 \
  --dem data/dem/cop30_gpu_fire_area.tif \
  --landuse data/landcover/lc100_gpu_fire_area.tif \
  --landuse-mapping copernicus-lc100 \
  --cache-dir output/terrain-cache \
  --output data/09_gpu_accelerated_spread/demo/geo.nc
```

## Run the demo

The demo scripts default to `examples/wildfire_scenario_parallel.json` and write under `data/09_gpu_accelerated_spread/demo/`
(override with `--config` and `--output-dir`):

```bash
python usecases/09_gpu_accelerated_spread/demo/step_01_run_gpu_spread.py --gpu-backend auto
```

Equivalent public CLI command:

```bash
sprtzfire --config examples/wildfire_scenario_parallel.json --output-dir data/09_gpu_accelerated_spread/demo --interchange netcdf --gpu-backend auto
```

The C++ implementation produces the same files (bit-identical seeded fire
products; see `docs/sprtzpp.md`):

```bash
build/sprtzpp/sprtzpp run examples/wildfire_scenario_parallel.json --output-dir data/09_gpu_accelerated_spread/cpp
```

The complete scripts-only procedure, including all figures and animations, is
`usecases/09_gpu_accelerated_spread/pipeline/pipeline.sh`.

## Results

The scenario uses `fire.rng_mode = "parallel"` and RandomFront spotting. The counter-based random stream is independent of evaluation order, so the same product is obtained by Python, C++ OpenMP and the C++ CUDA kernel (`sprtzpp run ... --gpu-backend cuda`); `auto` falls back to NumPy when no GPU is available.

| uc09 fire probability final |
| --- |
| ![uc09_fire_probability_final.png](../../../docs/assets/uc06plus/uc09_fire_probability_final.png) |

![animation](../../../docs/assets/animations/uc09_fire_probability.gif)

## Plot the NetCDF products

```bash
python tools/plotter.py data/09_gpu_accelerated_spread/demo/firefront.nc \
  --variable fire_probability --time-index -1 --no-vectors \
  --output data/09_gpu_accelerated_spread/demo/fire_probability_map.png
```

Use `--animate --output ....gif` for a simulation-long animation (frames are
rendered in parallel, `--jobs 0` uses every CPU). When a matching terrain/GEO
NetCDF is available, `tools/plotter.py render3d ... --terrain data/09_gpu_accelerated_spread/demo/geo.nc`
renders the field over the terrain surface.

See `docs/wildfire_performance.md` for timings of this use case on macOS and
the three Linux test hosts.

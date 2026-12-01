# FIRMS Satellite Ignition Pipeline

## Scientific Purpose

This pipeline runs a credential-free FIRMS-compatible offline ignition surrogate through public Sprtz wrappers and renders publication-ready diagnostics from the NetCDF product.

This pipeline uses public command-line programs from `scripts/` for Sprtz model execution and avoids use-case-specific demonstration scripts. It is suitable for workflow engines because each scientific stage is an explicit process with concrete file inputs and outputs.

## Operational Contract

Run from the repository root, or from any other working directory:

```bash
bash usecases/08_firms_satellite_ignition/pipeline/pipeline.sh
```

Products are written under `data/08_firms_satellite_ignition/` by default. Set `SPRTZ_DATA_ROOT` to change the data root or `SPRTZ_OUTPUT_DIR` to choose the exact output directory. The script sets `MPLCONFIGDIR` under the data root (shared by all use cases, so the Matplotlib font cache is built once) and `XDG_CACHE_HOME` under the output directory for clean headless rendering.

## Parameters

- `DPI` defaults to `300` (static figures).
- `GIF_DPI` defaults to `110` (animations).
- `PYTHON` defaults to `python3`.
- `SPRTZ_DATA_ROOT`, `SPRTZ_OUTPUT_DIR`, `MPLCONFIGDIR` (default `data/.matplotlib`, shared between use cases) and `XDG_CACHE_HOME` set the data root, output directory and caches.

All parameters may be overridden as shell environment variables.

## Expected Products

Paths are relative to `data/08_firms_satellite_ignition/` (or `SPRTZ_OUTPUT_DIR`).

- `meteo_context.nc`
- `model/ (SpritzFire/dispersion NetCDF, CSV, GeoJSON and post-processing products)`
- `figures/meteo_context_map.png`
- `figures/meteo_context_profile.png`
- `figures/meteo_context_3d.png`
- `figures/fire_probability_final.png`
- `figures/fire_arrival_time.png`
- `figures/fire_probability.gif`

## Step-by-Step Method

Generated from `pipeline.sh`; `python3` stands for `${PYTHON}` and paths are relative to the repository root.

### Step 1: Runtime environment diagnostic

```bash
python3 "scripts/sprtz_doctor.py"
```

### Step 2: Wildfire configuration validation

```bash
python3 "scripts/sprtz.py" validate "examples/wildfire_scenario.json"
```

### Step 3: SpritzMet meteorological context

```bash
python3 "scripts/spritzmet.py" --config "examples/wildfire_scenario.json" --output "${CONC_PATH}" --format netcdf
```

### Step 4: FIRMS-compatible offline ignition surrogate execution

```bash
python3 "scripts/sprtzfire.py" --config "examples/wildfire_scenario.json" --output-dir "${OUT_DIR}/model" --interchange netcdf
```

### Step 5: Publication-ready 2-D meteorological context map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${CONC_PATH}" --output "${FIGURE_DIR}/meteo_context_map.png" --variable wind_speed --title "FIRMS Satellite Ignition" --dpi "${DPI}"
```

### Step 6: Publication-ready meteorological context profile

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" profile "${CONC_PATH}" --output "${FIGURE_DIR}/meteo_context_profile.png" --variable wind_speed --x 0 --y 0 --time-axis seconds --title "FIRMS Satellite Ignition Profile" --config "examples/wildfire_scenario.json" --dpi "${DPI}"
```

### Step 7: Publication-ready 3-D meteorological context surface

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" render3d "${CONC_PATH}" --output "${FIGURE_DIR}/meteo_context_3d.png" --variable wind_speed --title "FIRMS Satellite Ignition 3-D" --config "examples/wildfire_scenario.json" --dpi "${DPI}" --mode surface --view northeast --vertical-exaggeration 3
```

### Step 8: Final fire-arrival probability map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${OUT_DIR}/model/firefront.nc" --output "${FIGURE_DIR}/fire_probability_final.png" --variable fire_probability --time-index -1 --title "FIRMS Satellite Ignition: fire probability" --dpi "${DPI}" --no-vectors
```

### Step 9: Ensemble mean arrival-time map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${OUT_DIR}/model/firefront.nc" --output "${FIGURE_DIR}/fire_arrival_time.png" --variable arrival_time --title "FIRMS Satellite Ignition: mean arrival time" --dpi "${DPI}" --no-vectors --cmap magma_r
```

### Step 10: Fire-probability animation

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${OUT_DIR}/model/firefront.nc" --output "${FIGURE_DIR}/fire_probability.gif" --variable fire_probability --animate --frame-duration-ms 400 --title "FIRMS Satellite Ignition" --dpi "${GIF_DPI}" --no-vectors
```

## Workflow-Engine Integration

Each step can be mapped to an independent workflow task. Configuration files, NetCDF products, JSON summaries, and PNG figures are declared artifacts that can be cached, inspected, and archived.

## Reproducibility Notes

- Defaults are deterministic except where optional acceleration changes performance only.
- FIRMS credentials are not embedded or logged; this script-only pipeline uses an offline surrogate for repeatable smoke execution.

## References

No external bibliographic references are required for this workflow description. Scientific and numerical assumptions are documented in the Sprtz numerical, particle, firefront, backward, and visualization documentation as applicable.

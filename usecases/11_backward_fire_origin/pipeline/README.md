# Backward Fire Origin Pipeline

## Scientific Purpose

This pipeline runs firefront backward ignition attribution and a companion firefront context simulation used for publication-ready visual diagnostics.

This pipeline uses public command-line programs from `scripts/` for Sprtz model execution and avoids use-case-specific demonstration scripts. It is suitable for workflow engines because each scientific stage is an explicit process with concrete file inputs and outputs.

## Operational Contract

Run from the repository root, or from any other working directory:

```bash
bash usecases/11_backward_fire_origin/pipeline/pipeline.sh
```

Products are written under `data/11_backward_fire_origin/` by default. Set `SPRTZ_DATA_ROOT` to change the data root or `SPRTZ_OUTPUT_DIR` to choose the exact output directory. The script sets `MPLCONFIGDIR` under the data root (shared by all use cases, so the Matplotlib font cache is built once) and `XDG_CACHE_HOME` under the output directory for clean headless rendering.

## Parameters

- `DPI` defaults to `300` (static figures).
- `GIF_DPI` defaults to `110` (animations).
- `PYTHON` defaults to `python3`.
- `SPRTZ_DATA_ROOT`, `SPRTZ_OUTPUT_DIR`, `MPLCONFIGDIR` (default `data/.matplotlib`, shared between use cases) and `XDG_CACHE_HOME` set the data root, output directory and caches.

All parameters may be overridden as shell environment variables.

## Expected Products

Paths are relative to `data/11_backward_fire_origin/` (or `SPRTZ_OUTPUT_DIR`).

- `ignition_likelihood.json`
- `ignition_likelihood.nc`
- `meteo_context.nc`
- `fire_context/ (SpritzFire/dispersion NetCDF, CSV, GeoJSON and post-processing products)`
- `figures/fire_context_map.png`
- `figures/fire_context_profile.png`
- `figures/fire_context_3d.png`
- `figures/fire_probability_final.png`
- `figures/fire_arrival_time.png`
- `figures/fire_probability.gif`
- `figures/ignition_likelihood_map.png`

## Step-by-Step Method

Generated from `pipeline.sh`; `python3` stands for `${PYTHON}` and paths are relative to the repository root.

### Step 1: Runtime environment diagnostic

```bash
python3 "scripts/sprtz_doctor.py"
```

### Step 2: Backward fire configuration validation

```bash
python3 "scripts/sprtz.py" validate "examples/backward_firefront.json"
```

### Step 3: Backward fire-origin attribution

```bash
python3 "scripts/sprtz_backward.py" --config "examples/backward_firefront.json" --output "${LIKELIHOOD_JSON}" --model firefront --format json
python3 "scripts/sprtz_backward.py" --config "examples/backward_firefront.json" --output "${OUT_DIR}/ignition_likelihood.nc" --model firefront --format netcdf
```

### Step 4: SpritzMet meteorological context

```bash
python3 "scripts/spritzmet.py" --config "examples/backward_firefront.json" --output "${CONC_PATH}" --format netcdf
```

### Step 5: Firefront context simulation

```bash
python3 "scripts/sprtzfire.py" --config "examples/backward_firefront.json" --output-dir "${FIRE_OUT}" --interchange netcdf
```

### Step 6: Publication-ready 2-D meteorological context map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${CONC_PATH}" --output "${FIGURE_DIR}/fire_context_map.png" --variable wind_speed --title "Backward Fire Meteorological Context" --dpi "${DPI}" --vector-density 18
```

### Step 7: Publication-ready meteorological context profile

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" profile "${CONC_PATH}" --output "${FIGURE_DIR}/fire_context_profile.png" --variable wind_speed --x 0 --y 0 --time-axis seconds --title "Backward Fire Meteorological Context Profile" --config "examples/backward_firefront.json" --dpi "${DPI}"
```

### Step 8: Publication-ready 3-D meteorological context surface

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" render3d "${CONC_PATH}" --output "${FIGURE_DIR}/fire_context_3d.png" --variable wind_speed --title "Backward Fire Meteorological Context 3-D" --config "examples/backward_firefront.json" --dpi "${DPI}" --mode surface --view northeast --vertical-exaggeration 3
```

### Step 9: Final fire-arrival probability map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${FIRE_OUT}/firefront.nc" --output "${FIGURE_DIR}/fire_probability_final.png" --variable fire_probability --time-index -1 --title "Backward Fire Context: fire probability" --dpi "${DPI}" --no-vectors
```

### Step 10: Ensemble mean arrival-time map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${FIRE_OUT}/firefront.nc" --output "${FIGURE_DIR}/fire_arrival_time.png" --variable arrival_time --title "Backward Fire Context: mean arrival time" --dpi "${DPI}" --no-vectors --cmap magma_r
```

### Step 11: Fire-probability animation

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${FIRE_OUT}/firefront.nc" --output "${FIGURE_DIR}/fire_probability.gif" --variable fire_probability --animate --frame-duration-ms 400 --title "Backward Fire Context" --dpi "${GIF_DPI}" --no-vectors
```

### Step 12: Ignition-likelihood map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${OUT_DIR}/ignition_likelihood.nc" --output "${FIGURE_DIR}/ignition_likelihood_map.png" --variable ignition_likelihood --title "Backward fire ignition likelihood" --dpi "${DPI}" --no-vectors
```

## Workflow-Engine Integration

Each step can be mapped to an independent workflow task. Configuration files, NetCDF products, JSON summaries, and PNG figures are declared artifacts that can be cached, inspected, and archived.

## Reproducibility Notes

- The primary attribution product remains `ignition_likelihood.json`.
- The context simulation is deterministic and intended for visualization.

## References

No external bibliographic references are required for this workflow description. Scientific and numerical assumptions are documented in the Sprtz numerical, particle, firefront, backward, and visualization documentation as applicable.

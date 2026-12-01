# Backward Plume Origin Pipeline

## Scientific Purpose

This pipeline prepares meteorology, runs Gaussian backward source attribution, and renders wind-field diagnostics for the meteorological evidence used by the attribution stage.

This pipeline uses public command-line programs from `scripts/` for Sprtz model execution and avoids use-case-specific demonstration scripts. It is suitable for workflow engines because each scientific stage is an explicit process with concrete file inputs and outputs.

## Operational Contract

Run from the repository root, or from any other working directory:

```bash
bash usecases/10_backward_plume_origin/pipeline/pipeline.sh
```

Products are written under `data/10_backward_plume_origin/` by default. Set `SPRTZ_DATA_ROOT` to change the data root or `SPRTZ_OUTPUT_DIR` to choose the exact output directory. The script sets `MPLCONFIGDIR` under the data root (shared by all use cases, so the Matplotlib font cache is built once) and `XDG_CACHE_HOME` under the output directory for clean headless rendering.

## Parameters

- `DPI` defaults to `300` (static figures).
- `PYTHON` defaults to `python3`.
- `SPRTZ_DATA_ROOT`, `SPRTZ_OUTPUT_DIR`, `MPLCONFIGDIR` (default `data/.matplotlib`, shared between use cases) and `XDG_CACHE_HOME` set the data root, output directory and caches.

All parameters may be overridden as shell environment variables.

## Expected Products

Paths are relative to `data/10_backward_plume_origin/` (or `SPRTZ_OUTPUT_DIR`).

- `meteo.nc`
- `source_likelihood.json`
- `source_likelihood.nc`
- `figures/backward_meteo_map.png`
- `figures/backward_meteo_profile.png`
- `figures/backward_meteo_3d.png`
- `figures/source_likelihood_map.png`

## Step-by-Step Method

Generated from `pipeline.sh`; `python3` stands for `${PYTHON}` and paths are relative to the repository root.

### Step 1: Runtime environment diagnostic

```bash
python3 "scripts/sprtz_doctor.py"
```

### Step 2: Backward plume configuration validation

```bash
python3 "scripts/sprtz.py" validate "examples/backward_plume.json"
```

### Step 3: SpritzMet meteorology generation

```bash
python3 "scripts/spritzmet.py" --config "examples/backward_plume.json" --output "${METEO_PATH}" --format netcdf
```

### Step 4: Backward plume-source attribution

```bash
python3 "scripts/sprtz_backward.py" --config "examples/backward_plume.json" --meteo "${METEO_PATH}" --output "${LIKELIHOOD_JSON}" --model gaussian --format json
python3 "scripts/sprtz_backward.py" --config "examples/backward_plume.json" --meteo "${METEO_PATH}" --output "${OUT_DIR}/source_likelihood.nc" --model gaussian --format netcdf
```

### Step 5: Publication-ready 2-D wind map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${METEO_PATH}" --output "${FIGURE_DIR}/backward_meteo_map.png" --variable wind_speed --title "Backward Plume Meteorology" --dpi "${DPI}" --vector-density 18
```

### Step 6: Publication-ready vertical wind profile

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" profile "${METEO_PATH}" --output "${FIGURE_DIR}/backward_meteo_profile.png" --variable wind_speed --x 0 --y 0 --time-axis seconds --title "Backward Plume Wind Profile" --dpi "${DPI}"
```

### Step 7: Publication-ready 3-D wind surface

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" render3d "${METEO_PATH}" --output "${FIGURE_DIR}/backward_meteo_3d.png" --variable wind_speed --title "Backward Plume Wind Field" --dpi "${DPI}" --mode surface --view northeast --vertical-exaggeration 3
```

### Step 8: Source-likelihood map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${OUT_DIR}/source_likelihood.nc" --output "${FIGURE_DIR}/source_likelihood_map.png" --variable source_likelihood --title "Backward plume source likelihood" --dpi "${DPI}" --no-vectors
```

## Workflow-Engine Integration

Each step can be mapped to an independent workflow task. Configuration files, NetCDF products, JSON summaries, and PNG figures are declared artifacts that can be cached, inspected, and archived.

## Reproducibility Notes

- The meteorology and attribution products are deterministic.
- The backward likelihood JSON is preserved as the primary attribution artifact.

## References

No external bibliographic references are required for this workflow description. Scientific and numerical assumptions are documented in the Sprtz numerical, particle, firefront, backward, and visualization documentation as applicable.

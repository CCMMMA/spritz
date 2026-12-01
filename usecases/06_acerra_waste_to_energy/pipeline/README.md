# Acerra Waste-to-Energy Pipeline

## Scientific Purpose

This pipeline implements Waste-to-energy stack emission scenario with deterministic meteorology. It synthesizes a public Sprtz configuration, runs the model through command-line wrappers, and renders publication-ready figures.

This pipeline uses public command-line programs from `scripts/` for Sprtz model execution and avoids use-case-specific demonstration scripts. It is suitable for workflow engines because each scientific stage is an explicit process with concrete file inputs and outputs.

## Operational Contract

Run from the repository root, or from any other working directory:

```bash
bash usecases/06_acerra_waste_to_energy/pipeline/pipeline.sh
```

Products are written under `data/06_acerra_waste_to_energy/` by default. Set `SPRTZ_DATA_ROOT` to change the data root or `SPRTZ_OUTPUT_DIR` to choose the exact output directory. The script sets `MPLCONFIGDIR` under the data root (shared by all use cases, so the Matplotlib font cache is built once) and `XDG_CACHE_HOME` under the output directory for clean headless rendering.

## Parameters

- `NX` defaults to `25`.
- `NY` defaults to `25`.
- `DX` defaults to `100`.
- `DY` defaults to `100`.
- `EMISSION_RATE_G_S` defaults to `18.0`.
- `WIND_SPEED_M_S` defaults to `3.5`.
- `SOURCE_X_M` defaults to `1200.0`.
- `SOURCE_Y_M` defaults to `1200.0`.
- `DPI` defaults to `300` (static figures).
- `PYTHON` defaults to `python3`.
- `SPRTZ_DATA_ROOT`, `SPRTZ_OUTPUT_DIR`, `MPLCONFIGDIR` (default `data/.matplotlib`, shared between use cases) and `XDG_CACHE_HOME` set the data root, output directory and caches.

All parameters may be overridden as shell environment variables.

## Expected Products

Paths are relative to `data/06_acerra_waste_to_energy/` (or `SPRTZ_OUTPUT_DIR`).

- `model/ (SpritzFire/dispersion NetCDF, CSV, GeoJSON and post-processing products)`
- `figures/concentration_map.png`
- `figures/concentration_profile.png`
- `figures/concentration_3d.png`

## Step-by-Step Method

Generated from `pipeline.sh`; `python3` stands for `${PYTHON}` and paths are relative to the repository root.

### Step 1: Runtime environment diagnostic

```bash
python3 "scripts/sprtz_doctor.py"
```

### Step 2: Scenario configuration synthesis

```bash
cat > "${CONFIG_PATH}" <<JSON
{
  "grid": {"nx": ${NX}, "ny": ${NY}, "dx": ${DX}, "dy": ${DY}, "x0": 0.0, "y0": 0.0, "projection": "LOCAL"},
  "stations": [{"id": "S1", "x": 0.0, "y": 0.0, "wind_speed": ${WIND_SPEED_M_S}, "wind_dir": 270.0, "temperature": 294.0, "mixing_height": 900.0, "precipitation_rate": 0.0}],
  "sources": [{"id": "SOURCE", "x": ${SOURCE_X_M}, "y": ${SOURCE_Y_M}, "z": 0.0, "emission_rate": ${EMISSION_RATE_G_S}, "stack_height": 40.0, "height_agl_m": 40.0, "source_type": "point", "material": "generic"}],
  "receptors": [{"id": "R1", "x": 1800.0, "y": 1200.0, "z": 1.5}, {"id": "R2", "x": 2200.0, "y": 1200.0, "z": 1.5}],
  "run": {"backend": "gaussian", "concentration_output": "both", "field_z_levels": [0.0, 10.0, 50.0, 100.0], "stability": "D", "preferred_interchange": "NetCDF-CF", "output_interval_s": 3600.0}
}
JSON
```

### Step 3: Public configuration validation

```bash
python3 "scripts/sprtz.py" validate "${CONFIG_PATH}"
```

### Step 4: Integrated Sprtz workflow execution

```bash
python3 "scripts/sprtz.py" run "${CONFIG_PATH}" --output-dir "${OUT_DIR}/model" --backend gaussian --interchange netcdf --output-interval 3600
```

### Step 5: Publication-ready 2-D concentration map

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" "${CONC_PATH}" --output "${FIGURE_DIR}/concentration_map.png" --variable concentration_field --title "Acerra WTE concentration" --dpi "${DPI}" --level-index 1 --vector-density 18
```

### Step 6: Publication-ready vertical concentration profile

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" profile "${CONC_PATH}" --output "${FIGURE_DIR}/concentration_profile.png" --variable concentration_field --x "${SOURCE_X_M}" --y "${SOURCE_Y_M}" --time-axis seconds --title "Acerra WTE concentration Profile" --config "${CONFIG_PATH}" --dpi "${DPI}"
```

### Step 7: Publication-ready 3-D concentration surface

```bash
MPLBACKEND=Agg python3 "tools/plotter.py" render3d "${CONC_PATH}" --output "${FIGURE_DIR}/concentration_3d.png" --variable concentration_field --title "Acerra WTE concentration 3-D" --config "${CONFIG_PATH}" --dpi "${DPI}" --mode surface --view northeast --vertical-exaggeration 3
```

## Workflow-Engine Integration

Each step can be mapped to an independent workflow task. Configuration files, NetCDF products, JSON summaries, and PNG figures are declared artifacts that can be cached, inspected, and archived.

## Reproducibility Notes

- Default scenario parameters are deterministic.
- No hidden network access is performed.

## References

No external bibliographic references are required for this workflow description. Scientific and numerical assumptions are documented in the Sprtz numerical, particle, firefront, backward, and visualization documentation as applicable.

#!/usr/bin/env bash
set -euo pipefail

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
USECASE_DIR="$(cd "${PIPELINE_DIR}/.." && pwd)"
REPO_ROOT="$(cd "${USECASE_DIR}/../.." && pwd)"
SCRIPTS_DIR="${REPO_ROOT}/scripts"
DATA_ROOT="${SPRTZ_DATA_ROOT:-${REPO_ROOT}/data}"
USECASE_NAME="$(basename "${USECASE_DIR}")"
OUT_DIR="${SPRTZ_OUTPUT_DIR:-${DATA_ROOT}/${USECASE_NAME}}"
PYTHON="${PYTHON:-python3}"
FIGURE_DIR="${OUT_DIR}/figures"
MPLCONFIGDIR="${MPLCONFIGDIR:-${DATA_ROOT}/.matplotlib}"
XDG_CACHE_HOME="${XDG_CACHE_HOME:-${OUT_DIR}/.cache}"

DPI="${DPI:-300}"
GIF_DPI="${GIF_DPI:-110}"
mkdir -p "${OUT_DIR}" "${FIGURE_DIR}" "${MPLCONFIGDIR}" "${XDG_CACHE_HOME}"
export MPLCONFIGDIR XDG_CACHE_HOME
cd "${REPO_ROOT}"

log_step() {
  printf '\n[%s] %s\n' "${USECASE_NAME}" "$1"
}

CONC_PATH="${OUT_DIR}/meteo_context.nc"
mkdir -p "${OUT_DIR}/model"

log_step "1. Runtime environment diagnostic"
"${PYTHON}" "${SCRIPTS_DIR}/sprtz_doctor.py"

log_step "2. Wildfire configuration validation"
"${PYTHON}" "${SCRIPTS_DIR}/sprtz.py" validate "${REPO_ROOT}/examples/wildfire_scenario_parallel.json"

log_step "3. SpritzMet meteorological context"
"${PYTHON}" "${SCRIPTS_DIR}/spritzmet.py" --config "${REPO_ROOT}/examples/wildfire_scenario_parallel.json" --output "${CONC_PATH}" --format netcdf

log_step "4. GPU Accelerated Spread model execution"
"${PYTHON}" "${SCRIPTS_DIR}/sprtzfire.py" --config "${REPO_ROOT}/examples/wildfire_scenario_parallel.json" --output-dir "${OUT_DIR}/model" --interchange netcdf --gpu-backend auto

log_step "5. Publication-ready 2-D meteorological context map"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${CONC_PATH}" --output "${FIGURE_DIR}/meteo_context_map.png" --variable wind_speed --title "GPU Accelerated Spread" --dpi "${DPI}"

log_step "6. Publication-ready meteorological context profile"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" profile "${CONC_PATH}" --output "${FIGURE_DIR}/meteo_context_profile.png" --variable wind_speed --x 0 --y 0 --time-axis seconds --title "GPU Accelerated Spread Profile" --config "${REPO_ROOT}/examples/wildfire_scenario_parallel.json" --dpi "${DPI}"

log_step "7. Publication-ready 3-D meteorological context surface"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" render3d "${CONC_PATH}" --output "${FIGURE_DIR}/meteo_context_3d.png" --variable wind_speed --title "GPU Accelerated Spread 3-D" --config "${REPO_ROOT}/examples/wildfire_scenario_parallel.json" --dpi "${DPI}" --mode surface --view northeast --vertical-exaggeration 3

log_step "8. Final fire-arrival probability map"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${OUT_DIR}/model/firefront.nc" --output "${FIGURE_DIR}/fire_probability_final.png" --variable fire_probability --time-index -1 --title "GPU Accelerated Spread: fire probability" --dpi "${DPI}" --no-vectors

log_step "9. Ensemble mean arrival-time map"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${OUT_DIR}/model/firefront.nc" --output "${FIGURE_DIR}/fire_arrival_time.png" --variable arrival_time --title "GPU Accelerated Spread: mean arrival time" --dpi "${DPI}" --no-vectors --cmap magma_r

log_step "10. Fire-probability animation"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${OUT_DIR}/model/firefront.nc" --output "${FIGURE_DIR}/fire_probability.gif" --variable fire_probability --animate --frame-duration-ms 400 --title "GPU Accelerated Spread" --dpi "${GIF_DPI}" --no-vectors

log_step "Pipeline complete: ${OUT_DIR}"

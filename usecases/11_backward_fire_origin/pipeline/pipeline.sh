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

LIKELIHOOD_JSON="${OUT_DIR}/ignition_likelihood.json"
FIRE_OUT="${OUT_DIR}/fire_context"
CONC_PATH="${OUT_DIR}/meteo_context.nc"
mkdir -p "${FIRE_OUT}"

log_step "1. Runtime environment diagnostic"
"${PYTHON}" "${SCRIPTS_DIR}/sprtz_doctor.py"

log_step "2. Backward fire configuration validation"
"${PYTHON}" "${SCRIPTS_DIR}/sprtz.py" validate "${REPO_ROOT}/examples/backward_firefront.json"

log_step "3. Backward fire-origin attribution"
"${PYTHON}" "${SCRIPTS_DIR}/sprtz_backward.py" --config "${REPO_ROOT}/examples/backward_firefront.json" --output "${LIKELIHOOD_JSON}" --model firefront --format json
"${PYTHON}" "${SCRIPTS_DIR}/sprtz_backward.py" --config "${REPO_ROOT}/examples/backward_firefront.json" --output "${OUT_DIR}/ignition_likelihood.nc" --model firefront --format netcdf

log_step "4. SpritzMet meteorological context"
"${PYTHON}" "${SCRIPTS_DIR}/spritzmet.py" --config "${REPO_ROOT}/examples/backward_firefront.json" --output "${CONC_PATH}" --format netcdf

log_step "5. Firefront context simulation"
"${PYTHON}" "${SCRIPTS_DIR}/sprtzfire.py" --config "${REPO_ROOT}/examples/backward_firefront.json" --output-dir "${FIRE_OUT}" --interchange netcdf

log_step "6. Publication-ready 2-D meteorological context map"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${CONC_PATH}" --output "${FIGURE_DIR}/fire_context_map.png" --variable wind_speed --title "Backward Fire Meteorological Context" --dpi "${DPI}" --vector-density 18

log_step "7. Publication-ready meteorological context profile"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" profile "${CONC_PATH}" --output "${FIGURE_DIR}/fire_context_profile.png" --variable wind_speed --x 0 --y 0 --time-axis seconds --title "Backward Fire Meteorological Context Profile" --config "${REPO_ROOT}/examples/backward_firefront.json" --dpi "${DPI}"

log_step "8. Publication-ready 3-D meteorological context surface"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" render3d "${CONC_PATH}" --output "${FIGURE_DIR}/fire_context_3d.png" --variable wind_speed --title "Backward Fire Meteorological Context 3-D" --config "${REPO_ROOT}/examples/backward_firefront.json" --dpi "${DPI}" --mode surface --view northeast --vertical-exaggeration 3

log_step "9. Final fire-arrival probability map"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${FIRE_OUT}/firefront.nc" --output "${FIGURE_DIR}/fire_probability_final.png" --variable fire_probability --time-index -1 --title "Backward Fire Context: fire probability" --dpi "${DPI}" --no-vectors

log_step "10. Ensemble mean arrival-time map"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${FIRE_OUT}/firefront.nc" --output "${FIGURE_DIR}/fire_arrival_time.png" --variable arrival_time --title "Backward Fire Context: mean arrival time" --dpi "${DPI}" --no-vectors --cmap magma_r

log_step "11. Fire-probability animation"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${FIRE_OUT}/firefront.nc" --output "${FIGURE_DIR}/fire_probability.gif" --variable fire_probability --animate --frame-duration-ms 400 --title "Backward Fire Context" --dpi "${GIF_DPI}" --no-vectors

log_step "12. Ignition-likelihood map"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${OUT_DIR}/ignition_likelihood.nc" --output "${FIGURE_DIR}/ignition_likelihood_map.png" --variable ignition_likelihood --title "Backward fire ignition likelihood" --dpi "${DPI}" --no-vectors

log_step "Pipeline complete: ${OUT_DIR}"

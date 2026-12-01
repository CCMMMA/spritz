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
mkdir -p "${OUT_DIR}" "${FIGURE_DIR}" "${MPLCONFIGDIR}" "${XDG_CACHE_HOME}"
export MPLCONFIGDIR XDG_CACHE_HOME
cd "${REPO_ROOT}"

log_step() {
  printf '\n[%s] %s\n' "${USECASE_NAME}" "$1"
}

METEO_PATH="${OUT_DIR}/meteo.nc"
LIKELIHOOD_JSON="${OUT_DIR}/source_likelihood.json"

log_step "1. Runtime environment diagnostic"
"${PYTHON}" "${SCRIPTS_DIR}/sprtz_doctor.py"

log_step "2. Backward plume configuration validation"
"${PYTHON}" "${SCRIPTS_DIR}/sprtz.py" validate "${REPO_ROOT}/examples/backward_plume.json"

log_step "3. SpritzMet meteorology generation"
"${PYTHON}" "${SCRIPTS_DIR}/spritzmet.py" --config "${REPO_ROOT}/examples/backward_plume.json" --output "${METEO_PATH}" --format netcdf

log_step "4. Backward plume-source attribution"
"${PYTHON}" "${SCRIPTS_DIR}/sprtz_backward.py" --config "${REPO_ROOT}/examples/backward_plume.json" --meteo "${METEO_PATH}" --output "${LIKELIHOOD_JSON}" --model gaussian --format json
"${PYTHON}" "${SCRIPTS_DIR}/sprtz_backward.py" --config "${REPO_ROOT}/examples/backward_plume.json" --meteo "${METEO_PATH}" --output "${OUT_DIR}/source_likelihood.nc" --model gaussian --format netcdf

log_step "5. Publication-ready 2-D wind map"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${METEO_PATH}" --output "${FIGURE_DIR}/backward_meteo_map.png" --variable wind_speed --title "Backward Plume Meteorology" --dpi "${DPI}" --vector-density 18

log_step "6. Publication-ready vertical wind profile"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" profile "${METEO_PATH}" --output "${FIGURE_DIR}/backward_meteo_profile.png" --variable wind_speed --x 0 --y 0 --time-axis seconds --title "Backward Plume Wind Profile" --dpi "${DPI}"

log_step "7. Publication-ready 3-D wind surface"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" render3d "${METEO_PATH}" --output "${FIGURE_DIR}/backward_meteo_3d.png" --variable wind_speed --title "Backward Plume Wind Field" --dpi "${DPI}" --mode surface --view northeast --vertical-exaggeration 3

log_step "8. Source-likelihood map"
MPLBACKEND=Agg "${PYTHON}" "${REPO_ROOT}/tools/plotter.py" "${OUT_DIR}/source_likelihood.nc" --output "${FIGURE_DIR}/source_likelihood_map.png" --variable source_likelihood --title "Backward plume source likelihood" --dpi "${DPI}" --no-vectors

log_step "Pipeline complete: ${OUT_DIR}"

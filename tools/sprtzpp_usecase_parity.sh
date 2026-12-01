#!/usr/bin/env bash
# Run the documented use cases with the Python suite (sprtz) and the C++
# implementation (sprtzpp), compare every produced product with
# tools/sprtzpp_compare.py and record wall-clock timings.
#
# Usage (from the repository root, inside an allocation or on a workstation):
#   SPRTZPP_BIN=build/sprtzpp tools/sprtzpp_usecase_parity.sh [results_dir]
#
# Environment:
#   SPRTZPP_BIN   sprtzpp executable (required)
#   PYTHON        Python interpreter with sprtz importable (default: python3)
#   MPI_RANKS     ranks for the MPI runs (default: 4; 0 disables MPI runs)
#   OMP_THREADS   OpenMP threads for the threaded runs (default: nproc)
#   (Python MPI runs of the dispersion cases are added when mpi4py is importable)
#   MPIEXEC       MPI launcher with optional flags, e.g. "mpiexec --bind-to none" (default: mpiexec)
#   GPU_BACKEND   set to "cuda" to add GPU runs (default: empty)
#   UC01_HOURS    hours of use case 01 to downscale (default: 24)
#   UCS           space-separated subset of: uc01 uc02 uc03 uc04 uc06a uc06f uc07 uc09 uc10 uc11
# The results directory receives one sub-folder per use case plus
# timings.csv (case,implementation,variant,seconds,status) and
# parity.csv (case,variant,product,ok,max_abs_diff,max_rel_diff).
set -uo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${REPO_ROOT}"
RESULTS="${1:-${REPO_ROOT}/data/output/sprtzpp_parity}"
BIN="${SPRTZPP_BIN:?set SPRTZPP_BIN to the sprtzpp executable}"
# Resolve to an absolute path (MPI launchers and sub-shells change directory)
# and fail fast instead of recording exit-127 "timings".
if [[ "${BIN}" != */* ]]; then BIN="$(command -v "${BIN}" || true)"; fi
[[ -n "${BIN}" && "${BIN}" != /* ]] && BIN="${REPO_ROOT}/${BIN}"
if [[ -z "${BIN}" || ! -x "${BIN}" ]]; then
  echo "sprtzpp executable not found: ${SPRTZPP_BIN}" >&2
  exit 2
fi
PY="${PYTHON:-python3}"
RANKS="${MPI_RANKS:-4}"
THREADS="${OMP_THREADS:-$(nproc 2>/dev/null || sysctl -n hw.ncpu)}"
MPIEXEC="${MPIEXEC:-mpiexec}"
GPU="${GPU_BACKEND:-}"
UC01_HOURS="${UC01_HOURS:-24}"
UCS="${UCS:-uc01 uc02 uc03 uc04 uc06a uc06f uc07 uc09 uc10 uc11}"
# Python MPI runs need mpi4py; enabled automatically when it imports.
PY_MPI=0
if [[ "${RANKS}" -gt 0 ]] && "${PY}" -c "import mpi4py" > /dev/null 2>&1; then PY_MPI=1; fi
export PYTHONPATH="${REPO_ROOT}/src:${PYTHONPATH:-}"
export MPLBACKEND=Agg
mkdir -p "${RESULTS}"
TIMINGS="${RESULTS}/timings.csv"
PARITY="${RESULTS}/parity.csv"
echo "case,implementation,variant,seconds,status" > "${TIMINGS}"
echo "case,variant,product,ok,max_abs_diff,max_rel_diff" > "${PARITY}"

log() { printf '[%s] %s\n' "$(date -u +'%Y-%m-%dT%H:%M:%SZ')" "$*"; }

# timed <case> <impl> <variant> <logfile> <command...>
timed() {
  local case_name=$1 impl=$2 variant=$3 logfile=$4
  shift 4
  local t0 t1 status
  t0=$("${PY}" -c 'import time; print(time.time())')
  "$@" > "${logfile}" 2>&1
  status=$?
  t1=$("${PY}" -c 'import time; print(time.time())')
  local secs
  secs=$("${PY}" -c "print(f'{${t1}-${t0}:.3f}')")
  echo "${case_name},${impl},${variant},${secs},${status}" >> "${TIMINGS}"
  log "${case_name} ${impl} ${variant}: ${secs} s (exit ${status})"
  return ${status}
}

# compare <case> <reference> <candidate> [extra compare options]
compare() {
  local case_name=$1 ref=$2 cand=$3
  shift 3
  local report="${RESULTS}/${case_name}/compare_$(basename "${cand}").json"
  "${PY}" tools/sprtzpp_compare.py "${ref}" "${cand}" --json-report "${report}" "$@" > /dev/null 2>&1
  "${PY}" - "${report}" "${case_name}" "$(basename "${cand}")" >> "${PARITY}" <<'PY'
import json, sys
for r in json.load(open(sys.argv[1])):
    print(f"{sys.argv[2]},{sys.argv[3]},{r['name']},{r['ok']},{r['max_abs_diff']:.3e},{r['max_rel_diff']:.3e}")
PY
}

# MPIEXEC may carry launcher flags, so split it into words.
read -r -a MPIEXEC_CMD <<< "${MPIEXEC}"
mpirun_cpp() { "${MPIEXEC_CMD[@]}" -n "${RANKS}" "$@"; }

# py_parallel <case> <script> [args]: Python shared-memory (worker processes)
# and MPI frame-decomposition runs of a SpritzWRF -> SpritzMet step, each
# compared with the serial Python product ${RESULTS}/<case>/py.nc.
py_parallel() {
  local case_name=$1 script=$2
  shift 2
  local d="${RESULTS}/${case_name}"
  OMP_NUM_THREADS=1 timed "${case_name}" python "procs${THREADS}" "${d}/py_procs.log" "${PY}" "${script}" "$@" \
    --thread-backend processes --threads-per-rank "${THREADS}" --output "${d}/py_procs.nc"
  compare "${case_name}" "${d}/py.nc" "${d}/py_procs.nc"
  if [[ "${PY_MPI}" == 1 ]]; then
    OMP_NUM_THREADS=1 timed "${case_name}" python "mpi${RANKS}" "${d}/py_mpi.log" mpirun_cpp "${PY}" "${script}" "$@" \
      --parallel mpi --output "${d}/py_mpi.nc"
    compare "${case_name}" "${d}/py.nc" "${d}/py_mpi.nc"
  fi
}

# ------------------------------------------------------------ use case 01
uc01() {
  local d="${RESULTS}/uc01" out="data/output/high_resolution_wind_field"
  mkdir -p "${d}"
  local bbox=(--south 40.78 --north 40.85 --west 14.18 --east 14.33 --dx 100 --dy 100)
  local cfg=(--config usecases/01_high_resolution_wind_field/demo/config.json)
  local frames=(--date 20260621Z0000 --hours "${UC01_HOURS}" --download-dir data/wrf/d03)
  local terrain=()
  local py_terrain=()
  [[ -f "${out}/dem/cop30_naples.tif" ]] && py_terrain+=(--dem "${out}/dem/cop30_naples.tif")
  [[ -f "${out}/landcover/lc100_naples.tif" ]] && py_terrain+=(--land-cover "${out}/landcover/lc100_naples.tif")
  if [[ ${#py_terrain[@]} -gt 0 ]]; then
    "${PY}" tools/sprtzpp_terrain_inputs.py "${bbox[@]}" "${py_terrain[@]}" --output "${d}/terrain_inputs.nc" > "${d}/terrain_inputs.log" 2>&1
    terrain=(--terrain-inputs "${d}/terrain_inputs.nc")
  fi
  timed uc01 python serial "${d}/py.log" "${PY}" usecases/01_high_resolution_wind_field/demo/step_01_downscale_wind.py \
    "${frames[@]}" "${bbox[@]}" "${cfg[@]}" "${py_terrain[@]}" --output "${d}/py.nc"
  py_parallel uc01 usecases/01_high_resolution_wind_field/demo/step_01_downscale_wind.py \
    "${frames[@]}" "${bbox[@]}" "${cfg[@]}" "${py_terrain[@]}"
  OMP_NUM_THREADS=1 timed uc01 cpp serial "${d}/cpp_serial.log" "${BIN}" spritzmet-wrf "${frames[@]}" "${bbox[@]}" "${cfg[@]}" \
    "${terrain[@]}" --output "${d}/cpp_serial.nc"
  OMP_NUM_THREADS="${THREADS}" timed uc01 cpp "openmp${THREADS}" "${d}/cpp_omp.log" "${BIN}" spritzmet-wrf "${frames[@]}" "${bbox[@]}" \
    "${cfg[@]}" "${terrain[@]}" --output "${d}/cpp_omp.nc"
  compare uc01 "${d}/py.nc" "${d}/cpp_serial.nc"
  compare uc01 "${d}/py.nc" "${d}/cpp_omp.nc"
  if [[ "${RANKS}" -gt 0 ]]; then
    OMP_NUM_THREADS=$(( THREADS / RANKS > 0 ? THREADS / RANKS : 1 )) timed uc01 cpp "mpi${RANKS}" "${d}/cpp_mpi.log" \
      mpirun_cpp "${BIN}" spritzmet-wrf "${frames[@]}" "${bbox[@]}" "${cfg[@]}" "${terrain[@]}" --parallel mpi --output "${d}/cpp_mpi.nc"
    compare uc01 "${d}/py.nc" "${d}/cpp_mpi.nc"
  fi
  if [[ -n "${GPU}" ]]; then
    timed uc01 cpp "${GPU}" "${d}/cpp_gpu.log" "${BIN}" spritzmet-wrf "${frames[@]}" "${bbox[@]}" "${cfg[@]}" "${terrain[@]}" \
      --gpu-backend "${GPU}" --output "${d}/cpp_gpu.nc"
    compare uc01 "${d}/py.nc" "${d}/cpp_gpu.nc"
  fi
}

# ------------------------------------------------------------ use case 03
# Large-domain (601 x 351) WRF downscaling used by the satellite evaluation.
uc03() {
  local d="${RESULTS}/uc03"
  mkdir -p "${d}"
  local grid=(--center-lat 40.9769 --center-lon 14.2168 --nx 601 --ny 351 --dx 100 --dy 100)
  local frames=(--date 20240619Z1000 --hours "${UC03_HOURS:-4}" --download-dir data/wrf/d03)
  local phys=(--advanced-physics --bulk-richardson-number 0.0 --mass-consistency-iterations 80 --mass-consistency-relaxation 0.8)
  timed uc03 python serial "${d}/py.log" "${PY}" usecases/03_satellite_ai_evaluation/demo/step_02_prepare_domain.py \
    "${frames[@]}" "${grid[@]}" "${phys[@]}" --output "${d}/py.nc"
  py_parallel uc03 usecases/03_satellite_ai_evaluation/demo/step_02_prepare_domain.py "${frames[@]}" "${grid[@]}" "${phys[@]}"
  OMP_NUM_THREADS=1 timed uc03 cpp serial "${d}/cpp_serial.log" "${BIN}" spritzmet-wrf "${frames[@]}" "${grid[@]}" "${phys[@]}" \
    --output "${d}/cpp_serial.nc"
  OMP_NUM_THREADS="${THREADS}" timed uc03 cpp "openmp${THREADS}" "${d}/cpp_omp.log" "${BIN}" spritzmet-wrf "${frames[@]}" "${grid[@]}" \
    "${phys[@]}" --output "${d}/cpp_omp.nc"
  compare uc03 "${d}/py.nc" "${d}/cpp_serial.nc"
  compare uc03 "${d}/py.nc" "${d}/cpp_omp.nc"
  if [[ "${RANKS}" -gt 0 ]]; then
    OMP_NUM_THREADS=$(( THREADS / RANKS > 0 ? THREADS / RANKS : 1 )) timed uc03 cpp "mpi${RANKS}" "${d}/cpp_mpi.log" \
      mpirun_cpp "${BIN}" spritzmet-wrf "${frames[@]}" "${grid[@]}" "${phys[@]}" --parallel mpi --output "${d}/cpp_mpi.nc"
    compare uc03 "${d}/py.nc" "${d}/cpp_mpi.nc"
  fi
  if [[ -n "${GPU}" ]]; then
    timed uc03 cpp "${GPU}" "${d}/cpp_gpu.log" "${BIN}" spritzmet-wrf "${frames[@]}" "${grid[@]}" "${phys[@]}" --gpu-backend "${GPU}" \
      --output "${d}/cpp_gpu.nc"
    compare uc03 "${d}/py.nc" "${d}/cpp_gpu.nc"
  fi
}

# ------------------------------------------- dispersion use cases (run)
# run_case <case> <config> [sprtz run options]
run_case() {
  local case_name=$1 config=$2
  shift 2
  local d="${RESULTS}/${case_name}"
  mkdir -p "${d}"
  timed "${case_name}" python serial "${d}/py.log" "${PY}" -m sprtz run "${config}" --output-dir "${d}/py" "$@"
  OMP_NUM_THREADS=1 timed "${case_name}" cpp serial "${d}/cpp_serial.log" "${BIN}" run "${config}" --output-dir "${d}/cpp_serial" "$@"
  OMP_NUM_THREADS="${THREADS}" timed "${case_name}" cpp "openmp${THREADS}" "${d}/cpp_omp.log" "${BIN}" run "${config}" \
    --output-dir "${d}/cpp_omp" "$@"
  compare "${case_name}" "${d}/py" "${d}/cpp_serial"
  compare "${case_name}" "${d}/py" "${d}/cpp_omp"
  if [[ "${RANKS}" -gt 0 ]]; then
    # SpritzFire MPI draws each rank's realizations from seed + rank, so its
    # products are statistically (not bitwise) equivalent to serial ones: the
    # C++ MPI product is compared with the Python MPI product instead.
    local mpi_ref="${d}/py"
    if [[ "${PY_MPI}" == 1 ]]; then
      timed "${case_name}" python "mpi${RANKS}" "${d}/py_mpi.log" \
        mpirun_cpp "${PY}" -m sprtz run "${config}" --output-dir "${d}/py_mpi" --parallel mpi "$@"
      if [[ "${FIRE_CASE:-0}" == 1 ]]; then
        mpi_ref="${d}/py_mpi"
      else
        # Python under MPI must reproduce its own serial product.
        compare "${case_name}" "${d}/py" "${d}/py_mpi"
      fi
    fi
    OMP_NUM_THREADS=$(( THREADS / RANKS > 0 ? THREADS / RANKS : 1 )) timed "${case_name}" cpp "mpi${RANKS}" "${d}/cpp_mpi.log" \
      mpirun_cpp "${BIN}" run "${config}" --output-dir "${d}/cpp_mpi" --parallel mpi "$@"
    if [[ "${FIRE_CASE:-0}" != 1 || "${PY_MPI}" == 1 ]]; then
      compare "${case_name}" "${mpi_ref}" "${d}/cpp_mpi"
    fi
  fi
  if [[ -n "${GPU}" ]]; then
    timed "${case_name}" cpp "${GPU}" "${d}/cpp_gpu.log" "${BIN}" run "${config}" --output-dir "${d}/cpp_gpu" --gpu-backend "${GPU}" "$@"
    compare "${case_name}" "${d}/py" "${d}/cpp_gpu"
  fi
}

# Use-case configurations are generated by the Python pipelines; build them
# by running each pipeline's configuration stage through its demo script.
uc_config() {
  local uc=$1 out=$2
  case "${uc}" in
    # Documented single-fire case of usecases/02_wildfire_arson_effects/demo/README.md.
    uc02) "${PY}" usecases/02_wildfire_arson_effects/demo/step_02_build_config.py --output "${out}" \
            --center-lat 40.827 --center-lon 14.518 --nx 201 --ny 201 --dx 100 --dy 100 --material plastic \
            --start 20240731Z1000 --end 20240801Z1000 --duration-s 86400 --area-m2 2500 \
            --field-z-levels 2.5,5,10,15,20,25,30,35,40,45,50,60,70,80,90,100,125,150,175,200,250,300,350,400,450,500,600,700,800,900,1000,1250,1500,1750,2000 ;;
    uc04) "${PY}" usecases/04_production_incidents/demo/step_01_build_config.py --output "${out}" ;;
    uc06a) "${PY}" usecases/06_acerra_waste_to_energy/demo/step_01_build_config.py --output "${out}" ;;
  esac
}

uc02() {
  local d="${RESULTS}/uc02"
  mkdir -p "${d}"
  uc_config uc02 "${d}/config.json" > "${d}/config.log" 2>&1 || { log "uc02 config generation failed"; return; }
  run_case uc02 "${d}/config.json" --backend gaussian --output-interval 3600
  run_case uc02_particles "${d}/config.json" --backend particles --output-interval 3600
}
uc04() {
  local d="${RESULTS}/uc04"
  mkdir -p "${d}"
  uc_config uc04 "${d}/config.json" > "${d}/config.log" 2>&1 || { log "uc04 config generation failed"; return; }
  run_case uc04 "${d}/config.json" --backend gaussian --output-interval 3600
}
uc06a() {
  local d="${RESULTS}/uc06a"
  mkdir -p "${d}"
  uc_config uc06a "${d}/config.json" > "${d}/config.log" 2>&1 || { log "uc06a config generation failed"; return; }
  run_case uc06a "${d}/config.json" --backend gaussian --output-interval 3600
}
# UC06f/UC07/UC09/UC11 use the same configurations as their pipelines.
uc06f() { FIRE_CASE=1 run_case uc06f examples/wildfire_scenario.json --backend firefront; }
uc07() { FIRE_CASE=1 run_case uc07 examples/wildfire_scenario.json --backend fire+puff; }
uc09() { FIRE_CASE=1 run_case uc09 examples/wildfire_scenario_parallel.json --backend firefront; }
uc10() {
  # Backward attribution stays Python-only; the forward SpritzMet product is compared.
  local d="${RESULTS}/uc10"
  mkdir -p "${d}"
  timed uc10 python spritzmet "${d}/py.log" "${PY}" scripts/spritzmet.py --config examples/backward_plume.json --output "${d}/py_meteo.nc" --format netcdf
  timed uc10 cpp spritzmet "${d}/cpp.log" "${BIN}" spritzmet --config examples/backward_plume.json --output "${d}/cpp_meteo.nc" --format netcdf
  compare uc10 "${d}/py_meteo.nc" "${d}/cpp_meteo.nc"
}
uc11() { FIRE_CASE=1 run_case uc11 examples/backward_firefront.json --backend firefront; }

log "results: ${RESULTS}; sprtzpp=${BIN}; threads=${THREADS}; ranks=${RANKS}; gpu=${GPU:-none}"
for uc in ${UCS}; do
  log "=== ${uc}"
  "${uc}"
done
log "timings: ${TIMINGS}"
log "parity: ${PARITY}"

"""Python/C++ parity checks for the sprtzpp implementation.

Skipped unless ``SPRTZPP_BIN`` points to a built ``sprtzpp`` executable, so
the Python suite never depends on a C++ toolchain. CI builds sprtzpp and sets
the variable.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from sprtz.io.netcdf_cf import available as netcdf_available
from sprtz.workflow import run_workflow

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

from sprtzpp_compare import compare_path  # noqa: E402

BIN = os.environ.get("SPRTZPP_BIN")
pytestmark = pytest.mark.skipif(not BIN or not Path(BIN).exists(), reason="SPRTZPP_BIN not set to a built sprtzpp executable")

CASES = [
    ("minimal.json", "gaussian", "json"),
    ("minimal.json", "particles", "json"),
    ("minimal.inp", "gaussian", "json"),
    ("wildfire_minimal.json", "firefront", "json"),
    ("wildfire_minimal.json", "fire+puff", "json"),
    ("minimal.json", "gaussian", "netcdf"),
    ("minimal.json", "particles", "netcdf"),
    ("wildfire_minimal.json", "firefront", "netcdf"),
    # Georeferenced timed ignitions, > 127 cells, CF absolute time axis.
    ("wildfire_scenario.json", "firefront", "netcdf"),
    ("wildfire_scenario.json", "fire+puff", "netcdf"),
    # Opt-in counter-based RNG with RandomFront spotting.
    ("wildfire_scenario_parallel.json", "firefront", "netcdf"),
    # Opt-in per-block particle streams: dense grid + receptor output.
    ("particles_parallel_rng.json", "particles", "netcdf"),
    ("particles_parallel_rng.json", "particles", "json"),
]


@pytest.mark.parametrize("example,backend,interchange", CASES)
def test_sprtzpp_matches_python(tmp_path: Path, example: str, backend: str, interchange: str) -> None:
    if interchange == "netcdf" and not netcdf_available():
        pytest.skip("netCDF4 not installed")
    config = REPO / "examples" / example
    py_out = tmp_path / "python"
    cpp_out = tmp_path / "cpp"
    run_workflow(config, py_out, backend=backend, interchange=interchange)
    subprocess.run(
        [str(BIN), "run", str(config), "--output-dir", str(cpp_out), "--backend", backend, "--interchange", interchange],
        check=True,
        capture_output=True,
    )
    reports = compare_path(py_out, cpp_out, rtol=1e-9, atol=1e-9)
    assert reports
    failures = [(r.name, r.messages[:3]) for r in reports if not r.ok]
    assert not failures, failures


@pytest.mark.parametrize("example,backend", [("particles_parallel_rng.json", "particles"), ("wildfire_scenario_parallel.json", "firefront")])
def test_sprtzpp_parallel_rng_thread_independent(tmp_path: Path, example: str, backend: str) -> None:
    """Order-independent random streams: products do not depend on the OpenMP thread count."""
    config = REPO / "examples" / example
    outputs = []
    for threads in (1, 3):
        out = tmp_path / f"omp{threads}"
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        subprocess.run(
            [str(BIN), "run", str(config), "--output-dir", str(out), "--backend", backend, "--threads", str(threads)],
            check=True,
            capture_output=True,
            env=env,
        )
        outputs.append(out)
    reports = compare_path(outputs[0], outputs[1], rtol=0.0, atol=0.0)
    assert reports and all(r.ok for r in reports), [(r.name, r.messages[:3]) for r in reports if not r.ok]


def test_sprtzpp_validate_and_doctor() -> None:
    subprocess.run([str(BIN), "validate", str(REPO / "examples" / "minimal.json")], check=True, capture_output=True)
    subprocess.run([str(BIN), "doctor"], check=True, capture_output=True)

"""Parallel execution must not change SpritzWRF -> SpritzMet results.

The hourly WRF-like inputs below carry spatial structure and the tests enable
the advanced wind physics, whose mass-consistency solver couples neighbouring
rows: a decomposition that applied it to row slabs would fail here.

* Python: serial, worker threads, worker processes, checkpoint intervals and
  (when ``mpi4py`` and an ``mpiexec`` launcher are available) MPI ``frames``
  and ``rows`` decompositions are compared bit-for-bit.
* C++: when ``SPRTZPP_BIN`` points to a built ``sprtzpp`` the same matrix is
  run with OpenMP and MPI and compared with the Python serial product at the
  parity tolerance.
"""

from __future__ import annotations

import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from sprtz.io.netcdf_cf import available as netcdf_available

REPO = Path(__file__).resolve().parents[1]
STEP = REPO / "usecases" / "01_high_resolution_wind_field" / "demo" / "step_01_downscale_wind.py"
sys.path.insert(0, str(REPO / "tools"))

from sprtzpp_compare import compare_path  # noqa: E402

pytestmark = pytest.mark.skipif(not netcdf_available(), reason="netCDF4 not installed")

HOURS = 5
GRID_ARGS = ["--center-lat", "40.05", "--center-lon", "14.05", "--nx", "17", "--ny", "13", "--dx", "250", "--dy", "250"]
PHYSICS_ARGS = ["--advanced-physics", "--mass-consistency-iterations", "20", "--field-z-levels", "10,50,150"]


def _write_wrf_hours(directory: Path, hours: int = HOURS) -> None:
    from netCDF4 import Dataset  # type: ignore

    directory.mkdir(parents=True, exist_ok=True)
    ny, nx, nz = 9, 10, 3
    lat, lon = np.meshgrid(np.linspace(40.0, 40.1, ny), np.linspace(14.0, 14.1, nx), indexing="ij")
    for hour in range(hours):
        with Dataset(directory / f"wrf5_d03_20260621Z{hour:02d}00.nc", "w") as ds:
            ds.createDimension("Time", 1)
            ds.createDimension("DateStrLen", 19)
            ds.createDimension("bottom_top", nz)
            ds.createDimension("south_north", ny)
            ds.createDimension("west_east", nx)
            times = ds.createVariable("Times", "S1", ("Time", "DateStrLen"))
            times[0, :] = np.asarray(list(f"2026-06-21_{hour:02d}:00:00"), dtype="S1")
            for name, values in (("XLAT", lat), ("XLONG", lon)):
                ds.createVariable(name, "f8", ("Time", "south_north", "west_east"))[0] = values
            phase = 0.3 * hour
            levels = np.arange(1, nz + 1)[:, None, None]
            u = (3.0 + levels) * np.cos(6.0 * lat + phase) + 0.5 * np.sin(9.0 * lon)
            v = (1.0 + 0.5 * levels) * np.sin(7.0 * lon - phase) + 0.2 * np.cos(5.0 * lat)
            ds.createVariable("U", "f8", ("Time", "bottom_top", "south_north", "west_east"))[0] = u
            ds.createVariable("V", "f8", ("Time", "bottom_top", "south_north", "west_east"))[0] = v
            for name, values in (
                ("U10", 0.8 * u[0]),
                ("V10", 0.8 * v[0]),
                ("T2", 290.0 + hour + 2.0 * np.sin(4.0 * lat)),
                ("RH2", 55.0 + 10.0 * np.cos(3.0 * lon)),
                ("RAINRATE", np.abs(np.sin(lat * lon + hour))),
            ):
                ds.createVariable(name, "f8", ("Time", "south_north", "west_east"))[0] = values


def _frame_args(wrf_dir: Path, output: Path) -> list[str]:
    return [
        "--date", "20260621Z0000", "--hours", str(HOURS), "--download-dir", str(wrf_dir),
        *GRID_ARGS, *PHYSICS_ARGS, "--output", str(output),
    ]


def _run_python(args: list[str]) -> None:
    spec = importlib.util.spec_from_file_location("uc01_step_parallel_test", STEP)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.main(args) == 0


def _assert_identical(reference: Path, candidate: Path, tol: float = 0.0) -> None:
    reports = compare_path(reference, candidate, rtol=tol, atol=tol)
    assert reports
    failures = [(r.name, r.messages[:3]) for r in reports if not r.ok]
    assert not failures, failures


@pytest.fixture(scope="module")
def serial_product(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Path]:
    root = tmp_path_factory.mktemp("parallel_equivalence")
    wrf_dir = root / "wrf"
    _write_wrf_hours(wrf_dir)
    reference = root / "serial.nc"
    _run_python(_frame_args(wrf_dir, reference) + ["--checkpoint-interval", "0"])
    return wrf_dir, reference


@pytest.mark.parametrize(
    "extra",
    [
        ["--thread-backend", "threads", "--threads-per-rank", "3"],
        ["--thread-backend", "processes", "--threads-per-rank", "2"],
        ["--thread-backend", "auto", "--threads-per-rank", "2"],
        ["--checkpoint-interval", "1"],
        ["--checkpoint-interval", "2", "--decomposition", "rows"],
    ],
    ids=["kernel-threads", "frame-processes", "auto", "checkpoint-every-frame", "rows-serial"],
)
def test_python_shared_memory_matches_serial(tmp_path: Path, serial_product: tuple[Path, Path], extra: list[str]) -> None:
    from sprtz.parallel import set_kernel_threads

    wrf_dir, reference = serial_product
    out = tmp_path / "candidate.nc"
    try:
        _run_python(_frame_args(wrf_dir, out) + extra)
    finally:
        set_kernel_threads(1)
    _assert_identical(reference, out)


def test_netcdf_deflate_level_changes_storage_not_values(tmp_path: Path, serial_product: tuple[Path, Path]) -> None:
    from netCDF4 import Dataset  # type: ignore

    wrf_dir, reference = serial_product
    out = tmp_path / "uncompressed.nc"
    _run_python(_frame_args(wrf_dir, out) + ["--netcdf-deflate-level", "0"])
    _assert_identical(reference, out)
    with Dataset(out) as ds:
        assert not ds.variables["eastward_wind"].filters()["zlib"]
        assert ds.variables["eastward_wind"].chunking() == [1, 1, 13, 17]
    with Dataset(reference) as ds:
        assert ds.variables["eastward_wind"].filters()["complevel"] == 4
    with pytest.raises(SystemExit):
        _run_python(_frame_args(wrf_dir, tmp_path / "bad.nc") + ["--netcdf-deflate-level", "12"])


def _mpi_launcher(ranks: int) -> list[str] | None:
    launcher = shutil.which("mpiexec") or shutil.which("mpirun")
    if launcher is None or importlib.util.find_spec("mpi4py") is None:
        return None
    version = subprocess.run([launcher, "--version"], capture_output=True, text=True, check=False)
    banner = (version.stdout + version.stderr).lower()
    # Open MPI refuses more ranks than detected cores (2 on CI runners) unless
    # oversubscription is allowed; MPICH and Intel MPI accept it by default.
    is_open_mpi = any(tag in banner for tag in ("open mpi", "openrte", "open-mpi", "prte"))
    flags = ["--oversubscribe"] if is_open_mpi else []
    return [launcher, *flags, "-n", str(ranks)]


@pytest.mark.parametrize("ranks,decomposition", [(2, "frames"), (3, "frames"), (2, "rows")])
def test_python_mpi_matches_serial(
    tmp_path: Path, serial_product: tuple[Path, Path], ranks: int, decomposition: str
) -> None:
    launcher = _mpi_launcher(ranks)
    if launcher is None:
        pytest.skip("mpi4py or an MPI launcher is not available")
    wrf_dir, reference = serial_product
    out = tmp_path / f"mpi_{ranks}_{decomposition}.nc"
    env = {**os.environ, "PYTHONPATH": f"{REPO / 'src'}{os.pathsep}{os.environ.get('PYTHONPATH', '')}", "OMP_NUM_THREADS": "1"}
    subprocess.run(
        [*launcher, sys.executable, str(STEP), *_frame_args(wrf_dir, out), "--parallel", "mpi", "--decomposition", decomposition],
        check=True,
        capture_output=True,
        env=env,
        timeout=600,
    )
    _assert_identical(reference, out)


BIN = os.environ.get("SPRTZPP_BIN")
needs_cpp = pytest.mark.skipif(not BIN or not Path(BIN).exists(), reason="SPRTZPP_BIN not set to a built sprtzpp executable")


@needs_cpp
@pytest.mark.parametrize(
    "threads,ranks,extra",
    [
        (1, 1, []),
        (4, 1, []),
        (4, 1, ["--decomposition", "rows"]),
        (1, 2, []),
        (2, 3, []),
        (1, 2, ["--decomposition", "rows"]),
        (1, 1, ["--checkpoint-interval", "1"]),
        (1, 3, ["--checkpoint-interval", "1"]),
    ],
    ids=["serial", "omp4-frames", "omp4-rows", "mpi2-frames", "mpi3xomp2-frames", "mpi2-rows", "checkpoint-every-frame",
         "mpi3-frames-checkpoint-every-frame"],
)
def test_sprtzpp_parallel_matches_python_serial(
    tmp_path: Path, serial_product: tuple[Path, Path], threads: int, ranks: int, extra: list[str]
) -> None:
    wrf_dir, reference = serial_product
    out = tmp_path / "cpp.nc"
    command = [str(BIN), "spritzmet-wrf", *_frame_args(wrf_dir, out), *extra]
    if ranks > 1:
        launcher = _mpi_launcher(ranks)
        if launcher is None:
            pytest.skip("no MPI launcher available")
        command = [*launcher, *command, "--parallel", "mpi"]
    env = {**os.environ, "OMP_NUM_THREADS": str(threads)}
    subprocess.run(command, check=True, capture_output=True, env=env, timeout=600)
    _assert_identical(reference, out, tol=1e-9)


@pytest.mark.parametrize("implementation", ["python", "cpp"])
def test_mpi_rank_failure_aborts_instead_of_hanging(
    tmp_path: Path, serial_product: tuple[Path, Path], implementation: str
) -> None:
    """A rank-local error (bad --field-z-levels) must abort all ranks promptly."""
    if implementation == "cpp" and (not BIN or not Path(BIN).exists()):
        pytest.skip("SPRTZPP_BIN not set to a built sprtzpp executable")
    launcher = _mpi_launcher(2)
    if launcher is None:
        pytest.skip("mpi4py or an MPI launcher is not available")
    wrf_dir, _reference = serial_product
    args = [a if a != "10,50,150" else "10,50" for a in _frame_args(wrf_dir, tmp_path / "bad.nc")]
    program = [sys.executable, str(STEP)] if implementation == "python" else [str(BIN), "spritzmet-wrf"]
    env = {**os.environ, "PYTHONPATH": f"{REPO / 'src'}{os.pathsep}{os.environ.get('PYTHONPATH', '')}", "OMP_NUM_THREADS": "1"}
    completed = subprocess.run(
        [*launcher, *program, *args, "--parallel", "mpi", "--decomposition", "rows"],
        capture_output=True,
        env=env,
        timeout=120,
        check=False,
    )
    assert completed.returncode != 0
    assert not (tmp_path / "bad.nc").exists()

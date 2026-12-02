"""Exact (bit-identical) MPI work splits of the stochastic models.

With order-independent random streams (``fire.rng_mode = "parallel"``,
``run.particle_rng_mode = "parallel"``) every draw is keyed by a global index
(realization, particle block), so the MPI decompositions reproduce serial
products bit for bit:

* SpritzFire: ranks hold balanced blocks of global realizations
  (``FireFront.set_realization_offset``) and max-reduce the per-step ROS grid
  (``FireFront.ros_reducer``). The ranks are emulated with threads that meet
  at a barrier, so the collective logic is tested without MPI.
* Particles and SpritzFire under a real ``mpiexec`` when ``mpi4py`` and a
  launcher are available.
* The sprtzpp Gaussian and particle dense NetCDF outputs, whose map chunks are
  compressed by the ranks that own them, are identical to the serial
  products, including ranks that own no map.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import threading
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from sprtz.config import FireConfig, SpottingConfig
from sprtz.models.firefront import FireFront
from sprtz.models.firefront_mpi import combine_counts, realization_range

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))


def _front(cfg: FireConfig) -> FireFront:
    ny, nx = 41, 45
    yy, xx = np.mgrid[0:ny, 0:nx]
    dem = (5.0 * np.sin(xx / 7.0) + 3.0 * np.cos(yy / 5.0)).astype(np.float32)
    fuel = np.full((ny, nx), 3, dtype=np.int8)
    fuel[:, 30] = 0  # a fire break that only spotting can cross
    fuel[10:15, 5:12] = 1
    front = FireFront(dem, fuel, cfg, dx=30.0)
    front.set_ignitions([(20, 20)], 0.0)
    return front


def _wind(shape: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    return np.full(shape, 8.0, dtype=np.float32), np.full(shape, 1.2, dtype=np.float32)


class _ThreadMaxReducer:
    """Element-wise maximum over ``n`` threads (an emulated MPI_Allreduce)."""

    def __init__(self, n: int) -> None:
        self.barrier = threading.Barrier(n)
        self.parts: list[np.ndarray | None] = [None] * n
        self.result: np.ndarray | None = None

    def __call__(self, index: int, grid: np.ndarray) -> np.ndarray:
        self.parts[index] = grid.copy()
        if self.barrier.wait() == 0:
            self.result = np.maximum.reduce([p for p in self.parts if p is not None])
        self.barrier.wait()
        out = self.result.copy()  # type: ignore[union-attr]
        self.barrier.wait()
        return out


@pytest.mark.parametrize("ranks,spotting", [(2, False), (3, True), (4, True)])
def test_fire_realization_split_is_bit_identical(ranks: int, spotting: bool) -> None:
    total = 7
    cfg = FireConfig(realizations=total, rng_mode="parallel", seed=11, t_max_seconds=2400.0, output_interval_seconds=600.0,
                     spotting=spotting, spotting_config=SpottingConfig(intensity_threshold_kw_m=5.0))
    serial_front = _front(cfg)
    ws, wd = _wind((serial_front.ny, serial_front.nx))
    serial = serial_front.run(ws, wd)

    reducer = _ThreadMaxReducer(ranks)
    fronts: list[FireFront] = []
    results: list[dict | None] = [None] * ranks
    ranges = [realization_range(total, ranks, r, balanced=True) for r in range(ranks)]
    for r, (start, end) in enumerate(ranges):
        front = _front(replace(cfg, realizations=end - start))
        front.set_realization_offset(start)
        front.ros_reducer = (lambda grid, r=r: reducer(r, grid))
        fronts.append(front)

    def work(r: int) -> None:
        results[r] = fronts[r].run(ws, wd)

    threads = [threading.Thread(target=work, args=(r,)) for r in range(ranks)]
    for t in threads:
        t.start()
    for t in threads:
        t.join(timeout=120)
    assert all(res is not None for res in results)

    # Every realization equals the same realization of the serial run.
    burning = np.concatenate([f.burning for f in fronts])
    arrived = np.concatenate([f.arrived for f in fronts])
    np.testing.assert_array_equal(burning, serial_front.burning)
    np.testing.assert_array_equal(arrived, serial_front.arrived)
    # The ROS reduction makes the (spotting-relevant) intensity global.
    for res in results:
        np.testing.assert_array_equal(res["intensity"], serial["intensity"])  # type: ignore[index]
    # Snapshot probabilities rebuilt from integer counts are exact.
    parts = [(end - start, [{**s, "fire_probability": np.rint(s["fire_probability"].astype(np.float64) * (end - start))}
                            for s in res["snapshots"]]) for (start, end), res in zip(ranges, results)]  # type: ignore[index]
    combined = combine_counts(parts, total)
    assert len(combined) == len(serial["snapshots"])
    for got, want in zip(combined, serial["snapshots"]):
        assert got["t"] == want["t"]
        np.testing.assert_array_equal(got["fire_probability"], want["fire_probability"])
        np.testing.assert_array_equal(got["intensity"], want["intensity"])


def test_realization_range_balanced_and_ceil() -> None:
    assert [realization_range(10, 4, r, True) for r in range(4)] == [(0, 3), (3, 6), (6, 8), (8, 10)]
    assert [realization_range(10, 4, r, False) for r in range(4)] == [(0, 3), (3, 6), (6, 9), (9, 10)]
    assert realization_range(2, 4, 3, True) == (2, 2)


@pytest.mark.parametrize("interval", [900.0, 7.0, 1e9])
def test_ros_reduction_count_matches_run_loop(interval: float) -> None:
    # Idle MPI ranks join exactly the reductions of ``run``: one per step
    # whose intensity is read, plus the result when the last step was not.
    cfg = FireConfig(realizations=1, rng_mode="parallel", t_max_seconds=1234.0, output_interval_seconds=interval)
    front = _front(cfg)
    calls = []
    front.ros_reducer = lambda grid: calls.append(1) or grid
    ws, wd = _wind((front.ny, front.nx))
    front.run(ws, wd)
    assert len(calls) == front.ros_reduction_count()
    assert 0 < len(calls) <= front.step_count() + 1


# --------------------------------------------------------------- real MPI runs
def _mpi_launcher(ranks: int) -> list[str] | None:
    launcher = shutil.which("mpiexec") or shutil.which("mpirun")
    if launcher is None or importlib.util.find_spec("mpi4py") is None:
        return None
    banner = subprocess.run([launcher, "--version"], capture_output=True, text=True, check=False)
    text = (banner.stdout + banner.stderr).lower()
    flags = ["--oversubscribe"] if any(t in text for t in ("open mpi", "openrte", "open-mpi", "prte")) else []
    return [launcher, *flags, "-n", str(ranks)]


def _scenario(path: Path, backend_section: dict) -> Path:
    cfg = json.loads((REPO / "examples" / "minimal.json").read_text(encoding="utf-8"))
    for key, value in backend_section.items():
        cfg.setdefault(key, {}).update(value)
    path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    return path


def _run(cmd: list[str], env_extra: dict | None = None) -> None:
    env = {**os.environ, "PYTHONPATH": f"{REPO / 'src'}{os.pathsep}{os.environ.get('PYTHONPATH', '')}", "OMP_NUM_THREADS": "1",
           **(env_extra or {})}
    subprocess.run(cmd, check=True, capture_output=True, env=env, timeout=600)


def _assert_same(reference: Path, candidate: Path) -> None:
    from sprtzpp_compare import compare_path  # noqa: PLC0415

    reports = compare_path(reference, candidate, rtol=0.0, atol=0.0)
    assert reports and all(r.ok for r in reports), [str(r) for r in reports if not r.ok]


@pytest.mark.parametrize("backend,section", [
    ("particles", {"run": {"particles": 6000, "particle_rng_mode": "parallel", "particle_rng_block_size": 512}}),
    ("firefront", {"fire": {"realizations": 6, "rng_mode": "parallel", "t_max_seconds": 3600.0, "spotting": True}}),
    # No spotting: ROS reductions only at snapshots and the result, with
    # ranks that hold no realization (2 realizations on 3 or 8 ranks).
    ("firefront", {"fire": {"realizations": 2, "rng_mode": "parallel", "t_max_seconds": 3600.0, "output_interval_seconds": 700.0}}),
])
@pytest.mark.parametrize("ranks", [2, 3])
def test_python_mpi_exact_split_matches_serial(tmp_path: Path, backend: str, section: dict, ranks: int) -> None:
    launcher = _mpi_launcher(ranks)
    if launcher is None:
        pytest.skip("mpi4py or an MPI launcher is not available")
    cfg = _scenario(tmp_path / "cfg.json", section)
    serial, mpi = tmp_path / "serial", tmp_path / "mpi"
    base = [sys.executable, "-m", "sprtz", "run", str(cfg), "--backend", backend, "--interchange", "netcdf"]
    _run([*base, "--output-dir", str(serial)])
    _run([*launcher, *base, "--output-dir", str(mpi), "--parallel", "mpi"])
    _assert_same(serial, mpi)


BIN = os.environ.get("SPRTZPP_BIN")


@pytest.mark.skipif(not BIN or not Path(BIN).exists(), reason="SPRTZPP_BIN not set to a built sprtzpp executable")
@pytest.mark.parametrize("backend,section", [
    ("particles", {"run": {"particles": 6000, "particle_rng_mode": "parallel", "particle_rng_block_size": 512}}),
    ("firefront", {"fire": {"realizations": 6, "rng_mode": "parallel", "t_max_seconds": 3600.0, "spotting": True}}),
    # No spotting: ROS reductions only at snapshots and the result, with
    # ranks that hold no realization (2 realizations on 3 or 8 ranks).
    ("firefront", {"fire": {"realizations": 2, "rng_mode": "parallel", "t_max_seconds": 3600.0, "output_interval_seconds": 700.0}}),
])
@pytest.mark.parametrize("ranks", [2, 3, 8])
def test_sprtzpp_mpi_exact_split_matches_serial(tmp_path: Path, backend: str, section: dict, ranks: int) -> None:
    launcher = _mpi_launcher(ranks)
    if launcher is None:
        pytest.skip("no MPI launcher available")
    cfg = _scenario(tmp_path / "cfg.json", section)
    serial, mpi = tmp_path / "serial", tmp_path / "mpi"
    base = [str(BIN), "run", str(cfg), "--backend", backend, "--interchange", "netcdf"]
    _run([*base, "--output-dir", str(serial)])
    _run([*launcher, *base, "--output-dir", str(mpi), "--parallel", "mpi"])
    _assert_same(serial, mpi)


GAUSSIAN_GRID = {"run": {"output_interval_s": 60.0, "output_duration_s": 180.0, "field_z_levels": [1.5, 10.0, 50.0]}}


@pytest.mark.skipif(not BIN or not Path(BIN).exists(), reason="SPRTZPP_BIN not set to a built sprtzpp executable")
@pytest.mark.parametrize("mode,levels", [("grid", [1.5, 10.0, 50.0]), ("both", [10.0])])
@pytest.mark.parametrize("ranks", [2, 3, 8])
def test_sprtzpp_gaussian_mpi_encoded_chunks_match_serial(tmp_path: Path, mode: str, levels: list[float], ranks: int) -> None:
    launcher = _mpi_launcher(ranks)
    if launcher is None:
        pytest.skip("no MPI launcher available")
    cfg = _scenario(tmp_path / "cfg.json", {"run": {**GAUSSIAN_GRID["run"], "concentration_output": mode, "field_z_levels": levels}})
    serial, mpi = tmp_path / "serial", tmp_path / "mpi"
    base = [str(BIN), "run", str(cfg), "--backend", "gaussian", "--interchange", "netcdf"]
    _run([*base, "--output-dir", str(serial)])
    _run([*launcher, *base, "--output-dir", str(mpi), "--parallel", "mpi"])
    _assert_same(serial, mpi)


@pytest.mark.skipif(not BIN or not Path(BIN).exists(), reason="SPRTZPP_BIN not set to a built sprtzpp executable")
@pytest.mark.parametrize("ranks", [2, 3, 8])
def test_sprtzpp_particles_mpi_encoded_levels_match_serial(tmp_path: Path, ranks: int) -> None:
    launcher = _mpi_launcher(ranks)
    if launcher is None:
        pytest.skip("no MPI launcher available")
    cfg_path = _scenario(tmp_path / "cfg.json", {"run": {
        "particles": 6000, "particle_rng_mode": "parallel", "particle_rng_block_size": 512, "concentration_output": "both",
        "field_z_levels": [1.5, 10.0, 50.0, 120.0], "output_interval_s": 60.0, "output_duration_s": 180.0}})
    # A second source exercises the per-cell accumulation over sources.
    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    second = {**cfg["sources"][0], "id": "S2", "x": float(cfg["sources"][0]["x"]) + 400.0}
    cfg["sources"].append(second)
    cfg_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    serial, mpi = tmp_path / "serial", tmp_path / "mpi"
    base = [str(BIN), "run", str(cfg_path), "--backend", "particles", "--interchange", "netcdf"]
    _run([*base, "--output-dir", str(serial)])
    _run([*launcher, *base, "--output-dir", str(mpi), "--parallel", "mpi"])
    _assert_same(serial, mpi)

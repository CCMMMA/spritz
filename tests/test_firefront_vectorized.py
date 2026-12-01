"""SpritzFire vectorised CA step, grid orientation, ignition schedule and CF time."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from sprtz.config import FireConfig, from_mapping, load_config
from sprtz.models.firefront import (
    FireFront,
    counter_uniform,
    demo_firefront_from_config,
    ignition_schedule,
)

REPO = Path(__file__).resolve().parents[1]


def _terrain(ny: int, nx: int, seed: int = 5) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:ny, 0:nx]
    dem = (40.0 * np.sin(xx / 9.0) + 25.0 * np.cos(yy / 7.0)).astype(np.float32)
    fuel = rng.integers(0, 7, size=(ny, nx)).astype(np.int8)
    fuel[ny // 2 - 2 : ny // 2 + 3, nx // 2 - 2 : nx // 2 + 3] = 4
    return dem, fuel


def _pair(cfg: FireConfig, ny: int, nx: int, ws: float) -> tuple[FireFront, FireFront]:
    dem, fuel = _terrain(ny, nx)
    fast = FireFront(dem, fuel, cfg, dx=50.0)
    slow = FireFront(dem, fuel, cfg, dx=50.0)
    slow._ca_step = slow._ca_step_reference  # type: ignore[method-assign]
    for front in (fast, slow):
        front.set_ignitions([(ny // 2, nx // 2)], 0.0)
    wind = np.full((ny, nx), ws, dtype=np.float32)
    direction = np.full((ny, nx), 0.9, dtype=np.float32)
    fast.run(wind, direction)
    slow.run(wind, direction)
    return fast, slow


@pytest.mark.parametrize("ros_model", ["wang", "classic"])
def test_vectorised_step_matches_reference_loop(ros_model: str) -> None:
    # 140 > 127 cells also guards the former int8 neighbour-offset overflow.
    cfg = FireConfig(realizations=6, t_max_seconds=3600, output_interval_seconds=900, seed=11, ros_model=ros_model)
    fast, slow = _pair(cfg, 140, 133, 9.0)
    assert np.array_equal(fast.burning, slow.burning)
    assert np.array_equal(fast.arrived, slow.arrived)
    assert np.array_equal(fast._current_intensity, slow._current_intensity)
    for a, b in zip(fast.snapshots, slow.snapshots):
        assert np.array_equal(a["fire_probability"], b["fire_probability"])
    assert fast.burning.sum() > 6 * 20


def test_vectorised_step_exact_with_in_step_commits() -> None:
    # Very strong wind and coarse steps make transitions commit within the
    # step that proposed them: the exact fallback path must keep parity.
    cfg = FireConfig(realizations=3, t_max_seconds=12000, output_interval_seconds=3000, seed=4)
    fast, slow = _pair(cfg, 41, 41, 40.0)
    assert np.array_equal(fast.arrived, slow.arrived)


def test_northward_spread_increases_row_index() -> None:
    n = 41
    front = FireFront(np.zeros((n, n), np.float32), np.full((n, n), 3, np.int8), FireConfig(realizations=8, t_max_seconds=7200, seed=2))
    front.set_ignitions([(n // 2, n // 2)], 0.0)
    front.run(np.full((n, n), 12.0), np.zeros((n, n)))  # spread toward bearing 0 (north)
    prob = front.fire_probability()
    rows = np.arange(n)[:, None] * np.ones((1, n))
    centroid_row = float((prob * rows).sum() / prob.sum())
    assert centroid_row > n // 2 + 1.0


def test_parallel_rng_is_reproducible_and_order_free() -> None:
    cfg = FireConfig(realizations=5, t_max_seconds=3600, seed=9, rng_mode="parallel")
    dem, fuel = _terrain(60, 60)
    runs = []
    for _ in range(2):
        front = FireFront(dem, fuel, cfg, dx=100.0)
        front.set_ignitions([(30, 30)], 0.0)
        runs.append(front.run(np.full((60, 60), 8.0), np.full((60, 60), 2.0)))
    assert np.array_equal(runs[0]["fire_probability"], runs[1]["fire_probability"])
    u = counter_uniform(42, 3, np.array([0, 1]), np.array([17, 17]), np.array([2, 2]))
    assert np.all((u >= 0.0) & (u < 1.0)) and u[0] != u[1]


def test_invalid_rng_mode_rejected() -> None:
    with pytest.raises(Exception):
        FireConfig(rng_mode="fast").validate()


def test_ignition_schedule_rows_latlon_and_times() -> None:
    config = load_config(REPO / "examples" / "wildfire_scenario.json")
    cells, origin = ignition_schedule(config)
    assert origin is not None and origin.isoformat().startswith("2026-07-20T12:00:00")
    assert (70, 95, 5400.0) in cells
    latlon = [c for c in cells if c[2] == 0.0]
    assert len(latlon) == 1
    row, col, _ = latlon[0]
    # 40.803N 14.402E lies ~2 km south-west of the grid centre (row/col 80).
    assert 55 <= row <= 65 and 55 <= col <= 65


def test_configured_ignitions_and_grid_dx_drive_the_run() -> None:
    raw = json.loads((REPO / "examples" / "wildfire_minimal.json").read_text())
    raw["grid"].update(dx=50.0, dy=50.0)
    raw["fire"]["ignitions"] = [{"row": 3, "col": 4, "time": "2026-06-05T14:00:00Z"}, {"row": 20, "col": 20, "time": "2026-06-05T14:10:00Z"}]
    config = from_mapping(raw)
    front = demo_firefront_from_config(config)
    assert front.cfg_dx == 50.0
    front.run(np.full((25, 25), 4.0), np.full((25, 25), np.pi / 2))
    assert np.all(front.arrived[:, 3, 4] == 0.0)
    assert np.all(front.arrived[:, 20, 20] == 600.0)


def test_firefront_netcdf_has_cf_time_and_coordinates(tmp_path: Path) -> None:
    netcdf4 = pytest.importorskip("netCDF4")
    pytest.importorskip("pyproj")
    from sprtz.workflow import run_workflow

    config = load_config(REPO / "examples" / "wildfire_scenario.json")
    small = from_mapping({**config.raw, "fire": {**config.raw["fire"], "realizations": 2, "t_max_seconds": 1800}})
    path = tmp_path / "cfg.json"
    path.write_text(json.dumps(small.raw))
    run_workflow(path, tmp_path / "out", backend="firefront", interchange="netcdf")
    with netcdf4.Dataset(tmp_path / "out" / "firefront.nc") as ds:
        assert ds["time"].units == "seconds since 2026-07-20 12:00:00 UTC"
        assert ds["x"][0] == -8000.0 and ds["y"][-1] == 8000.0
        assert abs(float(ds["lat"][80, 80]) - 40.821) < 1e-3
        assert abs(float(ds["lon"][80, 80]) - 14.426) < 1e-3
        # One (y, x) map per chunk for the snapshot series (both implementations).
        for name in ("fire_probability", "intensity"):
            assert ds[name].chunking() == [1, ds.dimensions["y"].size, ds.dimensions["x"].size]
            assert ds[name].filters()["zlib"] and ds[name].filters()["shuffle"]


def test_unreferenced_fire_time_is_cf_epoch_with_comment(tmp_path: Path) -> None:
    netcdf4 = pytest.importorskip("netCDF4")
    from sprtz.workflow import run_workflow

    raw = json.loads((REPO / "examples" / "wildfire_minimal.json").read_text())
    raw["fire"]["ignitions"] = [{"row": 12, "col": 12}]
    path = tmp_path / "cfg.json"
    path.write_text(json.dumps(raw))
    run_workflow(path, tmp_path / "out", backend="firefront", interchange="netcdf")
    with netcdf4.Dataset(tmp_path / "out" / "firefront.nc") as ds:
        assert ds["time"].units == "seconds since 1970-01-01 00:00:00 UTC"
        assert "simulation start" in ds["time"].comment


def test_demo_front_respects_realizations_override() -> None:
    config = load_config(REPO / "examples" / "wildfire_minimal.json")
    front = demo_firefront_from_config(replace(config), realizations=3)
    assert front.burning.shape[0] == 3


@pytest.mark.parametrize("rng_mode", ["numpy", "parallel"])
def test_lazy_intensity_matches_eager_evaluation(rng_mode: str) -> None:
    # The Byram intensity is evaluated only when read; forcing an evaluation
    # after every commit must give identical snapshots and final field.
    from sprtz.models.firefront import byram_intensity

    class Eager(FireFront):
        def _commit(self, ros_grid, moisture, limit):  # type: ignore[no-untyped-def]
            super()._commit(ros_grid, moisture, limit)
            self.eager_last = byram_intensity(self.fuel, ros_grid, moisture)
            assert np.array_equal(self._current_intensity, self.eager_last)

    cfg = FireConfig(realizations=4, t_max_seconds=2400, output_interval_seconds=600, seed=3, rng_mode=rng_mode)
    dem, fuel = _terrain(60, 70)
    lazy, eager = FireFront(dem, fuel, cfg, dx=50.0), Eager(dem, fuel, cfg, dx=50.0)
    wind = np.full((60, 70), 7.0, dtype=np.float32)
    direction = np.full((60, 70), 0.4, dtype=np.float32)
    results = []
    for front in (lazy, eager):
        front.set_ignitions([(30, 35)], 0.0)
        results.append(front.run(wind, direction))
    assert np.array_equal(results[0]["intensity"], eager.eager_last)
    assert np.array_equal(results[0]["intensity"], results[1]["intensity"])
    assert float(results[0]["intensity"].max()) > 0.0 or lazy.burning.sum() > 4
    for a, b in zip(results[0]["snapshots"], results[1]["snapshots"]):
        assert np.array_equal(a["intensity"], b["intensity"])

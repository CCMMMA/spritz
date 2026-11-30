"""Rank-0 ensemble reduction of SpritzFire MPI realization chunks."""

from __future__ import annotations

import numpy as np

from sprtz.config import load_config
from sprtz.models.firefront import demo_firefront_from_config
from sprtz.models.firefront_mpi import combine_snapshots, default_fire_wind, mean_arrival_time


def _snap(t: float, prob: float, intensity: float = 1.0) -> dict:
    return {"t": t, "fire_probability": np.full((2, 3), prob, dtype=np.float32), "intensity": np.full((2, 3), intensity, dtype=np.float32)}


def test_snapshots_are_realization_weighted_with_rank0_intensity():
    parts = [(3, [_snap(0.0, 0.0, 5.0), _snap(60.0, 1.0, 5.0)]), (1, [_snap(0.0, 0.0, 0.0), _snap(60.0, 0.0, 0.0)])]
    combined = combine_snapshots(parts, total=4)
    assert [s["t"] for s in combined] == [0.0, 60.0]
    np.testing.assert_array_equal(combined[1]["fire_probability"], np.full((2, 3), 0.75, dtype=np.float32))
    np.testing.assert_array_equal(combined[1]["intensity"], np.full((2, 3), 5.0, dtype=np.float32))
    assert combined[1]["fire_probability"].dtype == np.float32


def test_snapshot_time_mismatch_falls_back_to_rank0():
    parts = [(2, [_snap(0.0, 0.5)]), (2, [_snap(30.0, 1.0)])]
    combined = combine_snapshots(parts, total=4)
    assert len(combined) == 1 and float(combined[0]["fire_probability"][0, 0]) == 0.5


def test_empty_ranks_are_ignored():
    assert combine_snapshots([(0, [])], total=1) == []
    combined = combine_snapshots([(2, [_snap(0.0, 1.0)]), (0, [])], total=2)
    assert float(combined[0]["fire_probability"][0, 0]) == 1.0


def test_mean_arrival_time_matches_firefront_reduction():
    cfg = load_config("examples/wildfire_minimal.json")
    front = demo_firefront_from_config(cfg)
    ws, wd = default_fire_wind(cfg)
    front.run(ws, wd)
    np.testing.assert_array_equal(mean_arrival_time(front.arrived), front.mean_arrival_time())


def test_default_fire_wind_reads_run_section():
    cfg = load_config("examples/wildfire_minimal.json")
    ws, wd = default_fire_wind(cfg)
    assert len(ws) == cfg.grid.ny and len(ws[0]) == cfg.grid.nx
    assert ws[0][0] == float(cfg.run.get("default_fire_wind_speed", 4.0))
    assert wd[0][0] == float(cfg.run.get("default_fire_wind_dir_rad", 1.5707963267948966))

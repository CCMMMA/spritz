"""Opt-in parallel random streams of the particle backend (``run.particle_rng_mode``)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from sprtz.config import from_mapping, load_config
from sprtz.exceptions import DataFormatError
from sprtz.io.netcdf_cf import available as netcdf_available
from sprtz.models import particles

REPO = Path(__file__).resolve().parents[1]
METEO = {
    "u": [[3.0]],
    "v": [[0.5]],
    "temperature": [[293.15]],
    "mixing_height": [[1000.0]],
    "precipitation_rate": [[0.0]],
}


def _config(**run: object):
    base = load_config(REPO / "examples" / "minimal.json")
    return from_mapping({**base.raw, "run": {**base.raw["run"], "backend": "particles", "particles": 700, **run}})


def _concentrations(rows: list[dict]) -> np.ndarray:
    return np.asarray([float(r["concentration"]) for r in rows])


def test_block_streams_partition_particles_with_spawned_seeds() -> None:
    streams = particles.particle_block_streams(123, 10, 4)
    assert [(lo, hi) for lo, hi, _ in streams] == [(0, 4), (4, 8), (8, 10)]
    expected = np.random.default_rng(np.random.SeedSequence(123, spawn_key=(2,))).random(3)
    assert np.array_equal(streams[2][2].random(3), expected)
    with pytest.raises(DataFormatError):
        particles.particle_block_streams(1, 10, 0)


def test_parallel_rng_is_deterministic_and_differs_from_numpy_stream() -> None:
    a = particles.simulate_particles(_config(particle_rng_mode="parallel", particle_rng_block_size=64), METEO, seed=7)
    b = particles.simulate_particles(_config(particle_rng_mode="parallel", particle_rng_block_size=64), METEO, seed=7)
    numpy_rows = particles.simulate_particles(_config(), METEO, seed=7)
    assert np.array_equal(_concentrations(a), _concentrations(b))
    assert not np.array_equal(_concentrations(a), _concentrations(numpy_rows))
    assert np.all(np.isfinite(_concentrations(a))) and np.all(_concentrations(a) >= 0.0)


def test_parallel_rng_single_block_conserves_total_signal_scale() -> None:
    # One block holding every particle and many small blocks are different
    # streams of the same model: receptor sums stay of the same order.
    one = _concentrations(particles.simulate_particles(_config(particle_rng_mode="parallel", particle_rng_block_size=10**6), METEO, seed=3))
    many = _concentrations(particles.simulate_particles(_config(particle_rng_mode="parallel", particle_rng_block_size=16), METEO, seed=3))
    assert one.sum() > 0.0 and many.sum() > 0.0
    assert 0.2 < many.sum() / one.sum() < 5.0


@pytest.mark.parametrize("run", [{"particle_rng_mode": "serial"}, {"particle_rng_mode": "parallel", "particle_rng_block_size": 0}])
def test_invalid_particle_rng_settings_are_rejected(run: dict) -> None:
    with pytest.raises(DataFormatError):
        particles.simulate_particles(_config(**run), METEO, seed=1)


@pytest.mark.skipif(not netcdf_available(), reason="netCDF4 not installed")
def test_parallel_rng_is_recorded_in_netcdf_metadata(tmp_path: Path) -> None:
    from netCDF4 import Dataset  # type: ignore

    from sprtz.workflow import run_workflow

    out = tmp_path / "out"
    run_workflow(REPO / "examples" / "particles_parallel_rng.json", out, backend="particles", interchange="netcdf")
    with Dataset(out / "concentration.nc") as ds:
        assert ds.getncattr("particle_rng_mode") == "parallel"
        assert ds.getncattr("particle_rng_block_size") == "256"
    numpy_out = tmp_path / "numpy"
    run_workflow(REPO / "examples" / "minimal.json", numpy_out, backend="particles", interchange="netcdf")
    with Dataset(numpy_out / "concentration.nc") as ds:
        assert "particle_rng_mode" not in ds.ncattrs()

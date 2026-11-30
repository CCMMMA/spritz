"""MPI runs must write the same dense gridded concentration product as serial runs.

Two MPI ranks are emulated in-process: rank 1 runs first and records what it
sends through ``gather``/``allgather``; rank 0 then receives those values, so
the rank-0 NetCDF file can be compared with a serial run.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from sprtz.config import from_mapping, load_config
from sprtz.io.netcdf_cf import available as netcdf_available
from sprtz.models import particles, spritz, spritzmet
from sprtz.parallel.mpi import partition_indices

pytestmark = pytest.mark.skipif(not netcdf_available(), reason="netCDF4 not installed")


class EmulatedRank:
    """Minimal two-rank stand-in for ``MPIContext`` sharing a message store."""

    size = 2
    enabled = True

    def __init__(self, rank: int, store: dict[tuple[str, int], Any]) -> None:
        self.rank = rank
        self.is_root = rank == 0
        self._store = store
        self._calls = {"gather": 0, "allgather": 0}

    def partition(self, n_items: int) -> range:
        return partition_indices(n_items, self.size, self.rank)

    def _exchange(self, kind: str, value: Any) -> list[Any]:
        key = (kind, self._calls[kind])
        self._calls[kind] += 1
        if self.rank == 1:
            self._store[key] = value
            return [value]
        return [value, self._store[key]]

    def allgather(self, value: Any) -> list[Any]:
        return self._exchange("allgather", value)

    def gather(self, value: Any, root: int = 0) -> list[Any] | None:
        gathered = self._exchange("gather", value)
        return gathered if self.is_root else None

    def barrier(self) -> None:
        return None


def _grid_config():
    base = load_config("examples/minimal.json")
    second = dict(base.raw["sources"][0])
    second["id"] = "S2"
    second["x"] = float(second["x"]) + 400.0
    return from_mapping(
        {
            **base.raw,
            "sources": [base.raw["sources"][0], second],
            "receptors": [],
            "run": {
                **base.raw["run"],
                "output_interval_s": 60.0,
                "output_duration_s": 120.0,
                "concentration_output": "grid",
                "field_z_levels": [1.5, 10.0],
                "particles": 200,
                "particle_duration_s": 60.0,
            },
        }
    )


def _fields(path) -> dict[str, np.ndarray]:
    from netCDF4 import Dataset

    with Dataset(path) as ds:
        return {name: np.ma.filled(ds.variables[name][...], np.nan) for name in ds.variables if name.startswith("concentration")}


def _run_emulated(monkeypatch, module, runner) -> None:
    store: dict[tuple[str, int], Any] = {}
    for rank in (1, 0):
        ctx = EmulatedRank(rank, store)
        monkeypatch.setattr(module, "get_mpi_context", lambda parallel, ctx=ctx: ctx)
        runner(rank)
    monkeypatch.undo()


def test_particles_mpi_dense_output_matches_serial(tmp_path, monkeypatch):
    cfg = _grid_config()
    meteo_path = tmp_path / "meteo.nc"
    spritzmet.run(cfg, meteo_path, "netcdf")
    particles.run(cfg, meteo_path, tmp_path / "serial.nc", "netcdf", seed=7)

    def runner(rank: int) -> None:
        particles.run(cfg, meteo_path, tmp_path / ("mpi.nc" if rank == 0 else "worker.nc"), "netcdf", seed=7, parallel="mpi")

    _run_emulated(monkeypatch, particles, runner)
    assert not (tmp_path / "worker.nc").exists(), "a worker rank wrote a shared product"
    serial, mpi = _fields(tmp_path / "serial.nc"), _fields(tmp_path / "mpi.nc")
    assert serial.keys() == mpi.keys() and serial
    for name in serial:
        np.testing.assert_allclose(mpi[name], serial[name], rtol=1e-12, atol=0.0, equal_nan=True)


def test_gaussian_mpi_dense_output_matches_serial(tmp_path, monkeypatch):
    cfg = _grid_config()
    meteo_path = tmp_path / "meteo.nc"
    spritzmet.run(cfg, meteo_path, "netcdf")
    spritz.run(cfg, meteo_path, tmp_path / "serial.nc", "netcdf")

    def runner(rank: int) -> None:
        spritz.run(cfg, meteo_path, tmp_path / ("mpi.nc" if rank == 0 else "worker.nc"), "netcdf", parallel="mpi")

    _run_emulated(monkeypatch, spritz, runner)
    assert not (tmp_path / "worker.nc").exists(), "a worker rank wrote a shared product"
    serial, mpi = _fields(tmp_path / "serial.nc"), _fields(tmp_path / "mpi.nc")
    assert serial.keys() == mpi.keys() and serial
    for name in serial:
        np.testing.assert_allclose(mpi[name], serial[name], rtol=1e-12, atol=0.0, equal_nan=True)

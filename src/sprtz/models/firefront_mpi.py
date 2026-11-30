"""SpritzFire MPI realization splitting.

Realizations are split into ceil-sized chunks across ranks; rank ``r`` draws
its chunk from an independent stream seeded with ``fire.seed + r``.  The
ensemble is therefore statistically, not bitwise, equivalent to a serial run
(the serial NumPy mode draws all realizations from one sequential stream).
Everything that does not depend on the random stream follows the serial path:
the configured default wind, the deterministic fireline intensity, snapshot
times, and the NetCDF/JSON/CSV/GeoJSON products written by rank 0 only.
"""

from __future__ import annotations

import logging
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from sprtz.config import load_config
from sprtz.models.firefront import demo_firefront_from_config
from sprtz.models.firefront_io import write_csv, write_geojson, write_netcdf

LOGGER = logging.getLogger(__name__)

# Defaults shared with the serial workflow (``run_firefront_serial``).
DEFAULT_FIRE_WIND_SPEED_M_S = 4.0
DEFAULT_FIRE_WIND_DIR_RAD = 1.5707963267948966


def default_fire_wind(config: Any) -> tuple[list[list[float]], list[list[float]]]:
    """Uniform wind grids from ``run.default_fire_wind_speed`` / ``run.default_fire_wind_dir_rad``."""
    speed = float(config.run.get("default_fire_wind_speed", DEFAULT_FIRE_WIND_SPEED_M_S))
    direction = float(config.run.get("default_fire_wind_dir_rad", DEFAULT_FIRE_WIND_DIR_RAD))
    ws = [[speed] * config.grid.nx for _ in range(config.grid.ny)]
    wd = [[direction] * config.grid.nx for _ in range(config.grid.ny)]
    return ws, wd


def mean_arrival_time(arrived: np.ndarray) -> np.ndarray:
    """Ensemble mean arrival time over finite arrivals (``FireFront.mean_arrival_time``)."""
    arr = arrived.astype(np.float32).copy()
    arr[~np.isfinite(arr)] = np.nan
    valid = np.isfinite(arr)
    count = valid.sum(axis=0)
    total = np.nansum(arr, axis=0)
    ny, nx = arr.shape[1:]
    out = np.divide(total, count, out=np.full((ny, nx), np.nan, dtype=np.float32), where=count > 0)
    return out.astype(np.float32)


def combine_snapshots(parts: list[tuple[int, list[dict[str, Any]]]], total: int) -> list[dict[str, Any]]:
    """Realization-weighted ensemble snapshots from per-rank snapshot lists.

    Snapshot times come from the deterministic time stepping and are identical
    on every rank; the fire probability of each snapshot is the
    realization-weighted mean of the rank probabilities, and the intensity is
    taken from rank 0 (it does not depend on the random stream).
    """
    parts = [(n, snaps) for n, snaps in parts if n > 0]
    if not parts:
        return []
    reference = parts[0][1]
    times = [float(s["t"]) for s in reference]
    for _, snaps in parts[1:]:
        if [float(s["t"]) for s in snaps] != times:
            LOGGER.warning("SpritzFire MPI: snapshot times differ between ranks; using rank 0 snapshots only")
            return list(reference)
    combined = []
    for index, snapshot in enumerate(reference):
        weighted = np.zeros(np.asarray(snapshot["fire_probability"]).shape, dtype=np.float64)
        for n, snaps in parts:
            weighted += float(n) * np.asarray(snaps[index]["fire_probability"], dtype=np.float64)
        combined.append(
            {
                "t": float(snapshot["t"]),
                "fire_probability": (weighted / float(total)).astype(np.float32),
                "intensity": np.asarray(snapshot["intensity"], dtype=np.float32).copy(),
            }
        )
    return combined


def run_mpi(config_path: str, output_dir: str, config_override=None, interchange: str = "netcdf") -> dict[str, str]:
    try:
        from mpi4py import MPI
    except Exception as exc:
        raise ImportError("SpritzFire MPI requires mpi4py; install with `pip install sprtz[mpi]`.") from exc
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()
    config = config_override if rank == 0 and config_override is not None else (load_config(config_path) if rank == 0 else None)
    config = comm.bcast(config, root=0)
    # Step 1: ceil-chunk realization split with an independent seed per rank.
    total = int(config.fire.realizations if config.fire else 100)
    chunk = int(np.ceil(total / size))
    start = rank * chunk
    end = min(total, start + chunk)
    local_n = max(0, end - start)
    fire_cfg = replace(config.fire, realizations=max(local_n, 1), seed=int(config.fire.seed) + rank) if config.fire else None
    local_config = replace(config, fire=fire_cfg)
    LOGGER.info("SpritzFire MPI: rank %d realizations [%d, %d) seed=%s", rank, start, end, getattr(fire_cfg, "seed", None))
    front = demo_firefront_from_config(local_config)
    # Step 2: the same configured wind as the serial workflow.
    ws, wd = default_fire_wind(config)
    if local_n:
        result = front.run(ws, wd)
        snapshots = [
            {"t": s["t"], "fire_probability": s["fire_probability"], "intensity": s["intensity"] if rank == 0 else None}
            for s in result["snapshots"]
        ]
        payload = (local_n, front.burning[:local_n].copy(), front.arrived[:local_n].copy(), result["intensity"] if rank == 0 else None, snapshots)
    else:
        payload = (0, None, None, None, [])
    gathered = comm.gather(payload, root=0)
    out = Path(output_dir)
    fire_path = out / ("firefront.nc" if interchange == "netcdf" else "firefront.json")
    paths = {"firefront": str(fire_path), "fire_perimeter": str(out / "fire_perimeter.geojson"), "backend": "firefront", "parallel": "mpi"}
    if rank != 0:
        return paths
    # Step 3: ensemble statistics on rank 0 over all realizations in rank order.
    burn = np.concatenate([item[1] for item in gathered if item[0] > 0], axis=0)
    arr = np.concatenate([item[2] for item in gathered if item[0] > 0], axis=0)
    result = {
        "component": "firefront",
        "fire_probability": burn.mean(axis=0).astype(np.float32),
        "arrival_time": mean_arrival_time(arr),
        "intensity": np.asarray(gathered[0][3], dtype=np.float32),
        "snapshots": combine_snapshots([(item[0], item[4]) for item in gathered], total),
    }
    out.mkdir(parents=True, exist_ok=True)
    if interchange == "netcdf":
        write_netcdf(fire_path, result, {"dx": config.grid.dx, "dy": config.grid.dy}, config.fire, "simulation start")
    else:
        from sprtz.io.jsonio import write_json
        from sprtz.workflow import _jsonable

        write_json(fire_path, _jsonable(result))
    write_csv(out / "firefront.csv", result)
    write_geojson(out / "fire_perimeter.geojson", result)
    return paths

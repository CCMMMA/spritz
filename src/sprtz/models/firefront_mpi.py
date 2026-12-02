"""SpritzFire MPI realization splitting.

``fire.rng_mode = "numpy"`` (default): realizations are split into ceil-sized
chunks across ranks; rank ``r`` draws its chunk from an independent stream
seeded with ``fire.seed + r``.  The ensemble is therefore statistically, not
bitwise, equivalent to a serial run (the serial NumPy mode draws all
realizations from one sequential stream).

``fire.rng_mode = "parallel"``: every draw is keyed by the global realization
index (counter-based CA draws, per-realization spotting streams), so the
realizations are split into balanced contiguous blocks with the configured
seed, and the only coupling between realizations, the per-step maximum rate
of spread that defines the fireline intensity (snapshots, result, spotting),
is max-reduced over ranks at every step.  Snapshot probabilities are combined
from integer burning counts.  The products are then bit-identical to a serial
run for any number of ranks.

Everything that does not depend on the random stream follows the serial path:
the configured default wind, snapshot times, and the NetCDF/JSON/CSV/GeoJSON
products written by rank 0 only.
"""

from __future__ import annotations

import logging
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from sprtz.config import load_config
from sprtz.models.firefront import demo_firefront_from_config, fire_grid_info, fire_time_origin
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


def realization_range(total: int, size: int, rank: int, balanced: bool) -> tuple[int, int]:
    """Global realizations ``[start, end)`` of ``rank``: balanced blocks or ceil-sized chunks."""
    if balanced:
        base, rem = divmod(total, size)
        start = rank * base + min(rank, rem)
        return start, start + base + (1 if rank < rem else 0)
    chunk = int(np.ceil(total / size))
    start = rank * chunk
    return start, min(total, start + chunk)


def combine_counts(parts: list[tuple[int, list[dict[str, Any]]]], total: int) -> list[dict[str, Any]]:
    """Ensemble snapshots from per-rank burning counts: ``float32(sum(counts) / total)``.

    This is the serial ``fire_probability`` (integer count over all
    realizations divided by their number), so the combination is exact.
    Snapshot times and the (max-reduced) intensity are identical on every rank.
    """
    if not parts:
        return []
    base = parts[0][1]
    out = []
    for index, snapshot in enumerate(base):
        counts = np.zeros(np.asarray(snapshot["fire_probability"]).shape, dtype=np.float64)
        for _, snaps in parts:
            counts += np.asarray(snaps[index]["fire_probability"], dtype=np.float64)
        out.append({"t": float(snapshot["t"]), "fire_probability": (counts / float(total)).astype(np.float32),
                    "intensity": np.asarray(snapshot["intensity"], dtype=np.float32).copy()})
    return out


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
    total = int(config.fire.realizations if config.fire else 100)
    exact = bool(config.fire) and str(getattr(config.fire, "rng_mode", "numpy")) == "parallel"
    start, end = realization_range(total, size, rank, exact)
    local_n = max(0, end - start)
    if exact:
        # Step 1 (parallel RNG): balanced blocks of global realizations with
        # the configured seed; draws are keyed by the global index.
        fire_cfg = replace(config.fire, realizations=max(local_n, 1))
    else:
        # Step 1 (NumPy RNG): ceil-chunk split with an independent seed per rank.
        fire_cfg = replace(config.fire, realizations=max(local_n, 1), seed=int(config.fire.seed) + rank) if config.fire else None
    local_config = replace(config, fire=fire_cfg)
    LOGGER.info("SpritzFire MPI: rank %d realizations [%d, %d) seed=%s%s", rank, start, end, getattr(fire_cfg, "seed", None),
                " (global realization streams)" if exact else "")
    front = demo_firefront_from_config(local_config)
    if exact:
        front.set_realization_offset(start)

        def _max_reduce(ros_grid: np.ndarray) -> np.ndarray:
            out = np.empty_like(ros_grid)
            comm.Allreduce(np.ascontiguousarray(ros_grid), out, op=MPI.MAX)
            return out

        front.ros_reducer = _max_reduce
    # Step 2: the same configured wind as the serial workflow.
    ws, wd = default_fire_wind(config)
    # Step 3: each rank ships only the bounding box of its burning cells.
    # Burning is monotone, so the final box covers every snapshot; outside it
    # burning and snapshot probabilities are zero and arrivals are infinite.
    if exact and not local_n:
        # More ranks than realizations: take part in every ROS reduction.
        zeros = np.zeros((front.ny, front.nx), dtype=np.float32)
        for _ in range(front.ros_reduction_count()):
            _max_reduce(zeros)
    if local_n:
        result = front.run(ws, wd)
        window = front._active_window(0)
        r0, r1, c0, c1 = window if window is not None else (0, 0, 0, 0)
        snapshots = [
            {
                "t": s["t"],
                # Parallel RNG: integer burning counts (exact), else probabilities.
                "fire_probability": (np.rint(np.asarray(s["fire_probability"], dtype=np.float64)[r0:r1, c0:c1] * local_n)
                                     if exact else np.asarray(s["fire_probability"])[r0:r1, c0:c1].copy()),
                "intensity": s["intensity"] if rank == 0 else None,
            }
            for s in result["snapshots"]
        ]
        payload = (
            local_n,
            (r0, r1, c0, c1),
            front.burning[:local_n, r0:r1, c0:c1].copy(),
            front.arrived[:local_n, r0:r1, c0:c1].copy(),
            result["intensity"] if rank == 0 else None,
            snapshots,
        )
    else:
        payload = (0, None, None, None, None, [])
    gathered = comm.gather(payload, root=0)
    out = Path(output_dir)
    fire_path = out / ("firefront.nc" if interchange == "netcdf" else "firefront.json")
    paths = {"firefront": str(fire_path), "fire_perimeter": str(out / "fire_perimeter.geojson"), "backend": "firefront", "parallel": "mpi"}
    if rank != 0:
        return paths
    # Step 4: ensemble statistics on rank 0 over all realizations in rank
    # order, evaluated on the union of the rank windows (per-cell reductions,
    # so the values equal those of the full-grid arrays).
    ny, nx = config.grid.ny, config.grid.nx
    parts = [item for item in gathered if item[0] > 0]
    boxes = [item[1] for item in parts if item[1][1] > item[1][0] and item[1][3] > item[1][2]]
    fire_probability = np.zeros((ny, nx), dtype=np.float32)
    arrival_time = np.full((ny, nx), np.nan, dtype=np.float32)
    snapshot_parts = []
    if boxes:
        u0, u1 = min(b[0] for b in boxes), max(b[1] for b in boxes)
        v0, v1 = min(b[2] for b in boxes), max(b[3] for b in boxes)
        burn = np.zeros((total, u1 - u0, v1 - v0), dtype=bool)
        arr = np.full((total, u1 - u0, v1 - v0), np.inf, dtype=np.float32)
        offset = 0
        for n, (r0, r1, c0, c1), b, a, _, snaps in parts:
            sl = (slice(offset, offset + n), slice(r0 - u0, r1 - u0), slice(c0 - v0, c1 - v0))
            burn[sl] = b
            arr[sl] = a
            local = []
            for snap in snaps:
                prob = np.zeros((u1 - u0, v1 - v0), dtype=np.float64 if exact else np.float32)
                prob[sl[1], sl[2]] = snap["fire_probability"]
                local.append({"t": snap["t"], "fire_probability": prob, "intensity": snap["intensity"]})
            snapshot_parts.append((n, local))
            offset += n
        fire_probability[u0:u1, v0:v1] = burn.mean(axis=0).astype(np.float32)
        arrival_time[u0:u1, v0:v1] = mean_arrival_time(arr)
        snapshots = combine_counts(snapshot_parts, total) if exact else combine_snapshots(snapshot_parts, total)
        for snap in snapshots:
            full = np.zeros((ny, nx), dtype=np.float32)
            full[u0:u1, v0:v1] = snap["fire_probability"]
            snap["fire_probability"] = full
    else:
        snapshots = combine_snapshots([(n, [{**s, "fire_probability": np.zeros((ny, nx), np.float32)} for s in snaps]) for n, _, _, _, _, snaps in parts], total)
    result = {
        "component": "firefront",
        "fire_probability": fire_probability,
        "arrival_time": arrival_time,
        "intensity": np.asarray(gathered[0][4], dtype=np.float32),
        "snapshots": snapshots,
    }
    out.mkdir(parents=True, exist_ok=True)
    if interchange == "netcdf":
        write_netcdf(fire_path, result, fire_grid_info(config), config.fire, fire_time_origin(config))
    else:
        from sprtz.io.jsonio import write_json
        from sprtz.workflow import _jsonable

        write_json(fire_path, _jsonable(result))
    write_csv(out / "firefront.csv", result)
    write_geojson(out / "fire_perimeter.geojson", result)
    return paths

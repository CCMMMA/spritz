from __future__ import annotations

import csv
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

from sprtz.io.jsonio import write_json

# Largest (y, x) float32 map stored as one NetCDF-4 chunk (as SpritzMet).
MAX_MAP_CHUNK_BYTES = 256 * 1024 * 1024


def _snap_arrays(result: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    snaps = result.get("snapshots") or [{"t": 0.0, "fire_probability": result["fire_probability"], "intensity": result["intensity"]}]
    prob = np.stack([np.asarray(s["fire_probability"], dtype=np.float32) for s in snaps])
    intensity = np.stack([np.asarray(s["intensity"], dtype=np.float32) for s in snaps])
    times = np.asarray([float(s["t"]) for s in snaps], dtype=np.float64)
    return times, prob, intensity


def write_netcdf(path: str | Path, result: dict[str, Any], grid_info: dict[str, Any], config: Any, t_start: str | None) -> None:
    """Write the SpritzFire NetCDF-CF product.

    ``t_start`` is the ISO-8601 UTC run start (earliest ignition time).  When
    it is unknown the time axis is CF seconds since the 1970 epoch with a
    comment stating that values are seconds since the simulation start.
    Rank 0 writes to a temporary file which is renamed atomically.
    """
    from sprtz.io.netcdf_cf import cf_time_units

    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    try:
        from netCDF4 import Dataset
    except Exception:
        payload = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in result.items() if k != "snapshots"}
        payload["format"] = "cf-json-fallback"
        write_json(p, payload)
        return
    times, prob, intensity = _snap_arrays(result)
    ny, nx = prob.shape[-2:]
    units = cf_time_units(t_start) if t_start else None
    tmp = p.with_name(p.name + ".tmp")
    with Dataset(tmp, "w") as ds:
        ds.createDimension("time", len(times))
        ds.createDimension("y", ny)
        ds.createDimension("x", nx)
        ds.Conventions = "CF-1.8"
        ds.title = "SpritzFire stochastic wildfire spread"
        ds.institution = "CCMMMA"
        ds.source = "Sprtz firefront module"
        ds.references = "Trucchia et al. (2020) doi:10.3390/fire3030026"
        ds.realizations = int(config.realizations)
        ds.ros_model = str(config.ros_model)
        ds.seed = int(config.seed)
        rng_mode = str(getattr(config, "rng_mode", "numpy"))
        if rng_mode != "numpy":
            # The opt-in counter-based stream changes results; record it.
            ds.rng_mode = rng_mode
        ds.history = f"{datetime.now(timezone.utc).isoformat()}: sprtzfire run"
        tvar = ds.createVariable("time", "f8", ("time",))
        tvar.standard_name = "time"
        tvar.axis = "T"
        tvar.calendar = "proleptic_gregorian"
        if units is not None:
            tvar.units = units
        else:
            tvar.units = "seconds since 1970-01-01 00:00:00 UTC"
            tvar.comment = "No absolute UTC datetime was available; value is seconds since simulation start."
        tvar[:] = times
        x = ds.createVariable("x", "f4", ("x",))
        y = ds.createVariable("y", "f4", ("y",))
        x.standard_name = "projection_x_coordinate"
        y.standard_name = "projection_y_coordinate"
        x.units = y.units = "m"
        dx = float(grid_info.get("dx", 1.0))
        dy = float(grid_info.get("dy", dx))
        x.axis = "X"
        y.axis = "Y"
        x0 = float(grid_info.get("x0", 0.0))
        y0 = float(grid_info.get("y0", 0.0))
        x[:] = (x0 + np.arange(nx, dtype=np.float64) * dx).astype(np.float32)
        y[:] = (y0 + np.arange(ny, dtype=np.float64) * dy).astype(np.float32)
        lat_data = np.asarray(grid_info.get("lat", np.full((ny, nx), np.nan)), dtype=np.float32)
        lon_data = np.asarray(grid_info.get("lon", np.full((ny, nx), np.nan)), dtype=np.float32)
        for name, data, units, standard_name in [("lat", lat_data, "degrees_north", "latitude"), ("lon", lon_data, "degrees_east", "longitude")]:
            var = ds.createVariable(name, "f4", ("y", "x"), zlib=True)
            var.units = units
            var.standard_name = standard_name
            var[:, :] = data
        # One (y, x) map per chunk (as SpritzMet map_chunks): every snapshot
        # compresses independently, which lets sprtzpp encode them in parallel.
        map_chunks = (1, ny, nx) if ny * nx * 4 <= MAX_MAP_CHUNK_BYTES else None
        fp = ds.createVariable("fire_probability", "f4", ("time", "y", "x"), zlib=True, chunksizes=map_chunks)
        fp.units = "1"
        fp.long_name = "probability of fire arrival (ensemble fraction)"
        fp[:, :, :] = prob
        arr = ds.createVariable("arrival_time", "f4", ("y", "x"), zlib=True)
        arr.units = "s"
        arr.long_name = "ensemble mean fire arrival time"
        arr[:, :] = np.asarray(result["arrival_time"], dtype=np.float32)
        iv = ds.createVariable("intensity", "f4", ("time", "y", "x"), zlib=True, chunksizes=map_chunks)
        iv.units = "kW m-1"
        iv.long_name = "Byram fireline intensity"
        iv[:, :, :] = intensity
    tmp.replace(p)


def write_csv(path: str | Path, result: dict[str, Any]) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    prob = np.asarray(result["fire_probability"], dtype=float)
    arr = np.asarray(result["arrival_time"], dtype=float)
    with p.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["row", "col", "fire_probability", "arrival_time"])
        writer.writeheader()
        for r in range(prob.shape[0]):
            for c in range(prob.shape[1]):
                writer.writerow({"row": r, "col": c, "fire_probability": prob[r, c], "arrival_time": arr[r, c]})


def geojson_perimeters(snapshots: list[dict[str, Any]], threshold: float = 0.5) -> dict[str, Any]:
    features: list[dict[str, Any]] = []
    for snap in snapshots:
        prob = np.asarray(snap["fire_probability"], dtype=float)
        rows, cols = np.where(prob >= threshold)
        if rows.size == 0:
            continue
        r0, r1 = int(rows.min()), int(rows.max() + 1)
        c0, c1 = int(cols.min()), int(cols.max() + 1)
        poly = [[[c0, r0], [c1, r0], [c1, r1], [c0, r1], [c0, r0]]]
        features.append({"type": "Feature", "properties": {"t": float(snap["t"]), "threshold": threshold}, "geometry": {"type": "Polygon", "coordinates": poly}})
    return {"type": "FeatureCollection", "features": features}


def write_geojson(path: str | Path, result: dict[str, Any], threshold: float = 0.5) -> None:
    write_json(path, geojson_perimeters(list(result.get("snapshots", [])), threshold=threshold))

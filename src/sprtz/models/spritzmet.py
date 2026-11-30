from __future__ import annotations

from collections import OrderedDict
import csv
import hashlib
import os
from dataclasses import asdict, dataclass
import logging
from pathlib import Path
import struct
import tempfile
from typing import Any, Callable

import numpy as np
from pyproj import CRS, Transformer

from sprtz.config import SuiteConfig
from sprtz.core.grid import Grid
from sprtz.core.physics import wind_components
from sprtz.io.jsonio import write_json
from sprtz.io.legacy_outputs import infer_format
from sprtz.io.netcdf_cf import (
    annotate_latitude,
    annotate_local_x,
    annotate_local_y,
    annotate_longitude,
    available as netcdf_available,
    cf_time_units,
    iso_utc,
    parse_utc_datetime,
    set_spatiotemporal_coordinates,
    write_cf_meteorology,
    write_cf_time_coordinate,
)
from sprtz.models.spritzwrf import WRFWindField
from sprtz.models.spritzmet_physics import apply_wind_operators
from sprtz.parallel import get_gpu_context, get_mpi_context


LOGGER = logging.getLogger(__name__)
DIAGNOSTIC_WIND_10M_REFERENCE_M = 10.0
DIAGNOSTIC_WIND_10M_LEVEL_TOLERANCE_M = 1.0e-6
WATER_LAND_COVER_CLASSES = frozenset({80, 200, 511, 512, 521, 522, 523})

LAND_COVER_ROUGHNESS_M = {
    10: 0.30,
    20: 0.10,
    30: 0.05,
    40: 0.08,
    50: 1.00,
    60: 0.03,
    70: 0.02,
    80: 0.0002,
    90: 0.20,
    100: 0.02,
    111: 1.20,
    112: 0.80,
    121: 0.60,
    122: 0.50,
    123: 0.40,
    124: 0.50,
    131: 0.03,
    132: 0.03,
    133: 0.05,
    141: 0.15,
    142: 0.15,
    211: 0.08,
    212: 0.08,
    213: 0.08,
    221: 0.25,
    222: 0.25,
    223: 0.25,
    231: 0.05,
    241: 0.15,
    242: 0.15,
    243: 0.15,
    244: 0.20,
    311: 1.20,
    312: 1.00,
    313: 1.10,
    321: 0.05,
    322: 0.20,
    323: 0.10,
    324: 0.30,
    331: 0.03,
    332: 0.02,
    333: 0.02,
    334: 0.02,
    335: 0.02,
    411: 0.20,
    412: 0.15,
    421: 0.10,
    422: 0.10,
    423: 0.10,
    511: 0.0002,
    512: 0.0002,
    521: 0.0002,
    522: 0.0002,
    523: 0.0002,
}

DEFAULT_ROUGHNESS_M = 0.10
REFERENCE_ROUGHNESS_M = 0.10
MIN_ROUGHNESS_M = 1.0e-4
ROUGHNESS_WIND_EXPONENT = 0.08
ELEVATION_WIND_SCALE_M = 10000.0
UPSLOPE_WIND_FACTOR = 0.35
OROGRAPHIC_PRECIP_SCALE_M = 3000.0
OROGRAPHIC_UPSLOPE_FACTOR = 0.25
LAND_PRECIP_FACTOR = 0.03
TEMPERATURE_LAPSE_RATE_C_PER_M = 0.0065
WIND_PROFILE_MIN_AGL_M = 0.5
WIND_PROFILE_REFERENCE_AGL_M = 10.0
WIND_PROFILE_MAX_FACTOR = 3.0
WIND_PROFILE_MIN_FACTOR = 0.15
WIND_PROFILE_MODEL_BLEND = 0.35
AI_DETAIL_GAIN = 0.18
AI_TERRAIN_GAIN = 0.06
AI_MAX_RELATIVE_ADJUSTMENT = 0.20
DIFFUSION_STEPS = 18
DIFFUSION_RATE = 0.12
DIFFUSION_TERRAIN_EDGE_SCALE = 0.35
DIFFUSION_DETAIL_REINJECTION = 0.08
DownscalingModel = Callable[[dict[str, np.ndarray]], dict[str, np.ndarray]]
CALMET_DAT_SCHEMA_VERSION = 1
CALMET_DAT_MISSING_VALUE = -9999.0


def _csv_value(row: dict[str, str], *names: str) -> str | None:
    lowered = {key.strip().lower(): value for key, value in row.items() if key is not None}
    for name in names:
        value = lowered.get(name.lower())
        if value is not None and str(value).strip() != "":
            return str(value).strip()
    return None


def _csv_float(row: dict[str, str], *names: str) -> float | None:
    value = _csv_value(row, *names)
    return float(value) if value is not None else None


def read_station_measurements_csv(
    path: str | Path,
    *,
    center_lat: float | None = None,
    center_lon: float | None = None,
) -> list[dict[str, float | str]]:
    """Read weather-station residual observations for SpritzMet downscaling.

    The CSV must provide either local SpritzMet coordinates `x,y` in meters or
    geographic coordinates `latitude,longitude`/`lat,lon`. Geographic rows are
    projected with the same local azimuthal-equidistant CRS used by SpritzMet,
    so `center_lat` and `center_lon` are required for that form. Recognized
    observation columns are `wind_speed`, `wind_dir`, and
    `precipitation_rate`; at least one observation must be present per row.
    """
    station_path = Path(path)
    stations: list[dict[str, float | str]] = []
    transformer: Transformer | None = None
    with station_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"station measurement CSV {station_path} must include a header row")
        for row_number, row in enumerate(reader, start=2):
            x = _csv_float(row, "x", "x_m", "local_x", "local_x_m")
            y = _csv_float(row, "y", "y_m", "local_y", "local_y_m")
            if x is None or y is None:
                lat = _csv_float(row, "latitude", "lat")
                lon = _csv_float(row, "longitude", "lon", "lng")
                if lat is None or lon is None:
                    raise ValueError(
                        f"station measurement row {row_number} must provide x/y or latitude/longitude"
                    )
                if center_lat is None or center_lon is None:
                    raise ValueError("center_lat and center_lon are required for station latitude/longitude CSV rows")
                if transformer is None:
                    transformer = Transformer.from_crs(
                        CRS.from_epsg(4326), local_crs(center_lat, center_lon), always_xy=True
                    )
                x_value, y_value = transformer.transform(lon, lat)
                x = float(x_value)
                y = float(y_value)
            station: dict[str, float | str] = {"x": float(x), "y": float(y)}
            station_id = _csv_value(row, "id", "station_id", "name")
            if station_id is not None:
                station["id"] = station_id
            for target, aliases in {
                "wind_speed": ("wind_speed", "wind_speed_m_s", "speed", "speed_m_s"),
                "wind_dir": ("wind_dir", "wind_direction", "wind_from_direction", "direction_deg"),
                "precipitation_rate": ("precipitation_rate", "precip_rate", "rain_rate", "rain_mm_h"),
            }.items():
                value = _csv_float(row, *aliases)
                if value is not None:
                    station[target] = value
            if not any(key in station for key in ("wind_speed", "wind_dir", "precipitation_rate")):
                raise ValueError(
                    f"station measurement row {row_number} must include wind_speed/wind_dir or precipitation_rate"
                )
            if ("wind_speed" in station) != ("wind_dir" in station):
                raise ValueError(f"station measurement row {row_number} must provide wind_speed and wind_dir together")
            stations.append(station)
    if not stations:
        raise ValueError(f"station measurement CSV {station_path} does not contain any data rows")
    return stations


def rh_t_to_fmc(rh_pct: np.ndarray, temp_k: np.ndarray) -> np.ndarray:
    """Nelson-style equilibrium moisture content for dead fine fuels."""
    rh = np.asarray(rh_pct, dtype=np.float32)
    temp = np.asarray(temp_k, dtype=np.float32)
    tc = temp - 273.15
    fmc = np.where(
        rh < 10,
        0.03229 + 0.281073 * rh - 0.000578 * rh * tc,
        np.where(
            rh < 50,
            2.22749 + 0.160107 * rh - 0.014780 * tc,
            21.0606 + 0.005565 * rh**2 - 0.000350 * rh * tc - 0.483199 * rh,
        ),
    )
    return np.clip(fmc / 100.0, 0.01, 0.40).astype(np.float32)


def build_meteorology(
    config: SuiteConfig,
    power: float = 2.0,
    *,
    parallel: str = "serial",
    gpu_backend: str | None = None,
) -> dict[str, object]:
    """Build a deterministic SpritzMet-like diagnostic field.

    Station wind vector, temperature, and mixing height are downscaled by
    inverse-distance weighting. The preferred interchange format is NetCDF-CF,
    while JSON and legacy text remain available for compatibility workflows.
    """
    config.validate()
    if power <= 0:
        raise ValueError("downscaling power must be positive")
    ctx = get_mpi_context(parallel)
    gpu = get_gpu_context(gpu_backend or str(config.run.get("gpu_backend", "numpy")), rank=ctx.rank)
    if ctx.is_root:
        LOGGER.info(
            "SpritzMet: building diagnostic meteorology grid=%sx%s stations=%s parallel=%s gpu=%s",
            config.grid.nx,
            config.grid.ny,
            len(config.stations),
            "mpi" if ctx.enabled else "serial",
            gpu.backend,
        )
    xp = gpu.xp
    grid = Grid(**asdict(config.grid))
    xx, yy = grid.mesh()
    row_range = ctx.partition(grid.ny) if ctx.enabled else range(grid.ny)
    row_start = row_range.start
    row_stop = row_range.stop
    LOGGER.debug(
        "SpritzMet: rank %s processing rows [%s:%s) of %s",
        ctx.rank,
        row_start,
        row_stop,
        grid.ny,
    )
    local_xx = xx[row_start:row_stop, :]
    local_yy = yy[row_start:row_stop, :]
    xxa = xp.asarray(local_xx)
    yya = xp.asarray(local_yy)
    local_shape = (row_stop - row_start, grid.nx)
    u = xp.zeros(local_shape)
    v = xp.zeros_like(u)
    temp = xp.zeros_like(u)
    mixh = xp.zeros_like(u)
    precip = xp.zeros_like(u)
    weights = xp.zeros_like(u)
    default_precip = float(config.run.get("default_precipitation_rate", 0.0))

    if not config.stations:
        if ctx.is_root:
            LOGGER.info("SpritzMet: no stations supplied; using configured default fields")
        u = xp.full(local_shape, float(config.run.get("default_u", 2.0)))
        v = xp.full(local_shape, float(config.run.get("default_v", 0.0)))
        temp = xp.full(local_shape, float(config.run.get("default_temperature", 293.15)))
        mixh = xp.full(local_shape, float(config.run.get("default_mixing_height", 1000.0)))
        precip = xp.full(local_shape, default_precip)
    else:
        if ctx.is_root:
            LOGGER.info("SpritzMet: applying inverse-distance station downscaling")
        for station in config.stations:
            # Euclidean station distance. Prefer the array module's hypot so
            # NumPy/CuPy outputs stay bit-identical to earlier releases; MLX
            # has no hypot, so fall back to sqrt(dx^2 + dy^2) there.
            dx = xxa - station.x
            dy = yya - station.y
            hypot = getattr(xp, "hypot", None)
            dist = hypot(dx, dy) if hypot is not None else xp.sqrt(dx * dx + dy * dy)
            w = 1.0 / xp.maximum(dist, 1.0) ** power
            su, sv = wind_components(station.wind_speed, station.wind_dir)
            u += w * su
            v += w * sv
            temp += w * station.temperature
            mixh += w * station.mixing_height
            precip += w * station.precipitation_rate
            weights += w
        safe_weights = xp.maximum(weights, 1.0e-30)
        u = xp.where(weights > 0, u / safe_weights, 0.0)
        v = xp.where(weights > 0, v / safe_weights, 0.0)
        temp = xp.where(weights > 0, temp / safe_weights, 293.15)
        mixh = xp.where(weights > 0, mixh / safe_weights, 1000.0)
        precip = xp.where(weights > 0, precip / safe_weights, default_precip)

    u_local = np.asarray(gpu.asnumpy(u), dtype=float)
    v_local = np.asarray(gpu.asnumpy(v), dtype=float)
    temp_local = np.asarray(gpu.asnumpy(temp), dtype=float)
    mixh_local = np.asarray(gpu.asnumpy(mixh), dtype=float)
    precip_local = np.asarray(gpu.asnumpy(precip), dtype=float)
    if ctx.enabled:
        LOGGER.debug("SpritzMet: rank %s gathering local meteorology slice", ctx.rank)
        pieces = ctx.allgather((row_start, row_stop, u_local, v_local, temp_local, mixh_local, precip_local))
        u = np.zeros((grid.ny, grid.nx), dtype=float)
        v = np.zeros_like(u)
        temp = np.zeros_like(u)
        mixh = np.zeros_like(u)
        precip = np.zeros_like(u)
        for start, stop, uu, vv, tt, mm, pp in pieces:
            u[start:stop, :] = uu
            v[start:stop, :] = vv
            temp[start:stop, :] = tt
            mixh[start:stop, :] = mm
            precip[start:stop, :] = pp
    else:
        u = u_local
        v = v_local
        temp = temp_local
        mixh = mixh_local
        precip = precip_local
    speed = np.hypot(u, v)
    rh = np.full_like(temp, float(config.run.get("default_relative_humidity", 50.0)))
    fmc = rh_t_to_fmc(rh, temp)
    if ctx.is_root:
        LOGGER.info(
            "SpritzMet: diagnostic field ready wind_speed=%.3f..%.3f m/s precipitation=%.3f..%.3f mm/h",
            float(np.nanmin(speed)),
            float(np.nanmax(speed)),
            float(np.nanmin(precip)),
            float(np.nanmax(precip)),
        )
    return {
        "component": "spritzmet",
        "grid": asdict(config.grid),
        "u": u.tolist(),
        "v": v.tolist(),
        "wind_speed": speed.tolist(),
        "temperature": temp.tolist(),
        "mixing_height": mixh.tolist(),
        "precipitation_rate": precip.tolist(),
        "relative_humidity": rh.tolist(),
        "fmc": fmc.tolist(),
        "stations": [asdict(s) for s in config.stations],
        "metadata": {
            "kernel": "inverse-distance diagnostic",
            "schema_version": "1.1",
            "parallel": "mpi-domain" if ctx.enabled else "serial",
            "gpu_backend": gpu.backend,
            "gpu_device_id": gpu.device_id if gpu.enabled else None,
            **{
                key: value
                for key, value in config.raw.get("metadata", {}).items()
                if key in {"center_lat", "center_lon"}
            },
        },
    }


def run(
    config: SuiteConfig,
    output: str | Path,
    output_format: str = "auto",
    *,
    parallel: str = "serial",
    gpu_backend: str | None = None,
) -> dict[str, object]:
    ctx = get_mpi_context(parallel)
    if ctx.is_root:
        LOGGER.info("SpritzMet: starting run output=%s format=%s", output, output_format)
    result = build_meteorology(config, parallel=parallel, gpu_backend=gpu_backend)
    fmt = infer_format(output, output_format)
    if ctx.is_root:
        LOGGER.info("SpritzMet: writing %s meteorology to %s", fmt, output)
        if fmt == "netcdf":
            write_cf_meteorology(output, result)
        else:
            write_json(output, result)
    ctx.barrier()
    if ctx.is_root:
        LOGGER.info("SpritzMet: run complete")
    return result


@dataclass(frozen=True)
class LocalMeteorology:
    x: np.ndarray
    y: np.ndarray
    latitude: np.ndarray
    longitude: np.ndarray
    u: np.ndarray
    v: np.ndarray
    precipitation_rate: np.ndarray
    center_lat: float
    center_lon: float
    dx_m: float
    dy_m: float
    source: str
    valid_datetime_utc: str | None = None
    valid_datetimes_utc: list[str] | None = None
    downscaling_metadata: dict[str, Any] | None = None
    u10m: np.ndarray | None = None
    v10m: np.ndarray | None = None
    temperature_2m_c: np.ndarray | None = None
    relative_humidity_2m: np.ndarray | None = None

    @property
    def wind_4d(self) -> tuple[np.ndarray, np.ndarray]:
        u = np.asarray(self.u, dtype=float)
        v = np.asarray(self.v, dtype=float)
        if u.shape != v.shape:
            raise ValueError(f"u/v shape mismatch: {u.shape} vs {v.shape}")
        if u.ndim == 2:
            return u[np.newaxis, np.newaxis, :, :], v[np.newaxis, np.newaxis, :, :]
        if u.ndim == 3:
            return u[:, np.newaxis, :, :], v[:, np.newaxis, :, :]
        if u.ndim == 4:
            return u, v
        raise ValueError("local wind must be shaped as y,x; time,y,x; or time,z,y,x")

    @property
    def precipitation_3d(self) -> np.ndarray:
        precipitation = np.asarray(self.precipitation_rate, dtype=float)
        if precipitation.ndim == 2:
            return precipitation[np.newaxis, :, :]
        if precipitation.ndim == 3:
            return precipitation
        raise ValueError("precipitation_rate must be shaped as y,x or time,y,x")

    def _surface_scalar_3d(self, name: str, values: np.ndarray | None) -> np.ndarray | None:
        if values is None:
            return None
        arr = np.asarray(values, dtype=float)
        if arr.ndim == 2:
            arr = arr[np.newaxis, :, :]
        if arr.ndim != 3:
            raise ValueError(f"{name} must be shaped as y,x or time,y,x")
        return arr

    @property
    def temperature_2m_3d(self) -> np.ndarray | None:
        return self._surface_scalar_3d("temperature_2m_c", self.temperature_2m_c)

    @property
    def relative_humidity_2m_3d(self) -> np.ndarray | None:
        return self._surface_scalar_3d("relative_humidity_2m", self.relative_humidity_2m)

    @property
    def wind_10m_3d(self) -> tuple[np.ndarray, np.ndarray] | None:
        if self.u10m is None or self.v10m is None:
            return None
        u10m = np.asarray(self.u10m, dtype=float)
        v10m = np.asarray(self.v10m, dtype=float)
        if u10m.shape != v10m.shape:
            raise ValueError(f"u10m/v10m shape mismatch: {u10m.shape} vs {v10m.shape}")
        if u10m.ndim == 2:
            return u10m[np.newaxis, :, :], v10m[np.newaxis, :, :]
        if u10m.ndim == 3:
            return u10m, v10m
        raise ValueError("u10m/v10m must be shaped as y,x or time,y,x")

    @property
    def wind_speed_10m(self) -> np.ndarray | None:
        wind_10m = self.wind_10m_3d
        if wind_10m is None:
            return None
        u10m, v10m = wind_10m
        return np.hypot(u10m, v10m)

    @property
    def wind_from_direction_10m(self) -> np.ndarray | None:
        wind_10m = self.wind_10m_3d
        if wind_10m is None:
            return None
        u10m, v10m = wind_10m
        return (270.0 - np.rad2deg(np.arctan2(v10m, u10m))) % 360.0

    @property
    def surface_u(self) -> np.ndarray:
        return self.wind_4d[0][0, 0, :, :]

    @property
    def surface_v(self) -> np.ndarray:
        return self.wind_4d[1][0, 0, :, :]

    @property
    def wind_speed(self) -> np.ndarray:
        u, v = self.wind_4d
        return np.hypot(u, v)

    @property
    def wind_from_direction(self) -> np.ndarray:
        u, v = self.wind_4d
        return (270.0 - np.rad2deg(np.arctan2(v, u))) % 360.0

    @property
    def z_levels_m(self) -> list[float] | None:
        metadata = self.downscaling_metadata or {}
        raw_levels = metadata.get("level_meters")
        if not isinstance(raw_levels, list):
            return None
        levels = [float(level) for level in raw_levels]
        if len(levels) != self.wind_4d[0].shape[1]:
            return None
        return levels

    def to_payload(self) -> dict[str, Any]:
        time_datetime = iso_utc(self.valid_datetime_utc)
        time_datetimes = [iso_utc(value) for value in (self.valid_datetimes_utc or [])]
        time_datetimes = [value for value in time_datetimes if value]
        if not time_datetimes and time_datetime:
            time_datetimes = [time_datetime]
        u4, v4 = self.wind_4d
        precipitation3 = self.precipitation_3d
        payload = {
            "component": "spritzmet.local_meteorology",
            "center_lat": self.center_lat,
            "center_lon": self.center_lon,
            "x": self.x.tolist(),
            "y": self.y.tolist(),
            "latitude": self.latitude.tolist(),
            "longitude": self.longitude.tolist(),
            "z": self.z_levels_m or list(range(u4.shape[1])),
            "u": u4.tolist(),
            "v": v4.tolist(),
            "wind_speed": self.wind_speed.tolist(),
            "wind_from_direction": self.wind_from_direction.tolist(),
            "precipitation_rate": precipitation3.tolist(),
            "dx_m": self.dx_m,
            "dy_m": self.dy_m,
            "source": self.source,
            **(
                {
                    "time": list(range(len(time_datetimes))),
                    "time_units": cf_time_units(time_datetimes[0]),
                    "time_datetime": time_datetimes,
                }
                if time_datetimes
                else {}
            ),
            "metadata": {
                "spritzwrf_to_spritzmet": True,
                "downscaling": "inverse-distance weighting on WRF latitude/longitude nodes",
                "schema_version": "1.2",
                **(self.downscaling_metadata or {}),
                **({"valid_datetime_utc": time_datetime} if time_datetime else {}),
                **({"valid_datetimes_utc": time_datetimes} if time_datetimes else {}),
            },
        }
        wind_10m = self.wind_10m_3d
        if wind_10m is not None:
            u10m, v10m = wind_10m
            payload["U10M"] = u10m.tolist()
            payload["V10M"] = v10m.tolist()
            payload["wind_speed_10m"] = self.wind_speed_10m.tolist()
            payload["wind_from_direction_10m"] = self.wind_from_direction_10m.tolist()
        temperature_2m = self.temperature_2m_3d
        if temperature_2m is not None:
            payload["temperature_2m_c"] = temperature_2m.tolist()
        relative_humidity_2m = self.relative_humidity_2m_3d
        if relative_humidity_2m is not None:
            payload["relative_humidity_2m"] = relative_humidity_2m.tolist()
        return payload


def local_crs(center_lat: float, center_lon: float) -> CRS:
    return CRS.from_proj4(
        f"+proj=aeqd +lat_0={center_lat:.12f} +lon_0={center_lon:.12f} "
        "+datum=WGS84 +units=m +no_defs"
    )


def local_grid_latlon(
    center_lat: float,
    center_lon: float,
    nx: int,
    ny: int,
    dx_m: float,
    dy_m: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    x = (np.arange(nx, dtype=float) - (nx - 1) / 2.0) * dx_m
    y = (np.arange(ny, dtype=float) - (ny - 1) / 2.0) * dy_m
    xx, yy = np.meshgrid(x, y)
    transformer = Transformer.from_crs(
        local_crs(center_lat, center_lon), CRS.from_epsg(4326), always_xy=True
    )
    lon, lat = transformer.transform(xx, yy)
    return xx, yy, np.asarray(lat, dtype=float), np.asarray(lon, dtype=float)


def _idw_downscale(
    src_lat: np.ndarray,
    src_lon: np.ndarray,
    src_value: np.ndarray,
    dst_lat: np.ndarray,
    dst_lon: np.ndarray,
    power: float = 2.0,
    k: int = 8,
) -> np.ndarray:
    nearest, weights, exact = _idw_neighbour_plan(src_lat, src_lon, dst_lat, dst_lon, power=power, k=k)
    return _apply_idw_plan(src_value, dst_lat.shape, nearest, weights, exact)


def _idw_neighbour_plan(
    src_lat: np.ndarray,
    src_lon: np.ndarray,
    dst_lat: np.ndarray,
    dst_lon: np.ndarray,
    *,
    power: float = 2.0,
    k: int = 8,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if power <= 0:
        raise ValueError("power must be positive")
    if k <= 0:
        raise ValueError("k must be positive")
    src_points = np.column_stack([src_lat.ravel(), src_lon.ravel()])
    dst_points = np.column_stack([dst_lat.ravel(), dst_lon.ravel()])
    return _idw_neighbour_plan_from_points(src_points, dst_points, power=power, k=k)


# Exact k-nearest search tuning.  Destination points are processed in
# contiguous chunks (row segments of the target grid, hence compact boxes);
# each chunk only scans source points inside its bounding box expanded by a
# search radius.  Rows whose k-th neighbour lies farther than that radius are
# re-searched against every source point, so the plan stays exact.
IDW_BRUTE_FORCE_MAX_PAIRS = 4_000_000
IDW_CHUNK_POINTS = 1024
IDW_SEARCH_RADIUS_SPACINGS = 4.0
IDW_PLAN_CACHE_SIZE = 8
_IDW_PLAN_CACHE: "OrderedDict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]" = OrderedDict()


def clear_idw_plan_cache() -> None:
    """Forget cached IDW neighbour plans (used by tests and long-lived services)."""
    _IDW_PLAN_CACHE.clear()


def _select_k_nearest(d2: np.ndarray, cand_index: np.ndarray, k_eff: int) -> tuple[np.ndarray, np.ndarray]:
    """Return the k nearest (index, d2) per row ordered by (d2, source index).

    The deterministic ordering matches the C++ implementation, so the
    normalisation sums of both implementations add the same terms in the
    same order.
    """
    if d2.shape[1] > k_eff:
        part = np.argpartition(d2, k_eff - 1, axis=1)[:, :k_eff]
    else:
        part = np.broadcast_to(np.arange(d2.shape[1]), d2.shape).copy()
    part_d2 = np.take_along_axis(d2, part, axis=1)
    part_idx = cand_index[part]
    order = np.lexsort((part_idx, part_d2), axis=-1)
    return np.take_along_axis(part_idx, order, axis=1), np.take_along_axis(part_d2, order, axis=1)


def _squared_distances(src_points: np.ndarray, dst_points: np.ndarray) -> np.ndarray:
    # Same arithmetic as the C++ build_idw_plan: (sx - dx)^2 + (sy - dy)^2.
    delta = src_points[np.newaxis, :, :] - dst_points[:, np.newaxis, :]
    return np.sum(delta * delta, axis=2)


def _idw_neighbour_plan_from_points(
    src_points: np.ndarray,
    dst_points: np.ndarray,
    *,
    power: float = 2.0,
    k: int = 8,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if power <= 0:
        raise ValueError("power must be positive")
    if k <= 0:
        raise ValueError("k must be positive")
    src_points = np.asarray(src_points, dtype=float)
    dst_points = np.asarray(dst_points, dtype=float)
    if src_points.ndim != 2 or dst_points.ndim != 2 or src_points.shape[1] != dst_points.shape[1]:
        raise ValueError("source and destination points must be two-dimensional arrays with matching coordinate dimensions")
    if src_points.shape[0] == 0 or dst_points.shape[0] == 0:
        raise ValueError("source and destination point arrays must not be empty")
    n_src = src_points.shape[0]
    n_dst = dst_points.shape[0]
    k_eff = min(k, n_src)
    nearest_all = np.empty((n_dst, k_eff), dtype=int)
    d2_all = np.empty((n_dst, k_eff), dtype=float)
    all_index = np.arange(n_src)

    def brute(rows: np.ndarray) -> None:
        # Step 1 (fallback): exact scan of every source point, bounded memory.
        chunk = max(1, min(128, 5_000_000 // max(n_src, 1)))
        for start in range(0, rows.size, chunk):
            sel = rows[start:start + chunk]
            idx, d2 = _select_k_nearest(_squared_distances(src_points, dst_points[sel]), all_index, k_eff)
            nearest_all[sel] = idx
            d2_all[sel] = d2

    if n_src * n_dst <= IDW_BRUTE_FORCE_MAX_PAIRS or src_points.shape[1] != 2:
        brute(np.arange(n_dst))
    else:
        # Step 2: search radius from the mean source spacing over the source
        # bounding box; it only affects speed, never the selected neighbours.
        span = np.ptp(src_points, axis=0)
        spacing = float(np.sqrt(max(span[0] * span[1], 1.0) / n_src))
        radius = IDW_SEARCH_RADIUS_SPACINGS * spacing * max(1.0, np.sqrt(k_eff / 4.0))
        sx = src_points[:, 0]
        sy = src_points[:, 1]
        fallback: list[np.ndarray] = []
        for start in range(0, n_dst, IDW_CHUNK_POINTS):
            stop = min(start + IDW_CHUNK_POINTS, n_dst)
            block = dst_points[start:stop]
            lo = block.min(axis=0) - radius
            hi = block.max(axis=0) + radius
            # Step 3: candidate sources inside the expanded chunk box.
            cand = np.flatnonzero((sx >= lo[0]) & (sx <= hi[0]) & (sy >= lo[1]) & (sy <= hi[1]))
            rows = np.arange(start, stop)
            if cand.size < k_eff:
                fallback.append(rows)
                continue
            idx, d2 = _select_k_nearest(_squared_distances(src_points[cand], block), cand, k_eff)
            nearest_all[start:stop] = idx
            d2_all[start:stop] = d2
            # Step 4: exactness check.  Every source within the k-th distance
            # of a destination lies within that distance of the chunk box, so
            # the candidate set is complete whenever d_k <= radius.
            bad = d2[:, -1] > radius * radius
            if np.any(bad):
                fallback.append(rows[bad])
        if fallback:
            brute(np.concatenate(fallback))
    # Step 5: inverse-distance weights, normalised in (d2, index) order.
    weights_all = 1.0 / np.maximum(d2_all, 1.0e-20) ** (power / 2.0)
    weights_all /= np.sum(weights_all, axis=1, keepdims=True)
    exact = d2_all == 0.0
    exact_all = np.full(n_dst, -1, dtype=int)
    has_exact = np.any(exact, axis=1)
    if np.any(has_exact):
        exact_all[has_exact] = nearest_all[has_exact, np.argmax(exact[has_exact], axis=1)]
    return nearest_all, weights_all, exact_all


def _apply_idw_plan(
    src_value: np.ndarray,
    dst_shape: tuple[int, int],
    nearest: np.ndarray,
    weights: np.ndarray,
    exact: np.ndarray,
) -> np.ndarray:
    src_values = np.asarray(src_value, dtype=float).ravel()
    out = np.sum(weights * src_values[nearest], axis=1)
    exact_rows = exact >= 0
    if np.any(exact_rows):
        out[exact_rows] = src_values[exact[exact_rows]]
    return out.reshape(dst_shape)


def _local_projected_idw_plan(
    src_lat: np.ndarray,
    src_lon: np.ndarray,
    dst_x: np.ndarray,
    dst_y: np.ndarray,
    *,
    center_lat: float,
    center_lon: float,
    power: float,
    neighbours: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    src_lat_arr = np.asarray(src_lat, dtype=float)
    src_lon_arr = np.asarray(src_lon, dtype=float)
    if src_lat_arr.shape != src_lon_arr.shape:
        raise ValueError(f"source latitude/longitude shape mismatch: {src_lat_arr.shape} vs {src_lon_arr.shape}")
    dst_x_arr = np.ascontiguousarray(dst_x, dtype=float)
    dst_y_arr = np.ascontiguousarray(dst_y, dtype=float)
    # The plan depends only on geometry, so hourly WRF frames on the same
    # grid reuse it.  The key hashes the exact coordinate bytes.
    digest = hashlib.blake2b(digest_size=20)
    for array in (src_lat_arr, src_lon_arr, dst_x_arr, dst_y_arr):
        digest.update(repr(array.shape).encode())
        digest.update(np.ascontiguousarray(array).tobytes())
    digest.update(repr((float(center_lat), float(center_lon), float(power), int(neighbours))).encode())
    key = digest.hexdigest()
    cached = _IDW_PLAN_CACHE.get(key)
    if cached is not None:
        _IDW_PLAN_CACHE.move_to_end(key)
        LOGGER.debug("SpritzMet: reusing cached IDW neighbour plan %s", key[:12])
        return cached
    transformer = Transformer.from_crs(CRS.from_epsg(4326), local_crs(center_lat, center_lon), always_xy=True)
    src_x, src_y = transformer.transform(src_lon_arr, src_lat_arr)
    src_points = np.column_stack([np.asarray(src_x, dtype=float).ravel(), np.asarray(src_y, dtype=float).ravel()])
    dst_points = np.column_stack([dst_x_arr.ravel(), dst_y_arr.ravel()])
    plan = _idw_neighbour_plan_from_points(src_points, dst_points, power=power, k=neighbours)
    for array in plan:
        array.setflags(write=False)
    _IDW_PLAN_CACHE[key] = plan
    while len(_IDW_PLAN_CACHE) > IDW_PLAN_CACHE_SIZE:
        _IDW_PLAN_CACHE.popitem(last=False)
    return plan


def _metadata_list(metadata: dict[str, Any] | None, key: str) -> list[Any]:
    if not metadata:
        return []
    value = metadata.get(key)
    return value if isinstance(value, list) else []


def _validated_level_meters(metadata: dict[str, Any] | None, nz: int) -> list[float] | None:
    levels = _metadata_list(metadata, "level_meters")
    if not levels:
        return None
    if len(levels) != nz:
        raise ValueError(
            f"level_meters contains {len(levels)} heights, but downscaled wind has {nz} vertical levels"
        )
    return [float(level) for level in levels]


def _anchor_10m_level_to_diagnostic_wind(
    u: np.ndarray,
    v: np.ndarray,
    u10m: np.ndarray | None,
    v10m: np.ndarray | None,
    level_meters: list[float] | None,
    reference_height_m: np.ndarray | None,
    anchor_mask: np.ndarray | None,
    *,
    domain: str,
    assumption: str,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    if u10m is None or v10m is None or level_meters is None or reference_height_m is None or anchor_mask is None:
        return u, v, {}
    if not np.any(anchor_mask):
        return u, v, {}
    u4 = np.asarray(u, dtype=float).copy()
    v4 = np.asarray(v, dtype=float).copy()
    u10 = np.asarray(u10m, dtype=float)
    v10 = np.asarray(v10m, dtype=float)
    levels = np.asarray(level_meters, dtype=float)
    if u4.ndim != 4 or v4.ndim != 4:
        raise ValueError("wind must be shaped as time,z,y,x before 10 m diagnostic anchoring")
    if levels.size != u4.shape[1]:
        raise ValueError(f"level_meters contains {levels.size} heights, but wind has {u4.shape[1]} vertical levels")
    if np.any(np.diff(levels) <= 0.0):
        raise ValueError("level_meters must be strictly increasing for 10 m diagnostic anchoring")
    if u10.shape != (u4.shape[0], *u4.shape[-2:]) or v10.shape != (v4.shape[0], *v4.shape[-2:]):
        raise ValueError(f"U10M/V10M shape {u10.shape}/{v10.shape} does not match wind grid {(u4.shape[0], *u4.shape[-2:])}")
    if reference_height_m.shape != u4.shape[-2:] or anchor_mask.shape != u4.shape[-2:]:
        raise ValueError(
            f"10 m reference height/mask shape {reference_height_m.shape}/{anchor_mask.shape} "
            f"does not match wind grid {u4.shape[-2:]}"
        )
    exact_level_indexes: set[int] = set()
    bracketing_cells = 0
    nearest_cells = 0
    anchored_cells = 0
    remaining_mask = np.asarray(anchor_mask, dtype=bool).copy()
    for level_index, level in enumerate(levels):
        exact_mask = remaining_mask & (np.abs(reference_height_m - float(level)) <= DIAGNOSTIC_WIND_10M_LEVEL_TOLERANCE_M)
        if not np.any(exact_mask):
            continue
        u4[:, level_index, exact_mask] = u10[:, exact_mask]
        v4[:, level_index, exact_mask] = v10[:, exact_mask]
        exact_level_indexes.add(int(level_index))
        anchored_cells += int(np.count_nonzero(exact_mask))
        remaining_mask[exact_mask] = False
    for y, x in np.argwhere(remaining_mask):
        reference_height = float(reference_height_m[y, x])
        if not np.isfinite(reference_height):
            continue
        exact = np.where(np.abs(levels - reference_height) <= DIAGNOSTIC_WIND_10M_LEVEL_TOLERANCE_M)[0]
        if exact.size:
            level_index = int(exact[0])
            u4[:, level_index, y, x] = u10[:, y, x]
            v4[:, level_index, y, x] = v10[:, y, x]
            exact_level_indexes.add(level_index)
            anchored_cells += 1
            continue
        if reference_height <= levels[0]:
            current_u = u4[:, 0, y, x]
            current_v = v4[:, 0, y, x]
            u4[:, 0, y, x] += u10[:, y, x] - current_u
            v4[:, 0, y, x] += v10[:, y, x] - current_v
            nearest_cells += 1
            anchored_cells += 1
            continue
        if reference_height >= levels[-1]:
            current_u = u4[:, -1, y, x]
            current_v = v4[:, -1, y, x]
            u4[:, -1, y, x] += u10[:, y, x] - current_u
            v4[:, -1, y, x] += v10[:, y, x] - current_v
            nearest_cells += 1
            anchored_cells += 1
            continue
        upper = int(np.searchsorted(levels, reference_height, side="right"))
        lower = upper - 1
        fraction = (reference_height - float(levels[lower])) / (float(levels[upper]) - float(levels[lower]))
        current_u = u4[:, lower, y, x] + fraction * (u4[:, upper, y, x] - u4[:, lower, y, x])
        current_v = v4[:, lower, y, x] + fraction * (v4[:, upper, y, x] - v4[:, lower, y, x])
        delta_u = u10[:, y, x] - current_u
        delta_v = v10[:, y, x] - current_v
        u4[:, lower, y, x] += delta_u
        u4[:, upper, y, x] += delta_u
        v4[:, lower, y, x] += delta_v
        v4[:, upper, y, x] += delta_v
        bracketing_cells += 1
        anchored_cells += 1
    metadata: dict[str, Any] = {
        "vertical_level_10m_reference": "U10M/V10M",
        "vertical_level_10m_reference_height_m": DIAGNOSTIC_WIND_10M_REFERENCE_M,
        "vertical_level_10m_reference_domain": domain,
        "vertical_level_10m_reference_cell_count": anchored_cells,
        "vertical_level_10m_reference_exact_level_indexes": sorted(exact_level_indexes),
        "vertical_level_10m_reference_bracketing_cell_count": bracketing_cells,
        "vertical_level_10m_reference_nearest_level_cell_count": nearest_cells,
        "vertical_level_10m_reference_method": "exact_or_bracketing_level_bias_correction",
        "vertical_level_10m_reference_assumption": assumption,
    }
    return u4, v4, metadata


def _metadata_index(metadata: dict[str, Any] | None, key: str) -> str | None:
    if not metadata:
        return None
    value = metadata.get(key)
    return str(value) if value is not None else None


def _time_label(metadata: dict[str, Any] | None, index: int | None) -> tuple[str, str]:
    configured = _metadata_index(metadata, "time_index")
    datetimes = _metadata_list(metadata, "time_datetimes")
    selected_datetime = str(metadata.get("time_datetime")) if metadata and metadata.get("time_datetime") else None
    if index is None:
        shown_index = configured or "0"
        return shown_index, selected_datetime or "unknown"
    if configured and configured != "all" and len(datetimes) <= 1:
        shown_index = configured
    else:
        shown_index = str(index)
    if datetimes and index < len(datetimes):
        return shown_index, str(datetimes[index])
    return shown_index, selected_datetime or "unknown"


def _level_label(metadata: dict[str, Any] | None, index: int | None) -> tuple[str, str]:
    configured = _metadata_index(metadata, "level_index")
    levels = _metadata_list(metadata, "level_meters")
    if index is None:
        shown_index = configured or "0"
    elif configured and configured != "all" and len(levels) <= 1:
        shown_index = configured
    else:
        shown_index = str(index)
    if levels:
        level_index = 0 if index is None or len(levels) == 1 else index
        if level_index < len(levels):
            return shown_index, f"{float(levels[level_index]):.3f}"
    return shown_index, "unknown"


def _log_downscaling_slice(
    field_name: str,
    index: tuple[int, ...] | None,
    metadata: dict[str, Any] | None,
) -> None:
    time_i = index[0] if index and len(index) >= 1 else None
    level_i = index[1] if index and len(index) >= 2 else None
    time_index, datetime_utc = _time_label(metadata, time_i)
    level_index, level_m = _level_label(metadata, level_i)
    LOGGER.info(
        "SpritzMet: downscaling %s time_index=%s datetime_utc=%s level_index=%s level_m=%s",
        field_name,
        time_index,
        datetime_utc,
        level_index,
        level_m,
    )


def _downscale_spatial_stack(
    src_lat: np.ndarray,
    src_lon: np.ndarray,
    src_value: np.ndarray,
    dst_lat: np.ndarray,
    dst_lon: np.ndarray,
    *,
    power: float,
    neighbours: int,
    field_name: str,
    metadata: dict[str, Any] | None = None,
    idw_plan: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> np.ndarray:
    values = np.asarray(src_value, dtype=float)
    nearest, weights, exact = (
        idw_plan
        if idw_plan is not None
        else _idw_neighbour_plan(src_lat, src_lon, dst_lat, dst_lon, power=power, k=neighbours)
    )
    if values.ndim == 2:
        _log_downscaling_slice(field_name, None, metadata)
        return _apply_idw_plan(values, dst_lat.shape, nearest, weights, exact)
    if values.ndim not in {3, 4}:
        raise ValueError("WRF field must be shaped as y,x; time,y,x; or time,z,y,x")
    leading_shape = values.shape[:-2]
    downscaled = np.empty((*leading_shape, *dst_lat.shape), dtype=float)
    for index in np.ndindex(leading_shape):
        _log_downscaling_slice(field_name, index, metadata)
        downscaled[index] = _apply_idw_plan(values[index], dst_lat.shape, nearest, weights, exact)
    return downscaled


def _wind_time_count(values: np.ndarray) -> int:
    arr = np.asarray(values, dtype=float)
    if arr.ndim == 4:
        return arr.shape[0]
    if arr.ndim == 3:
        return arr.shape[0]
    return 1


def _as_wind_4d(name: str, values: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    if arr.ndim == 2:
        return arr[np.newaxis, np.newaxis, :, :]
    if arr.ndim == 3:
        return arr[:, np.newaxis, :, :]
    if arr.ndim == 4:
        return arr
    raise ValueError(f"{name} must be shaped as y,x; time,y,x; or time,z,y,x")


def _as_precipitation_3d(values: np.ndarray, ntime: int, shape: tuple[int, int]) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    if arr.ndim == 2:
        arr = np.broadcast_to(arr[np.newaxis, :, :], (ntime, *shape)).copy()
    if arr.ndim != 3:
        raise ValueError("precipitation_rate must be shaped as y,x or time,y,x")
    if arr.shape[-2:] != shape:
        raise ValueError(f"precipitation_rate grid shape {arr.shape[-2:]} must match wind grid shape {shape}")
    if arr.shape[0] == 1 and ntime != 1:
        arr = np.broadcast_to(arr, (ntime, *shape)).copy()
    if arr.shape[0] != ntime:
        raise ValueError(f"precipitation_rate time dimension {arr.shape[0]} must match wind time dimension {ntime}")
    return arr


def _as_surface_scalar_3d(name: str, values: np.ndarray | None, ntime: int, shape: tuple[int, int]) -> np.ndarray | None:
    if values is None:
        return None
    arr = np.asarray(values, dtype=float)
    if arr.ndim == 2:
        arr = np.broadcast_to(arr[np.newaxis, :, :], (ntime, *shape)).copy()
    if arr.ndim != 3:
        raise ValueError(f"{name} must be shaped as y,x or time,y,x")
    if arr.shape[-2:] != shape:
        raise ValueError(f"{name} grid shape {arr.shape[-2:]} must match wind grid shape {shape}")
    if arr.shape[0] == 1 and ntime != 1:
        arr = np.broadcast_to(arr, (ntime, *shape)).copy()
    if arr.shape[0] != ntime:
        raise ValueError(f"{name} time dimension {arr.shape[0]} must match wind time dimension {ntime}")
    return arr


def _require_grid_field(name: str, values: np.ndarray, shape: tuple[int, int]) -> np.ndarray:
    field = np.asarray(values, dtype=float)
    if field.shape != shape:
        raise ValueError(f"{name} shape {field.shape} must match local grid shape {shape}")
    if not np.all(np.isfinite(field)):
        raise ValueError(f"{name} must contain only finite values")
    return field


def _land_cover_roughness(land_cover: np.ndarray) -> np.ndarray:
    classes = np.asarray(np.rint(land_cover), dtype=int)
    roughness = np.full(classes.shape, DEFAULT_ROUGHNESS_M, dtype=float)
    for code, value in LAND_COVER_ROUGHNESS_M.items():
        roughness[classes == code] = value
    return roughness


def _water_land_cover_mask(land_cover: np.ndarray | None, shape: tuple[int, int]) -> np.ndarray | None:
    if land_cover is None:
        return None
    classes = np.asarray(np.rint(_require_grid_field("land_cover", land_cover, shape)), dtype=int)
    return np.isin(classes, list(WATER_LAND_COVER_CLASSES))


def _diagnostic_10m_reference_height(
    *,
    level_kind: str,
    dem_elevation_m: np.ndarray | None,
    land_cover: np.ndarray | None,
    shape: tuple[int, int],
) -> tuple[np.ndarray | None, np.ndarray | None, str, str]:
    if level_kind == "height_above_ground":
        return (
            np.full(shape, DIAGNOSTIC_WIND_10M_REFERENCE_M, dtype=float),
            np.ones(shape, dtype=bool),
            "all_cells_height_above_ground",
            "U10M/V10M represents 10 m above local ground",
        )
    if dem_elevation_m is not None:
        dem = _require_grid_field("dem_elevation_m", dem_elevation_m, shape)
        water_mask = _water_land_cover_mask(land_cover, shape)
        if water_mask is not None and np.any(water_mask):
            reference_height = dem + DIAGNOSTIC_WIND_10M_REFERENCE_M
            reference_height = np.where(water_mask, DIAGNOSTIC_WIND_10M_REFERENCE_M, reference_height)
            domain = "water_10m_asl_land_dem_plus_10m_asl" if np.any(~water_mask) else "water_land_cover_cells_10m_asl"
            assumption = (
                "U10M/V10M represents 10 m above local ground; water land-cover cells use 10 m above mean sea level, "
                "land cells use DEM elevation plus 10 m"
            )
            return reference_height, np.ones(shape, dtype=bool), domain, assumption
        return (
            dem + DIAGNOSTIC_WIND_10M_REFERENCE_M,
            np.ones(shape, dtype=bool),
            "all_cells_dem_plus_10m_asl",
            "U10M/V10M represents 10 m above local ground; ASL reference height is DEM elevation plus 10 m",
        )
    water_mask = _water_land_cover_mask(land_cover, shape)
    if water_mask is not None:
        return (
            np.full(shape, DIAGNOSTIC_WIND_10M_REFERENCE_M, dtype=float),
            water_mask,
            "water_land_cover_cells_only",
            "sea_surface_height_approximately_mean_sea_level",
        )
    return None, None, "not_applied", "requires height_above_ground levels, DEM elevation, or water land-cover cells"


def _mask_wind_below_ground(
    u: np.ndarray,
    v: np.ndarray,
    *,
    level_meters: list[float] | None,
    level_kind: str,
    dem_elevation_m: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    if level_kind != "height_above_sea_level" or level_meters is None or dem_elevation_m is None:
        return u, v, {"below_ground_wind_mask": False}
    u4 = np.asarray(u, dtype=float).copy()
    v4 = np.asarray(v, dtype=float).copy()
    if u4.ndim != 4 or v4.ndim != 4:
        raise ValueError("wind must be shaped as time,z,y,x before below-ground masking")
    dem = _require_grid_field("dem_elevation_m", dem_elevation_m, u4.shape[-2:])
    levels = np.asarray(level_meters, dtype=float)
    if levels.size != u4.shape[1]:
        raise ValueError(f"level_meters contains {levels.size} heights, but wind has {u4.shape[1]} vertical levels")
    mask = levels[:, np.newaxis, np.newaxis] < dem[np.newaxis, :, :]
    if not np.any(mask):
        return u4, v4, {"below_ground_wind_mask": True, "below_ground_wind_masked_cell_count": 0}
    expanded_mask = np.broadcast_to(mask[np.newaxis, :, :, :], u4.shape)
    u4[expanded_mask] = np.nan
    v4[expanded_mask] = np.nan
    return (
        u4,
        v4,
        {
            "below_ground_wind_mask": True,
            "below_ground_wind_mask_level_reference": "height_above_sea_level",
            "below_ground_wind_masked_cell_count": int(np.count_nonzero(mask)),
            "below_ground_wind_mask_rule": "mask levels where DEM elevation is greater than z",
        },
    )


def _terrain_relative_heights(
    level_meters: list[float],
    *,
    level_kind: str,
    dem_elevation_m: np.ndarray | None,
    shape: tuple[int, int],
) -> np.ndarray:
    levels = np.asarray(level_meters, dtype=float)
    if level_kind == "height_above_ground":
        return np.broadcast_to(levels[:, np.newaxis, np.newaxis], (levels.size, *shape)).astype(float)
    if level_kind == "height_above_sea_level" and dem_elevation_m is not None:
        dem = _require_grid_field("dem_elevation_m", dem_elevation_m, shape)
        return levels[:, np.newaxis, np.newaxis] - dem[np.newaxis, :, :]
    return np.broadcast_to(levels[:, np.newaxis, np.newaxis], (levels.size, *shape)).astype(float)


def _apply_physical_wind_profile_constraint(
    u: np.ndarray,
    v: np.ndarray,
    u10m: np.ndarray | None,
    v10m: np.ndarray | None,
    *,
    level_meters: list[float] | None,
    level_kind: str,
    dem_elevation_m: np.ndarray | None,
    land_cover: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    if level_meters is None:
        return u, v, {"vertical_wind_profile_constraint": False}
    u4 = np.asarray(u, dtype=float)
    v4 = np.asarray(v, dtype=float)
    if u4.ndim != 4 or v4.ndim != 4:
        raise ValueError("wind must be shaped as time,z,y,x before vertical profile constraint")
    if len(level_meters) != u4.shape[1]:
        raise ValueError(f"level_meters contains {len(level_meters)} heights, but wind has {u4.shape[1]} vertical levels")
    shape = u4.shape[-2:]
    agl = _terrain_relative_heights(level_meters, level_kind=level_kind, dem_elevation_m=dem_elevation_m, shape=shape)
    above_ground = agl > 0.0
    if not np.any(above_ground):
        return u4, v4, {"vertical_wind_profile_constraint": True, "vertical_wind_profile_constrained_cell_count": 0}

    roughness = (
        _land_cover_roughness(_require_grid_field("land_cover", land_cover, shape))
        if land_cover is not None
        else np.full(shape, REFERENCE_ROUGHNESS_M, dtype=float)
    )
    z0 = np.clip(roughness, MIN_ROUGHNESS_M, 2.0)
    safe_agl = np.maximum(agl, WIND_PROFILE_MIN_AGL_M)
    profile = np.log((safe_agl + z0[np.newaxis, :, :]) / z0[np.newaxis, :, :])
    reference_profile = np.log(
        (WIND_PROFILE_REFERENCE_AGL_M + z0[np.newaxis, :, :]) / z0[np.newaxis, :, :]
    )
    factor = np.divide(
        profile,
        np.maximum(reference_profile, 1.0e-9),
        out=np.ones_like(profile),
        where=reference_profile > 0.0,
    )
    factor = np.clip(factor, WIND_PROFILE_MIN_FACTOR, WIND_PROFILE_MAX_FACTOR)
    factor = np.where(above_ground, factor, np.nan)

    if u10m is not None and v10m is not None:
        ref_u = np.asarray(u10m, dtype=float)
        ref_v = np.asarray(v10m, dtype=float)
        reference_source = "diagnostic_10m_wind"
    else:
        ref_u = np.empty((u4.shape[0], *shape), dtype=float)
        ref_v = np.empty_like(ref_u)
        first_valid = np.argmax(above_ground, axis=0)
        has_valid = np.any(above_ground, axis=0)
        for y, x in np.argwhere(has_valid):
            level_index = int(first_valid[y, x])
            ref_u[:, y, x] = u4[:, level_index, y, x]
            ref_v[:, y, x] = v4[:, level_index, y, x]
        ref_u[:, ~has_valid] = np.nan
        ref_v[:, ~has_valid] = np.nan
        reference_source = "first_above_ground_model_level"

    constrained_u = ref_u[:, np.newaxis, :, :] * factor[np.newaxis, :, :, :]
    constrained_v = ref_v[:, np.newaxis, :, :] * factor[np.newaxis, :, :, :]
    model_blend = WIND_PROFILE_MODEL_BLEND
    out_u = (1.0 - model_blend) * constrained_u + model_blend * u4
    out_v = (1.0 - model_blend) * constrained_v + model_blend * v4
    out_u = np.where(above_ground[np.newaxis, :, :, :], out_u, u4)
    out_v = np.where(above_ground[np.newaxis, :, :, :], out_v, v4)
    return (
        out_u,
        out_v,
        {
            "vertical_wind_profile_constraint": True,
            "vertical_wind_profile_method": "neutral_log_law_roughness_blended_with_model_profile",
            "vertical_wind_profile_reference": reference_source,
            "vertical_wind_profile_uses_dem_elevation_m": dem_elevation_m is not None,
            "vertical_wind_profile_uses_land_cover": land_cover is not None,
            "vertical_wind_profile_model_blend": model_blend,
            "vertical_wind_profile_min_factor": WIND_PROFILE_MIN_FACTOR,
            "vertical_wind_profile_max_factor": WIND_PROFILE_MAX_FACTOR,
            "vertical_wind_profile_constrained_cell_count": int(np.count_nonzero(above_ground)),
        },
    )


def _expand_to_field(field: np.ndarray, target_ndim: int) -> np.ndarray:
    expanded = np.asarray(field, dtype=float)
    while expanded.ndim < target_ndim:
        expanded = expanded[np.newaxis, ...]
    return expanded


def _diagnostic_wind_adjustment(
    u: np.ndarray,
    v: np.ndarray,
    elevation: np.ndarray,
    roughness: np.ndarray,
    *,
    dx_m: float,
    dy_m: float,
) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    """Apply clean-room CALMET-style terrain and roughness wind adjustments."""
    grad_y, grad_x = np.gradient(elevation, dy_m, dx_m)
    slope = np.hypot(grad_x, grad_y)
    roughness_factor = np.clip(
        (REFERENCE_ROUGHNESS_M / np.maximum(roughness, MIN_ROUGHNESS_M)) ** ROUGHNESS_WIND_EXPONENT,
        0.80,
        1.20,
    )
    elevation_factor = np.clip(
        1.0 + (elevation - float(np.nanmean(elevation))) / ELEVATION_WIND_SCALE_M,
        0.90,
        1.10,
    )

    u_arr = np.asarray(u, dtype=float)
    v_arr = np.asarray(v, dtype=float)
    speed = np.hypot(u_arr, v_arr)
    upslope_component = np.divide(
        u_arr * grad_x + v_arr * grad_y,
        np.maximum(speed, 1.0e-9),
        out=np.zeros_like(speed),
        where=speed > 0.0,
    )
    terrain_factor = np.clip(1.0 + UPSLOPE_WIND_FACTOR * upslope_component, 0.75, 1.25)
    wind_factor = _expand_to_field(roughness_factor * elevation_factor, u_arr.ndim)
    return (
        u_arr * wind_factor * terrain_factor,
        v_arr * wind_factor * terrain_factor,
        {
            "max_slope_m_per_m": float(np.nanmax(slope)),
            "max_wind_factor": float(np.nanmax(wind_factor * terrain_factor)),
            "min_wind_factor": float(np.nanmin(wind_factor * terrain_factor)),
        },
    )


def _diagnostic_precipitation_adjustment(
    precipitation_rate: np.ndarray,
    wind_u: np.ndarray,
    wind_v: np.ndarray,
    elevation: np.ndarray,
    roughness: np.ndarray,
    *,
    dx_m: float,
    dy_m: float,
) -> tuple[np.ndarray, dict[str, float]]:
    """Apply clean-room orographic and land-cover precipitation adjustments."""
    grad_y, grad_x = np.gradient(elevation, dy_m, dx_m)
    precip_arr = np.asarray(precipitation_rate, dtype=float)
    precip_wind_u = np.asarray(wind_u, dtype=float)
    precip_wind_v = np.asarray(wind_v, dtype=float)
    if precip_arr.ndim == 2 and precip_wind_u.ndim >= 3:
        precip_arr = precip_arr[np.newaxis, :, :]
    while precip_wind_u.ndim > precip_arr.ndim:
        precip_wind_u = np.take(precip_wind_u, 0, axis=1)
        precip_wind_v = np.take(precip_wind_v, 0, axis=1)
    wind_speed = np.hypot(precip_wind_u, precip_wind_v)
    upslope = np.divide(
        precip_wind_u * grad_x + precip_wind_v * grad_y,
        np.maximum(wind_speed, 1.0e-9),
        out=np.zeros_like(wind_speed),
        where=wind_speed > 0.0,
    )
    relief_factor = np.clip(
        1.0 + (elevation - float(np.nanmean(elevation))) / OROGRAPHIC_PRECIP_SCALE_M,
        0.75,
        1.50,
    )
    upslope_factor = np.clip(1.0 + OROGRAPHIC_UPSLOPE_FACTOR * np.maximum(upslope, 0.0), 1.0, 1.30)
    land_factor = np.clip(
        1.0 + LAND_PRECIP_FACTOR * np.log1p(roughness / REFERENCE_ROUGHNESS_M),
        0.95,
        1.15,
    )
    precip_factor = _expand_to_field(relief_factor * upslope_factor * land_factor, precip_arr.ndim)
    corrected = np.clip(precip_arr * precip_factor, 0.0, None)
    return (
        corrected,
        {
            "max_precipitation_factor": float(np.nanmax(precip_factor)),
            "min_precipitation_factor": float(np.nanmin(precip_factor)),
        },
    )


def _apply_surface_downscaling(
    u: np.ndarray,
    v: np.ndarray,
    precipitation_rate: np.ndarray,
    *,
    dem_elevation_m: np.ndarray | None,
    land_cover: np.ndarray | None,
    dx_m: float,
    dy_m: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    metadata: dict[str, Any] = {"terrain_downscaling": False}
    if dem_elevation_m is None and land_cover is None:
        LOGGER.info("SpritzMet: terrain-aware downscaling disabled")
        return u, v, precipitation_rate, metadata

    grid_shape = u.shape[-2:]
    LOGGER.info(
        "SpritzMet: applying terrain-aware deterministic downscaling dem=%s land_cover=%s grid=%sx%s",
        dem_elevation_m is not None,
        land_cover is not None,
        grid_shape[1],
        grid_shape[0],
    )
    elevation = (
        _require_grid_field("dem_elevation_m", dem_elevation_m, grid_shape)
        if dem_elevation_m is not None
        else np.zeros(grid_shape, dtype=float)
    )
    roughness = (
        _land_cover_roughness(_require_grid_field("land_cover", land_cover, grid_shape))
        if land_cover is not None
        else np.full(grid_shape, REFERENCE_ROUGHNESS_M, dtype=float)
    )

    corrected_u, corrected_v, wind_metadata = _diagnostic_wind_adjustment(
        u,
        v,
        elevation,
        roughness,
        dx_m=dx_m,
        dy_m=dy_m,
    )
    corrected_precipitation, precipitation_metadata = _diagnostic_precipitation_adjustment(
        precipitation_rate,
        corrected_u,
        corrected_v,
        elevation,
        roughness,
        dx_m=dx_m,
        dy_m=dy_m,
    )

    metadata.update(
        {
            "terrain_downscaling": True,
            "downscaling_algorithm": "clean_room_calmet_style_diagnostic",
            "uses_dem_elevation_m": dem_elevation_m is not None,
            "uses_land_cover": land_cover is not None,
            "roughness_source": "land_cover_lookup" if land_cover is not None else "uniform_reference",
            **wind_metadata,
            **precipitation_metadata,
        }
    )
    return corrected_u, corrected_v, corrected_precipitation, metadata


def _apply_surface_wind_downscaling(
    u: np.ndarray | None,
    v: np.ndarray | None,
    *,
    dem_elevation_m: np.ndarray | None,
    land_cover: np.ndarray | None,
    dx_m: float,
    dy_m: float,
    shape: tuple[int, int],
) -> tuple[np.ndarray | None, np.ndarray | None, dict[str, Any]]:
    if u is None or v is None:
        return u, v, {}
    if dem_elevation_m is None and land_cover is None:
        return u, v, {}
    elevation = (
        _require_grid_field("dem_elevation_m", dem_elevation_m, shape)
        if dem_elevation_m is not None
        else np.zeros(shape, dtype=float)
    )
    roughness = (
        _land_cover_roughness(_require_grid_field("land_cover", land_cover, shape))
        if land_cover is not None
        else np.full(shape, REFERENCE_ROUGHNESS_M, dtype=float)
    )
    corrected_u, corrected_v, metadata = _diagnostic_wind_adjustment(
        u,
        v,
        elevation,
        roughness,
        dx_m=dx_m,
        dy_m=dy_m,
    )
    return corrected_u, corrected_v, {f"diagnostic_10m_{key}": value for key, value in metadata.items()}


def _saturation_vapor_pressure_pa(temperature_c: np.ndarray) -> np.ndarray:
    tc = np.asarray(temperature_c, dtype=float)
    return 611.2 * np.exp((17.67 * tc) / np.maximum(tc + 243.5, 1.0e-6))


def _apply_thermodynamic_downscaling(
    temperature_2m_c: np.ndarray | None,
    relative_humidity_2m: np.ndarray | None,
    *,
    dem_elevation_m: np.ndarray | None,
    shape: tuple[int, int],
) -> tuple[np.ndarray | None, np.ndarray | None, dict[str, Any]]:
    metadata: dict[str, Any] = {
        "temperature_2m_downscaling": temperature_2m_c is not None,
        "relative_humidity_2m_downscaling": relative_humidity_2m is not None,
    }
    if temperature_2m_c is None:
        return temperature_2m_c, relative_humidity_2m, metadata
    temp = np.asarray(temperature_2m_c, dtype=float)
    rh = None if relative_humidity_2m is None else np.clip(np.asarray(relative_humidity_2m, dtype=float), 0.0, 1.0)
    if dem_elevation_m is None:
        if rh is not None:
            rh = np.clip(rh, 0.0, 1.0)
        metadata["temperature_2m_uses_dem_elevation_m"] = False
        return temp, rh, metadata

    elevation = _require_grid_field("dem_elevation_m", dem_elevation_m, shape)
    elevation_delta = elevation - float(np.nanmean(elevation))
    correction = _expand_to_field(-TEMPERATURE_LAPSE_RATE_C_PER_M * elevation_delta, temp.ndim)
    corrected_temp = temp + correction
    metadata.update(
        {
            "temperature_2m_uses_dem_elevation_m": True,
            "temperature_2m_lapse_rate_c_per_m": TEMPERATURE_LAPSE_RATE_C_PER_M,
            "temperature_2m_max_abs_dem_correction_c": float(np.nanmax(np.abs(correction))),
        }
    )
    if rh is None:
        return corrected_temp, rh, metadata

    vapor_pressure = rh * _saturation_vapor_pressure_pa(temp)
    corrected_rh = np.clip(vapor_pressure / np.maximum(_saturation_vapor_pressure_pa(corrected_temp), 1.0e-12), 0.0, 1.0)
    metadata["relative_humidity_2m_adjusted_for_temperature_lapse"] = True
    return corrected_temp, corrected_rh, metadata


def _station_value(station: Any, name: str) -> float | None:
    if isinstance(station, dict):
        value = station.get(name)
    else:
        value = getattr(station, name, None)
    if value is None:
        return None
    return float(value)


def _apply_station_measurement_improvement(
    u: np.ndarray,
    v: np.ndarray,
    precipitation_rate: np.ndarray,
    *,
    stations: list[Any] | None,
    dst_x: np.ndarray,
    dst_y: np.ndarray,
    power: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    if not stations:
        LOGGER.info("SpritzMet: station measurement improvement disabled")
        return u, v, precipitation_rate, {"station_measurement_improvement": False}

    LOGGER.info("SpritzMet: applying station measurement improvement stations=%s", len(stations))
    u4 = _as_wind_4d("u", u)
    v4 = _as_wind_4d("v", v)
    p3 = _as_precipitation_3d(precipitation_rate, u4.shape[0], u4.shape[-2:])
    correction_u = np.zeros(u4.shape[-2:], dtype=float)
    correction_v = np.zeros_like(correction_u)
    correction_p = np.zeros_like(correction_u)
    weights_u = np.zeros_like(correction_u)
    weights_v = np.zeros_like(correction_u)
    weights_p = np.zeros_like(correction_u)

    for station in stations:
        sx = _station_value(station, "x")
        sy = _station_value(station, "y")
        if sx is None or sy is None:
            continue
        dist = np.hypot(dst_x - sx, dst_y - sy)
        w = 1.0 / np.maximum(dist, 1.0) ** power
        ws = _station_value(station, "wind_speed")
        wd = _station_value(station, "wind_dir")
        if ws is not None and wd is not None:
            su, sv = wind_components(ws, wd)
            nearest = np.unravel_index(int(np.argmin(dist)), dist.shape)
            correction_u += w * (su - float(u4[0, 0, nearest[0], nearest[1]]))
            correction_v += w * (sv - float(v4[0, 0, nearest[0], nearest[1]]))
            weights_u += w
            weights_v += w
        sp = _station_value(station, "precipitation_rate")
        if sp is not None:
            nearest = np.unravel_index(int(np.argmin(dist)), dist.shape)
            correction_p += w * (sp - float(p3[0, nearest[0], nearest[1]]))
            weights_p += w

    du = np.divide(correction_u, weights_u, out=np.zeros_like(correction_u), where=weights_u > 0)
    dv = np.divide(correction_v, weights_v, out=np.zeros_like(correction_v), where=weights_v > 0)
    dp = np.divide(correction_p, weights_p, out=np.zeros_like(correction_p), where=weights_p > 0)
    return (
        u4 + du[np.newaxis, np.newaxis, :, :],
        v4 + dv[np.newaxis, np.newaxis, :, :],
        np.clip(p3 + dp[np.newaxis, :, :], 0.0, None),
        {"station_measurement_improvement": True, "station_measurement_count": len(stations)},
    )


def _standardized(values: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    spread = float(np.nanstd(arr))
    if spread <= 1.0e-12:
        return np.zeros_like(arr, dtype=float)
    return (arr - float(np.nanmean(arr))) / spread


def _neighbor_mean_2d(field: np.ndarray) -> np.ndarray:
    padded = np.pad(np.asarray(field, dtype=float), 1, mode="edge")
    return (
        padded[:-2, 1:-1]
        + padded[2:, 1:-1]
        + padded[1:-1, :-2]
        + padded[1:-1, 2:]
        + 4.0 * padded[1:-1, 1:-1]
    ) / 8.0


def _bounded_mean_preserving_update(base: np.ndarray, proposal: np.ndarray, max_relative: float) -> np.ndarray:
    original = np.asarray(base, dtype=float)
    updated = np.asarray(proposal, dtype=float)
    original_mean = float(np.nanmean(original))
    updated = updated - float(np.nanmean(updated)) + original_mean
    limit = max(max(abs(original_mean), float(np.nanstd(original))), 1.0)
    return np.clip(updated, original - max_relative * limit, original + max_relative * limit)


def _terrain_feature(
    shape: tuple[int, int],
    dem_elevation_m: np.ndarray | None,
    land_cover: np.ndarray | None,
) -> np.ndarray:
    feature = np.zeros(shape, dtype=float)
    if dem_elevation_m is not None:
        elevation = _require_grid_field("dem_elevation_m", dem_elevation_m, shape)
        gy, gx = np.gradient(elevation)
        feature += 0.7 * _standardized(elevation) + 0.3 * _standardized(np.hypot(gx, gy))
    if land_cover is not None:
        roughness = _land_cover_roughness(_require_grid_field("land_cover", land_cover, shape))
        feature += 0.4 * _standardized(np.log(np.maximum(roughness, MIN_ROUGHNESS_M)))
    if not np.any(feature):
        yy, xx = np.indices(shape, dtype=float)
        feature = _standardized((xx - float(np.mean(xx))) * (yy - float(np.mean(yy))))
    return _standardized(feature)


def _apply_ai_feature_downscaling(
    u: np.ndarray,
    v: np.ndarray,
    precipitation_rate: np.ndarray,
    *,
    dem_elevation_m: np.ndarray | None,
    land_cover: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    """Apply an in-package clean-room feature residual downscaler.

    The kernel behaves like a tiny deterministic inference model: each local
    slice is transformed through normalized high-frequency meteorological
    residuals and static terrain/roughness features, then bounded and shifted to
    preserve the slice mean. It is intentionally dependency-free and does not
    embed third-party weights or parameter tables.
    """
    u4 = _as_wind_4d("u", u)
    v4 = _as_wind_4d("v", v)
    p3 = _as_precipitation_3d(precipitation_rate, u4.shape[0], u4.shape[-2:])
    feature = _terrain_feature(u4.shape[-2:], dem_elevation_m, land_cover)
    uu = np.empty_like(u4)
    vv = np.empty_like(v4)
    for index in np.ndindex(u4.shape[:-2]):
        speed_scale = max(float(np.nanstd(np.hypot(u4[index], v4[index]))), 0.05)
        for source, target in ((u4, uu), (v4, vv)):
            base = source[index]
            detail = base - _neighbor_mean_2d(base)
            proposal = base + AI_DETAIL_GAIN * detail + AI_TERRAIN_GAIN * speed_scale * feature
            target[index] = _bounded_mean_preserving_update(base, proposal, AI_MAX_RELATIVE_ADJUSTMENT)
    pp = np.empty_like(p3)
    for index in np.ndindex(p3.shape[:-2]):
        base = p3[index]
        detail = base - _neighbor_mean_2d(base)
        proposal = base + AI_DETAIL_GAIN * detail + AI_TERRAIN_GAIN * max(float(np.nanstd(base)), 0.02) * feature
        pp[index] = np.clip(_bounded_mean_preserving_update(base, proposal, AI_MAX_RELATIVE_ADJUSTMENT), 0.0, None)
    return uu, vv, pp, {
        "model_status": "applied_builtin",
        "model_family": "clean_room_feature_residual_ai",
        "model_training_data": "none_runtime_deterministic_features",
    }


def _diffuse_2d(field: np.ndarray, terrain_edge: np.ndarray) -> np.ndarray:
    base = np.asarray(field, dtype=float)
    smoothed = base.copy()
    conductance = np.exp(-DIFFUSION_TERRAIN_EDGE_SCALE * np.abs(terrain_edge))
    for _ in range(DIFFUSION_STEPS):
        padded = np.pad(smoothed, 1, mode="edge")
        laplacian = (
            padded[:-2, 1:-1]
            + padded[2:, 1:-1]
            + padded[1:-1, :-2]
            + padded[1:-1, 2:]
            - 4.0 * padded[1:-1, 1:-1]
        )
        smoothed = smoothed + DIFFUSION_RATE * conductance * laplacian
    detail = base - _neighbor_mean_2d(base)
    return _bounded_mean_preserving_update(base, smoothed + DIFFUSION_DETAIL_REINJECTION * detail, 0.15)


def _apply_diffusion_downscaling(
    u: np.ndarray,
    v: np.ndarray,
    precipitation_rate: np.ndarray,
    *,
    dem_elevation_m: np.ndarray | None,
    land_cover: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    """Apply deterministic terrain-conditioned diffusion refinement."""
    u4 = _as_wind_4d("u", u)
    v4 = _as_wind_4d("v", v)
    p3 = _as_precipitation_3d(precipitation_rate, u4.shape[0], u4.shape[-2:])
    terrain_edge = _terrain_feature(u4.shape[-2:], dem_elevation_m, land_cover)
    uu = np.empty_like(u4)
    vv = np.empty_like(v4)
    for index in np.ndindex(u4.shape[:-2]):
        uu[index] = _diffuse_2d(u4[index], terrain_edge)
        vv[index] = _diffuse_2d(v4[index], terrain_edge)
    pp = np.empty_like(p3)
    for index in np.ndindex(p3.shape[:-2]):
        pp[index] = np.clip(_diffuse_2d(p3[index], terrain_edge), 0.0, None)
    return uu, vv, pp, {
        "model_status": "applied_builtin",
        "model_family": "clean_room_anisotropic_diffusion",
        "diffusion_steps": DIFFUSION_STEPS,
    }


def _apply_optional_model_downscaling(
    method: str,
    u: np.ndarray,
    v: np.ndarray,
    precipitation_rate: np.ndarray,
    *,
    dem_elevation_m: np.ndarray | None,
    land_cover: np.ndarray | None,
    ai_model: DownscalingModel | None,
    diffusion_model: DownscalingModel | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    metadata: dict[str, Any] = {"downscaling_mode": method}
    if method == "deterministic":
        LOGGER.info("SpritzMet: optional model downscaling disabled; using deterministic mode")
        return u, v, precipitation_rate, metadata
    model = ai_model if method == "ai" else diffusion_model
    metadata["model_supplied"] = model is not None
    if model is None:
        LOGGER.info("SpritzMet: applying built-in %s downscaling model", method)
        if method == "ai":
            uu, vv, pp, model_metadata = _apply_ai_feature_downscaling(
                u,
                v,
                precipitation_rate,
                dem_elevation_m=dem_elevation_m,
                land_cover=land_cover,
            )
        else:
            uu, vv, pp, model_metadata = _apply_diffusion_downscaling(
                u,
                v,
                precipitation_rate,
                dem_elevation_m=dem_elevation_m,
                land_cover=land_cover,
            )
        metadata.update(model_metadata)
        return uu, vv, pp, metadata
    LOGGER.info("SpritzMet: applying %s downscaling model", method)
    result = model(
        {
            "u": _as_wind_4d("u", u),
            "v": _as_wind_4d("v", v),
            "precipitation_rate": precipitation_rate,
            "dem_elevation_m": np.asarray(dem_elevation_m, dtype=float) if dem_elevation_m is not None else None,
            "land_cover": np.asarray(land_cover, dtype=float) if land_cover is not None else None,
        }
    )
    uu = _as_wind_4d("model u", np.asarray(result.get("u", u), dtype=float))
    vv = _as_wind_4d("model v", np.asarray(result.get("v", v), dtype=float))
    pp = _as_precipitation_3d(
        np.asarray(result.get("precipitation_rate", precipitation_rate), dtype=float),
        uu.shape[0],
        uu.shape[-2:],
    )
    if vv.shape != uu.shape:
        raise ValueError(f"model v shape {vv.shape} must match model u shape {uu.shape}")
    metadata["model_status"] = "applied"
    return uu, vv, pp, metadata


def _netcdf_attribute_value(value: Any) -> str | int | float:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float, str)):
        return value
    return str(value)


def terrain_downscaling_inputs_from_rasters(
    *,
    center_lat: float,
    center_lon: float,
    nx: int,
    ny: int,
    dx_m: float,
    dy_m: float,
    dem_path: str | Path | None = None,
    land_cover_path: str | Path | None = None,
    allow_outside_raster: bool = False,
) -> tuple[np.ndarray | None, np.ndarray | None, dict[str, Any]]:
    """Read optional DEM and land-cover rasters on the exact SpritzMet grid.

    DEM values are continuous and are bilinearly resampled. Land-cover values
    are categorical labels and are sampled with nearest-neighbor logic.
    GeoTIFF/COG input is supported through the optional `rasterio` dependency
    used by the terrain package.
    """
    metadata: dict[str, Any] = {}
    if dem_path is None and land_cover_path is None:
        LOGGER.info("SpritzMet: no DEM or land-cover rasters requested")
        return None, None, metadata

    from sprtz.terrain.providers.base import RasterRequest
    from sprtz.terrain.providers.local import LocalRasterProvider
    from sprtz.terrain.regrid import DomainDefinition, build_target_grid, resample_dem, resample_land_cover

    domain = DomainDefinition(
        center_lat=center_lat,
        center_lon=center_lon,
        nx=nx,
        ny=ny,
        dx_m=dx_m,
        dy_m=dy_m,
    )
    grid = build_target_grid(domain)
    LOGGER.info(
        "SpritzMet: preparing terrain inputs center=(%.6f, %.6f) grid=%sx%s spacing=%.3fx%.3f m",
        center_lat,
        center_lon,
        nx,
        ny,
        dx_m,
        dy_m,
    )
    dem = None
    land_cover = None
    if dem_path is not None:
        LOGGER.info("SpritzMet: reading DEM raster %s", dem_path)
        raster = LocalRasterProvider(dem_path, "dem", dataset="spritzmet-dem").fetch(
            RasterRequest("dem", domain, ".")
        )
        LOGGER.info("SpritzMet: resampling DEM raster to local grid")
        dem = resample_dem(raster, grid, allow_outside=allow_outside_raster)
        metadata.update(
            {
                "dem_source": raster.source,
                "dem_dataset": raster.dataset,
                "dem_crs": raster.crs,
                "dem_resampling": "bilinear",
                "dem_source_coverage": "edge_clamped" if allow_outside_raster else "complete",
            }
        )
    if land_cover_path is not None:
        LOGGER.info("SpritzMet: reading land-cover raster %s", land_cover_path)
        raster = LocalRasterProvider(land_cover_path, "landcover", dataset="spritzmet-land-cover").fetch(
            RasterRequest("landcover", domain, ".")
        )
        LOGGER.info("SpritzMet: resampling land-cover raster to local grid")
        land_cover = resample_land_cover(raster, grid, allow_outside=allow_outside_raster)
        metadata.update(
            {
                "land_cover_source": raster.source,
                "land_cover_dataset": raster.dataset,
                "land_cover_crs": raster.crs,
                "land_cover_resampling": "nearest",
                "land_cover_source_coverage": "edge_clamped" if allow_outside_raster else "complete",
            }
        )
    return dem, land_cover, metadata


def downscale_wrf_to_local_grid(
    wrf: WRFWindField,
    *,
    center_lat: float,
    center_lon: float,
    nx: int = 101,
    ny: int = 101,
    dx_m: float = 100.0,
    dy_m: float = 100.0,
    power: float = 2.0,
    neighbours: int = 8,
    dem_elevation_m: np.ndarray | None = None,
    land_cover: np.ndarray | None = None,
    terrain_input_metadata: dict[str, Any] | None = None,
    downscaling_mode: str = "deterministic",
    station_measurements: list[Any] | None = None,
    ai_model: DownscalingModel | None = None,
    diffusion_model: DownscalingModel | None = None,
    parallel: str = "serial",
    physics_options: dict[str, Any] | None = None,
) -> LocalMeteorology:
    """Downscale SpritzWRF near-surface fields to a local SpritzMet grid.

    When aligned DEM elevation and land-cover arrays are supplied, SpritzMet
    defaults to a deterministic clean-room diagnostic adjustment that uses both
    DEM and land-cover information. Optional ``ai`` and ``diffusion`` modes run
    built-in clean-room NumPy refinements unless callers supply model callables.
    All modes can be improved with weather-station residual measurements.
    Additional physics operators are disabled unless ``physics_options`` is
    supplied. Supported wind keys are ``stability`` and ``mass_consistency``.
    """
    mode = downscaling_mode.lower().replace("_", "-")
    mode = {"deterministic": "deterministic", "ai": "ai", "ai-based": "ai", "diffusion": "diffusion", "diffusion-model": "diffusion"}.get(mode, mode)
    if mode not in {"deterministic", "ai", "diffusion"}:
        raise ValueError("downscaling_mode must be one of: deterministic, ai, diffusion")
    if nx < 2 or ny < 2:
        raise ValueError("nx and ny must be at least 2")
    if dx_m <= 0 or dy_m <= 0:
        raise ValueError("dx_m and dy_m must be positive")
    ctx = get_mpi_context(parallel)
    LOGGER.info(
        "SpritzMet: downscaling WRF source=%s mode=%s target_grid=%sx%s spacing=%.3fx%.3f m parallel=%s",
        wrf.source_path,
        mode,
        nx,
        ny,
        dx_m,
        dy_m,
        "mpi" if ctx.enabled else "serial",
    )
    xx, yy, dst_lat, dst_lon = local_grid_latlon(center_lat, center_lon, nx, ny, dx_m, dy_m)
    row_range = ctx.partition(ny) if ctx.enabled else range(ny)
    row_start = row_range.start
    row_stop = row_range.stop
    local_xx = xx[row_start:row_stop, :]
    local_yy = yy[row_start:row_stop, :]
    local_dst_lat = dst_lat[row_start:row_stop, :]
    local_dst_lon = dst_lon[row_start:row_stop, :]
    local_dem = dem_elevation_m[row_start:row_stop, :] if dem_elevation_m is not None else None
    local_land_cover = land_cover[row_start:row_stop, :] if land_cover is not None else None
    LOGGER.info("SpritzMet: local latitude/longitude grid ready")
    idw_plan = _local_projected_idw_plan(
        wrf.latitude,
        wrf.longitude,
        local_xx,
        local_yy,
        center_lat=center_lat,
        center_lon=center_lon,
        power=power,
        neighbours=neighbours,
    )
    LOGGER.info("SpritzMet: downscaling eastward wind shape=%s", np.asarray(wrf.u).shape)
    u = _downscale_spatial_stack(
        wrf.latitude,
        wrf.longitude,
        wrf.u,
        local_dst_lat,
        local_dst_lon,
        power=power,
        neighbours=neighbours,
        field_name="eastward_wind",
        metadata=wrf.metadata,
        idw_plan=idw_plan,
    )
    LOGGER.info("SpritzMet: downscaling northward wind shape=%s", np.asarray(wrf.v).shape)
    v = _downscale_spatial_stack(
        wrf.latitude,
        wrf.longitude,
        wrf.v,
        local_dst_lat,
        local_dst_lon,
        power=power,
        neighbours=neighbours,
        field_name="northward_wind",
        metadata=wrf.metadata,
        idw_plan=idw_plan,
    )
    if wrf.precipitation_rate is None:
        LOGGER.info("SpritzMet: WRF precipitation unavailable; using zero precipitation field")
        precipitation_rate = np.zeros((_wind_time_count(u), *local_dst_lat.shape), dtype=float)
    else:
        LOGGER.info("SpritzMet: downscaling precipitation shape=%s", np.asarray(wrf.precipitation_rate).shape)
        precipitation_rate = _downscale_spatial_stack(
            wrf.latitude,
            wrf.longitude,
            wrf.precipitation_rate,
            local_dst_lat,
            local_dst_lon,
            power=power,
            neighbours=neighbours,
            field_name="precipitation_rate",
            metadata=wrf.metadata,
            idw_plan=idw_plan,
        )
    u10m = None
    v10m = None
    if wrf.u10m is not None and wrf.v10m is not None:
        LOGGER.info("SpritzMet: downscaling diagnostic 10 m wind shape=%s", np.asarray(wrf.u10m).shape)
        u10m = _downscale_spatial_stack(
            wrf.latitude,
            wrf.longitude,
            wrf.u10m,
            local_dst_lat,
            local_dst_lon,
            power=power,
            neighbours=neighbours,
            field_name="U10M",
            metadata=wrf.metadata,
            idw_plan=idw_plan,
        )
        v10m = _downscale_spatial_stack(
            wrf.latitude,
            wrf.longitude,
            wrf.v10m,
            local_dst_lat,
            local_dst_lon,
            power=power,
            neighbours=neighbours,
            field_name="V10M",
            metadata=wrf.metadata,
            idw_plan=idw_plan,
        )
    temperature_2m_c = None
    if wrf.temperature_2m_c is not None:
        LOGGER.info("SpritzMet: downscaling 2 m temperature shape=%s", np.asarray(wrf.temperature_2m_c).shape)
        temperature_2m_c = _downscale_spatial_stack(
            wrf.latitude,
            wrf.longitude,
            wrf.temperature_2m_c,
            local_dst_lat,
            local_dst_lon,
            power=power,
            neighbours=neighbours,
            field_name="temperature_2m_c",
            metadata=wrf.metadata,
            idw_plan=idw_plan,
        )
    relative_humidity_2m = None
    if wrf.relative_humidity_2m is not None:
        LOGGER.info("SpritzMet: downscaling 2 m relative humidity shape=%s", np.asarray(wrf.relative_humidity_2m).shape)
        relative_humidity_2m = _downscale_spatial_stack(
            wrf.latitude,
            wrf.longitude,
            wrf.relative_humidity_2m,
            local_dst_lat,
            local_dst_lon,
            power=power,
            neighbours=neighbours,
            field_name="relative_humidity_2m",
            metadata=wrf.metadata,
            idw_plan=idw_plan,
        )
    if ctx.enabled:
        # MPI row decomposition covers the IDW interpolation only.  Rank 0
        # gathers the interpolated rows and applies every terrain, physics and
        # station operator to the full grid, because slopes, smoothing and the
        # mass-consistency solver couple neighbouring rows; running them on
        # row slabs would make MPI results differ from serial ones.
        LOGGER.debug("SpritzMet: rank %s gathering interpolated rows [%s:%s)", ctx.rank, row_start, row_stop)
        pieces = ctx.gather((row_start, u, v, precipitation_rate, u10m, v10m, temperature_2m_c, relative_humidity_2m))
        if not ctx.is_root:
            return LocalMeteorology(
                local_xx,
                local_yy,
                local_dst_lat,
                local_dst_lon,
                u,
                v,
                precipitation_rate,
                center_lat,
                center_lon,
                dx_m,
                dy_m,
                str(wrf.source_path),
                downscaling_metadata={
                    "parallel": "mpi-domain",
                    "parallel_rank_partial": True,
                    "parallel_row_start": row_start,
                    "parallel_row_stop": row_stop,
                },
            )
        assert pieces is not None
        ordered = sorted(pieces, key=lambda piece: piece[0])

        def _rows(position: int) -> np.ndarray | None:
            parts = [piece[position] for piece in ordered]
            if any(part is None for part in parts):
                return None
            return np.concatenate([np.asarray(part) for part in parts], axis=-2)

        u, v, precipitation_rate = _rows(1), _rows(2), _rows(3)
        u10m, v10m = _rows(4), _rows(5)
        temperature_2m_c, relative_humidity_2m = _rows(6), _rows(7)
        row_start, row_stop = 0, ny
        local_xx, local_yy, local_dst_lat, local_dst_lon = xx, yy, dst_lat, dst_lon
        local_dem, local_land_cover = dem_elevation_m, land_cover
    u, v, precipitation_rate, downscaling_metadata = _apply_surface_downscaling(
        u,
        v,
        precipitation_rate,
        dem_elevation_m=local_dem,
        land_cover=local_land_cover,
        dx_m=dx_m,
        dy_m=dy_m,
    )
    u10m, v10m, diagnostic_10m_surface_metadata = _apply_surface_wind_downscaling(
        u10m,
        v10m,
        dem_elevation_m=local_dem,
        land_cover=local_land_cover,
        dx_m=dx_m,
        dy_m=dy_m,
        shape=local_dst_lat.shape,
    )
    temperature_2m_c, relative_humidity_2m, thermodynamic_metadata = _apply_thermodynamic_downscaling(
        temperature_2m_c,
        relative_humidity_2m,
        dem_elevation_m=local_dem,
        shape=local_dst_lat.shape,
    )
    u, v, precipitation_rate, optional_metadata = _apply_optional_model_downscaling(
        mode,
        u,
        v,
        precipitation_rate,
        dem_elevation_m=local_dem,
        land_cover=local_land_cover,
        ai_model=ai_model,
        diffusion_model=diffusion_model,
    )
    station_metadata: dict[str, Any]
    u, v, precipitation_rate, station_metadata = _apply_station_measurement_improvement(
        u,
        v,
        precipitation_rate,
        stations=station_measurements,
        dst_x=local_xx,
        dst_y=local_yy,
        power=power,
    )
    u = _as_wind_4d("u", u)
    v = _as_wind_4d("v", v)
    if v.shape != u.shape:
        raise ValueError(f"v shape {v.shape} must match u shape {u.shape}")
    physics_metadata: dict[str, Any] = {"physics_operators_enabled": False}
    if physics_options:
        unknown = set(physics_options) - {"wind"}
        if unknown:
            raise ValueError(f"unsupported physics_options keys: {', '.join(sorted(unknown))}")
        wind_options = physics_options.get("wind")
        if wind_options:
            u, v, physics_metadata = apply_wind_operators(
                u,
                v,
                dx_m=dx_m,
                dy_m=dy_m,
                options=dict(wind_options),
            )
            physics_metadata["physics_operators_enabled"] = True
    precipitation_rate = _as_precipitation_3d(precipitation_rate, u.shape[0], u.shape[-2:])
    if u10m is not None and v10m is not None:
        u10m = _as_precipitation_3d(u10m, u.shape[0], u.shape[-2:])
        v10m = _as_precipitation_3d(v10m, u.shape[0], u.shape[-2:])
    temperature_2m_c = _as_surface_scalar_3d("temperature_2m_c", temperature_2m_c, u.shape[0], u.shape[-2:])
    relative_humidity_2m = _as_surface_scalar_3d("relative_humidity_2m", relative_humidity_2m, u.shape[0], u.shape[-2:])
    level_meters = _validated_level_meters(wrf.metadata, u.shape[1])
    level_kind = str((wrf.metadata or {}).get("level_meters_kind", "height_above_ground"))
    u, v, vertical_profile_metadata = _apply_physical_wind_profile_constraint(
        u,
        v,
        u10m,
        v10m,
        level_meters=level_meters,
        level_kind=level_kind,
        dem_elevation_m=local_dem,
        land_cover=local_land_cover,
    )
    reference_height_m, anchor_mask, reference_domain, reference_assumption = _diagnostic_10m_reference_height(
        level_kind=level_kind,
        dem_elevation_m=local_dem,
        land_cover=local_land_cover,
        shape=u.shape[-2:],
    )
    u, v, diagnostic_reference_metadata = _anchor_10m_level_to_diagnostic_wind(
        u,
        v,
        u10m,
        v10m,
        level_meters,
        reference_height_m,
        anchor_mask,
        domain=reference_domain,
        assumption=reference_assumption,
    )
    u, v, below_ground_metadata = _mask_wind_below_ground(
        u,
        v,
        level_meters=level_meters,
        level_kind=level_kind,
        dem_elevation_m=local_dem,
    )
    downscaling_metadata = {
        **downscaling_metadata,
        **optional_metadata,
        **station_metadata,
        **vertical_profile_metadata,
        **diagnostic_reference_metadata,
        **below_ground_metadata,
        **diagnostic_10m_surface_metadata,
        **thermodynamic_metadata,
        **physics_metadata,
        "wind_dimensions": "time,z,y,x",
        "precipitation_dimensions": "time,y,x",
        "spatial_interpolation": "inverse_distance_weighting",
        "spatial_interpolation_coordinates": "local_projected_meters",
        "spatial_interpolation_plan_reused": True,
        "spatial_interpolation_neighbours": int(min(neighbours, np.asarray(wrf.latitude).size)),
        "spatial_interpolation_power": float(power),
        **({"diagnostic_10m_wind_dimensions": "time,y,x"} if u10m is not None and v10m is not None else {}),
        **({"temperature_2m_dimensions": "time,y,x"} if temperature_2m_c is not None else {}),
        **({"relative_humidity_2m_dimensions": "time,y,x", "relative_humidity_2m_units": "1"} if relative_humidity_2m is not None else {}),
        "parallel": "mpi-domain" if ctx.enabled else "serial",
        "parallel_row_start": row_start,
        "parallel_row_stop": row_stop,
    }
    if level_meters is not None:
        downscaling_metadata["level_meters"] = level_meters
        downscaling_metadata["level_meters_kind"] = level_kind
        downscaling_metadata["level_meters_source"] = (
            wrf.metadata or {}
        ).get("level_meters_source", "spritzwrf")
        for key in ("vertical_level_remapping", "vertical_level_extrapolation"):
            if wrf.metadata and key in wrf.metadata:
                downscaling_metadata[key] = wrf.metadata[key]
    if terrain_input_metadata:
        downscaling_metadata = {**downscaling_metadata, **terrain_input_metadata}
    LOGGER.info(
        "SpritzMet: downscaling complete wind_shape=%s precipitation_shape=%s",
        u.shape,
        precipitation_rate.shape,
    )
    valid_datetime = None
    valid_datetimes = None
    if wrf.metadata:
        valid_datetime = str(wrf.metadata.get("time_datetime", "") or "") or None
        raw_datetimes = wrf.metadata.get("time_datetimes")
        if isinstance(raw_datetimes, list):
            valid_datetimes = [str(value) for value in raw_datetimes]
    return LocalMeteorology(
        xx,
        yy,
        dst_lat,
        dst_lon,
        u,
        v,
        precipitation_rate,
        center_lat,
        center_lon,
        dx_m,
        dy_m,
        str(wrf.source_path),
        valid_datetime_utc=valid_datetime,
        valid_datetimes_utc=valid_datetimes,
        downscaling_metadata=downscaling_metadata,
        u10m=u10m,
        v10m=v10m,
        temperature_2m_c=temperature_2m_c,
        relative_humidity_2m=relative_humidity_2m,
    )


DEFAULT_NETCDF_DEFLATE_LEVEL = 4
# Largest horizontal map (bytes) stored as one HDF5 chunk; bigger grids keep
# the library default chunking (HDF5 chunks must stay below 4 GiB).
MAX_MAP_CHUNK_BYTES = 256 * 1024 * 1024


def validate_deflate_level(level: int) -> int:
    """Return a zlib level in 0..9 (0 disables compression)."""
    value = int(level)
    if not 0 <= value <= 9:
        raise ValueError("netcdf deflate level must be an integer in 0..9 (0 disables compression)")
    return value


def map_chunks(dims: tuple[str, ...], sizes: dict[str, int]) -> tuple[int, ...] | None:
    """One HDF5 chunk per horizontal (y, x) map for time/level-indexed fields.

    Plotting and downstream models read one time/level map at a time; map
    chunks decompress only that map.  The C++ writer uses the same rule.
    """
    if len(dims) < 3 or dims[-2:] != ("y", "x"):
        return None
    ny, nx = max(1, sizes[dims[-2]]), max(1, sizes[dims[-1]])
    if ny * nx * 8 > MAX_MAP_CHUNK_BYTES:
        return None
    return (*([1] * (len(dims) - 2)), ny, nx)


def write_local_meteorology(
    path: str | Path,
    met: LocalMeteorology,
    *,
    prefer_netcdf: bool = True,
    deflate_level: int = DEFAULT_NETCDF_DEFLATE_LEVEL,
) -> str:
    """Write a SpritzMet local meteorology product as NetCDF-CF or JSON fallback.

    ``deflate_level`` is the zlib level of every NetCDF variable (0 disables
    compression).  Downscaled wind is close to incompressible (about 0.77 of
    its raw size at level 4), so level 0 writes large products tens of
    times faster at the cost of larger files.
    """
    deflate_level = validate_deflate_level(deflate_level)
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    if prefer_netcdf and netcdf_available():
        from netCDF4 import Dataset  # type: ignore

        # Write to a temporary file and rename (as sprtzpp does) so a failed
        # checkpoint never corrupts the previously persisted product.
        tmp = out.with_name(out.name + ".tmp")
        try:
            _write_local_meteorology_netcdf(Dataset, tmp, met, deflate_level)
            os.replace(tmp, out)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
        return "NetCDF-CF"
    LOGGER.info("SpritzMet: writing JSON local meteorology path=%s", out)
    write_json(out, met.to_payload())
    return "json"



def append_local_meteorology(path: str | Path, met: LocalMeteorology, *, start: int, source: str | None = None) -> bool:
    """Append time frames to a SpritzMet NetCDF-CF product in place.

    ``met`` holds only the new frames and ``start`` is the number of frames
    already in the file.  Checkpointed workflows use this so the total I/O is
    O(frames) instead of rewriting the whole product at every checkpoint.
    The appended values, time coordinate and ``source`` attribute are
    identical to a full :func:`write_local_meteorology` of all frames.

    Returns ``False`` without modifying the file when appending is not
    possible (no netCDF4, missing file, fixed-size time, mismatched grid,
    variables or time convention); the caller then rewrites the product.
    """
    if not netcdf_available():
        return False
    out = Path(path)
    if not out.exists():
        return False
    from netCDF4 import Dataset  # type: ignore

    u4, _v4 = met.wind_4d
    ntime, nz, ny, nx = u4.shape
    variables = [item for item in _local_meteorology_variables(met) if item[2][0] == "time"]
    datetimes = [parse_utc_datetime(iso_utc(value)) for value in (met.valid_datetimes_utc or [])]
    with Dataset(out, "a") as ds:
        # Step 1: validate everything before touching the file.
        time_dim = ds.dimensions.get("time")
        if time_dim is None or not time_dim.isunlimited() or len(time_dim) != start:
            return False
        if tuple(len(ds.dimensions[name]) for name in ("z", "y", "x")) != (nz, ny, nx):
            return False
        file_fields = {
            name for name, var in ds.variables.items()
            if var.dimensions[:1] == ("time",) and name not in ("time", "time_datetime")
        }
        if file_fields != {name for name, *_rest in variables} or "valid_datetime_utc" in ds.ncattrs():
            return False
        has_datetimes = "time_datetime" in ds.variables
        if has_datetimes != bool(datetimes) or (datetimes and (len(datetimes) != ntime or None in datetimes)):
            return False
        # Step 2: time coordinate, relative to the first stored datetime as in
        # write_cf_time_coordinate.
        stop = start + ntime
        if has_datetimes:
            base = parse_utc_datetime(str(ds.variables["time_datetime"][0]))
            if base is None:
                return False
            ds.variables["time"][start:stop] = np.asarray(
                [(value - base).total_seconds() for value in datetimes], dtype=float
            )
            ds.variables["time_datetime"][start:stop] = np.asarray(
                [value.isoformat(timespec="seconds").replace("+00:00", "Z") for value in datetimes], dtype=object
            )
        else:
            ds.variables["time"][start:stop] = np.arange(start, stop, dtype=float)
        # Step 3: data slabs and the cumulative source attribute.
        for name, values, _dims, _units, _long_name in variables:
            ds.variables[name][start:stop] = np.asarray(values, dtype=float)
        if source is not None:
            ds.source = source
    LOGGER.info("SpritzMet: appended %d time frame(s) to %s (now %d)", ntime, out, stop)
    return True


def _local_meteorology_variables(met: LocalMeteorology) -> list[tuple[str, Any, tuple[str, ...], str, str]]:
    """Variables of the SpritzMet NetCDF-CF product: (name, values, dims, units, long_name)."""
    u4, v4 = met.wind_4d
    precipitation3 = met.precipitation_3d
    wind_10m = met.wind_10m_3d
    temperature_2m = met.temperature_2m_3d
    relative_humidity_2m = met.relative_humidity_2m_3d
    variables = [
        ("x", met.x[0], ("x",), "m", "local projection x coordinate"),
        ("y", met.y[:, 0], ("y",), "m", "local projection y coordinate"),
        ("latitude", met.latitude, ("y", "x"), "degrees_north", "latitude"),
        ("longitude", met.longitude, ("y", "x"), "degrees_east", "longitude"),
        ("eastward_wind", u4, ("time", "z", "y", "x"), "m s-1", "eastward wind"),
        ("northward_wind", v4, ("time", "z", "y", "x"), "m s-1", "northward wind"),
        (
            "precipitation_rate",
            precipitation3,
            ("time", "y", "x"),
            "mm h-1",
            "precipitation rate",
        ),
        ("wind_speed", met.wind_speed, ("time", "z", "y", "x"), "m s-1", "wind speed"),
        (
            "wind_from_direction",
            met.wind_from_direction,
            ("time", "z", "y", "x"),
            "degree",
            "wind direction from which blowing",
        ),
    ]
    if wind_10m is not None:
        u10m, v10m = wind_10m
        variables.extend(
            [
                ("U10M", u10m, ("time", "y", "x"), "m s-1", "diagnostic 10 m eastward wind"),
                ("V10M", v10m, ("time", "y", "x"), "m s-1", "diagnostic 10 m northward wind"),
                (
                    "wind_speed_10m",
                    met.wind_speed_10m,
                    ("time", "y", "x"),
                    "m s-1",
                    "diagnostic 10 m wind speed",
                ),
                (
                    "wind_from_direction_10m",
                    met.wind_from_direction_10m,
                    ("time", "y", "x"),
                    "degree",
                    "diagnostic 10 m wind direction from which blowing",
                ),
            ]
        )
    if temperature_2m is not None:
        variables.append(
            (
                "temperature_2m_c",
                temperature_2m,
                ("time", "y", "x"),
                "degree_Celsius",
                "2 m air temperature",
            )
        )
    if relative_humidity_2m is not None:
        variables.append(
            (
                "relative_humidity_2m",
                np.clip(relative_humidity_2m, 0.0, 1.0),
                ("time", "y", "x"),
                "1",
                "2 m relative humidity rate",
            )
        )
    return variables


def _write_local_meteorology_netcdf(Dataset: Any, out: Path, met: LocalMeteorology, deflate_level: int) -> None:
    with Dataset(out, "w") as ds:
        u4, v4 = met.wind_4d
        precipitation3 = met.precipitation_3d
        ntime, nz, ny, nx = u4.shape
        LOGGER.info(
            "SpritzMet: writing NetCDF-CF local meteorology path=%s wind_shape=%s precipitation_shape=%s",
            out,
            u4.shape,
            precipitation3.shape,
        )
        if precipitation3.shape != (ntime, ny, nx):
            raise ValueError(
                f"precipitation_rate shape {precipitation3.shape} must match wind time/y/x {(ntime, ny, nx)}"
            )
        # Unlimited time so checkpoints can append frames (append_local_meteorology).
        ds.createDimension("time", None)
        ds.createDimension("z", nz)
        ds.createDimension("y", ny)
        ds.createDimension("x", nx)
        ds.Conventions = "CF-1.8"
        ds.title = "Spritz SpritzMet high-resolution meteorology field"
        ds.history = "Created by SpritzWRF -> SpritzMet use case pipeline"
        ds.source = met.source
        ds.center_latitude = float(met.center_lat)
        ds.center_longitude = float(met.center_lon)
        for key, value in (met.downscaling_metadata or {}).items():
            setattr(ds, f"spritzmet_{key}", _netcdf_attribute_value(value))
        time_datetimes = [iso_utc(value) for value in (met.valid_datetimes_utc or [])]
        time_datetimes = [value for value in time_datetimes if value]
        if not time_datetimes and met.valid_datetime_utc:
            parsed = iso_utc(met.valid_datetime_utc) or str(met.valid_datetime_utc)
            ds.valid_datetime_utc = parsed
            time_datetimes = [parsed]
        write_cf_time_coordinate(ds, time_datetimes or None, ntime=ntime)
        z = ds.createVariable("z", "f8", ("z",))
        z_levels = met.z_levels_m
        if z_levels is None:
            z.long_name = "vertical level index"
            z.units = "1"
            z[:] = np.arange(nz, dtype=float)
        else:
            level_kind = str((met.downscaling_metadata or {}).get("level_meters_kind", "height_above_ground"))
            z.standard_name = "altitude" if level_kind == "height_above_sea_level" else "height"
            z.long_name = (
                "height above mean sea level"
                if level_kind == "height_above_sea_level"
                else "height above local ground"
            )
            z.units = "m"
            z[:] = np.asarray(z_levels, dtype=float)
        z.axis = "Z"
        z.positive = "up"
        variables = _local_meteorology_variables(met)
        dim_sizes = {"time": ntime, "z": nz, "y": ny, "x": nx}
        for name, values, dims, units, long_name in variables:
            var = ds.createVariable(
                name,
                "f8",
                dims,
                zlib=deflate_level > 0,
                complevel=max(deflate_level, 1),
                chunksizes=map_chunks(tuple(dims), dim_sizes),
            )
            var.long_name = long_name
            if name == "x":
                annotate_local_x(var)
                var.long_name = long_name
            elif name == "y":
                annotate_local_y(var)
                var.long_name = long_name
            elif name == "latitude":
                annotate_latitude(var)
            elif name == "longitude":
                annotate_longitude(var)
            else:
                var.units = units
                set_spatiotemporal_coordinates(var, dims)
            var[0 : ntime if dims[0] == "time" else None] = np.asarray(values, dtype=float)

def _calmet_record(handle: Any, payload: bytes, endian: str) -> None:
    marker = struct.pack(f"{endian}i", len(payload))
    handle.write(marker)
    handle.write(payload)
    handle.write(marker)


def _calmet_text_record(*values: str, width: int = 80) -> bytes:
    return b"".join(str(value)[:width].ljust(width).encode("ascii", "replace") for value in values)


def _calmet_i4_record(values: list[int], endian: str) -> bytes:
    return struct.pack(f"{endian}{len(values)}i", *values)


def _calmet_f4_record(values: np.ndarray, endian: str) -> bytes:
    arr = np.asarray(values, dtype=np.float32)
    arr = np.nan_to_num(arr, nan=CALMET_DAT_MISSING_VALUE, posinf=CALMET_DAT_MISSING_VALUE, neginf=CALMET_DAT_MISSING_VALUE)
    dtype = np.dtype(f"{endian}f4")
    return np.ascontiguousarray(arr.astype(dtype, copy=False)).tobytes(order="C")


def write_calmet_dat(
    path: str | Path,
    met: LocalMeteorology,
    *,
    title: str = "Sprtz SpritzMet CALMET.DAT export",
    endian: str = ">",
) -> str:
    """Write a clean-room CALMET.DAT-compatible binary meteorology file.

    The file uses Fortran sequential unformatted records with 32-bit record
    markers. Numeric arrays are 32-bit floats and dimensions are 32-bit
    integers. Wind fields are written as `time,z,y,x` slabs so external model
    evaluation tools can consume the same vertical meteorology used internally
    by Spritz, particles, and firefront modules.
    """
    if endian not in {">", "<"}:
        raise ValueError("endian must be '>' for big-endian or '<' for little-endian")
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    u4, v4 = met.wind_4d
    precipitation3 = met.precipitation_3d
    ntime, nz, ny, nx = u4.shape
    if precipitation3.shape != (ntime, ny, nx):
        raise ValueError(f"precipitation_rate shape {precipitation3.shape} must match {(ntime, ny, nx)}")
    z_levels = met.z_levels_m
    if z_levels is None:
        z = np.arange(nz, dtype=np.float32)
        z_kind = "index"
    else:
        z = np.asarray(z_levels, dtype=np.float32)
        z_kind = str((met.downscaling_metadata or {}).get("level_meters_kind", "height_above_ground"))
    if z.size != nz:
        raise ValueError(f"z level count {z.size} must match wind vertical levels {nz}")
    time_datetimes = [iso_utc(value) for value in (met.valid_datetimes_utc or [])]
    time_datetimes = [value for value in time_datetimes if value]
    if not time_datetimes and met.valid_datetime_utc:
        parsed = iso_utc(met.valid_datetime_utc) or str(met.valid_datetime_utc)
        time_datetimes = [parsed]
    if time_datetimes and len(time_datetimes) not in {1, ntime}:
        raise ValueError(f"valid_datetimes_utc count {len(time_datetimes)} must be 1 or match time count {ntime}")
    if len(time_datetimes) == 1 and ntime > 1:
        time_datetimes = time_datetimes * ntime
    time_labels = time_datetimes or [f"time_index_{idx:06d}" for idx in range(ntime)]
    scalar_fields: list[tuple[str, np.ndarray]] = [("PRECIP_MM_H", precipitation3)]
    temperature_2m = met.temperature_2m_3d
    if temperature_2m is not None:
        if temperature_2m.shape != (ntime, ny, nx):
            raise ValueError(f"temperature_2m_c shape {temperature_2m.shape} must match {(ntime, ny, nx)}")
        scalar_fields.append(("TEMP2M_C", temperature_2m))
    relative_humidity_2m = met.relative_humidity_2m_3d
    if relative_humidity_2m is not None:
        if relative_humidity_2m.shape != (ntime, ny, nx):
            raise ValueError(f"relative_humidity_2m shape {relative_humidity_2m.shape} must match {(ntime, ny, nx)}")
        scalar_fields.append(("RH2M_RATE", np.clip(relative_humidity_2m, 0.0, 1.0)))

    LOGGER.info("SpritzMet: writing CALMET.DAT-compatible binary path=%s wind_shape=%s", out, u4.shape)
    with tempfile.NamedTemporaryFile("wb", delete=False, dir=str(out.parent), prefix=f".{out.name}.", suffix=".tmp") as tmp:
        tmp_path = Path(tmp.name)
        _calmet_record(
            tmp,
            _calmet_text_record("CALMET.DAT", title, "Sprtz clean-room binary export", f"schema={CALMET_DAT_SCHEMA_VERSION}"),
            endian,
        )
        _calmet_record(tmp, _calmet_i4_record([CALMET_DAT_SCHEMA_VERSION, nx, ny, nz, ntime, len(scalar_fields)], endian), endian)
        _calmet_record(tmp, _calmet_f4_record(np.asarray([met.dx_m, met.dy_m, met.center_lat, met.center_lon]), endian), endian)
        _calmet_record(tmp, _calmet_f4_record(np.asarray(met.x, dtype=float), endian), endian)
        _calmet_record(tmp, _calmet_f4_record(np.asarray(met.y, dtype=float), endian), endian)
        _calmet_record(tmp, _calmet_f4_record(np.asarray(met.latitude, dtype=float), endian), endian)
        _calmet_record(tmp, _calmet_f4_record(np.asarray(met.longitude, dtype=float), endian), endian)
        _calmet_record(tmp, _calmet_text_record("Z_LEVELS_M", z_kind), endian)
        _calmet_record(tmp, _calmet_f4_record(z, endian), endian)
        _calmet_record(tmp, _calmet_text_record(*time_labels, width=32), endian)
        _calmet_record(tmp, _calmet_text_record("EASTWARD_WIND_M_S", "NORTHWARD_WIND_M_S", *(name for name, _ in scalar_fields)), endian)
        for time_index in range(ntime):
            _calmet_record(tmp, _calmet_i4_record([time_index], endian), endian)
            for level_index in range(nz):
                _calmet_record(tmp, _calmet_i4_record([time_index, level_index], endian), endian)
                _calmet_record(tmp, _calmet_f4_record(u4[time_index, level_index], endian), endian)
                _calmet_record(tmp, _calmet_f4_record(v4[time_index, level_index], endian), endian)
            for _name, values in scalar_fields:
                _calmet_record(tmp, _calmet_f4_record(values[time_index], endian), endian)
    tmp_path.replace(out)
    return "CALMET.DAT"

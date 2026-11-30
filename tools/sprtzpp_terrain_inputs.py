#!/usr/bin/env python3
"""Prepare SpritzMet terrain inputs for the C++ implementation (sprtzpp).

GeoTIFF/COG reading, reprojection and resampling stay in the Python terrain
package. This tool calls ``sprtz.models.spritzmet.terrain_downscaling_inputs_from_rasters``
on the exact SpritzMet target grid and stores the result in a small NetCDF
file that ``sprtzpp spritzmet-wrf --terrain-inputs`` reads:

* ``dem_elevation_m(y, x)`` - DEM elevation resampled bilinearly;
* ``land_cover(y, x)`` - categorical classes sampled by nearest neighbour;
* global attribute ``sprtzpp_terrain_metadata_json`` - the provenance
  metadata dictionary as JSON so the C++ output metadata is identical.

The grid can be given either as center/nx/ny or as a south/north/west/east
bounding box; the bbox snapping matches ``usecases/common/wind_downscaling_cli.py``.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "usecases" / "common"))

from sprtz.logging import configure_logging  # noqa: E402
from sprtz.models import spritzmet  # noqa: E402

LOGGER = logging.getLogger("sprtz.tools.sprtzpp_terrain_inputs")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--config", default=None, help="optional shared JSON configuration (run/domain/terrain/spritzmet sections)")
    parser.add_argument("--output", required=True, help="NetCDF file to write")
    parser.add_argument("--dem", default=None)
    parser.add_argument("--land-cover", "--landuse", dest="land_cover", default=None)
    parser.add_argument("--center-lat", type=float, default=None)
    parser.add_argument("--center-lon", type=float, default=None)
    parser.add_argument("--south", type=float, default=None)
    parser.add_argument("--north", type=float, default=None)
    parser.add_argument("--west", type=float, default=None)
    parser.add_argument("--east", type=float, default=None)
    parser.add_argument("--nx", type=int, default=101)
    parser.add_argument("--ny", type=int, default=101)
    parser.add_argument("--dx", type=float, default=100.0)
    parser.add_argument("--dy", type=float, default=100.0)
    parser.add_argument("--allow-outside-raster", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    configure_logging(False)
    parser = build_parser()
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--config", default=None)
    known, _ = pre.parse_known_args(argv)
    if known.config:
        from sprtz.config import config_defaults

        defaults = config_defaults(known.config, sections=("run", "domain", "terrain", "spritzmet"))
        parser.set_defaults(**{k: v for k, v in defaults.items() if k in {a.dest for a in parser._actions}})
    args = parser.parse_args(argv)

    # Reuse the use-case grid resolution so both implementations share one grid.
    from wind_downscaling_cli import _resolve_grid

    center_lat, center_lon, nx, ny, _ = _resolve_grid(args)
    dem, land_cover, metadata = spritzmet.terrain_downscaling_inputs_from_rasters(
        center_lat=center_lat,
        center_lon=center_lon,
        nx=nx,
        ny=ny,
        dx_m=args.dx,
        dy_m=args.dy,
        dem_path=args.dem,
        land_cover_path=args.land_cover,
        allow_outside_raster=args.allow_outside_raster,
    )
    from netCDF4 import Dataset

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(out.suffix + ".tmp")
    with Dataset(tmp, "w", format="NETCDF4") as ds:
        ds.Conventions = "CF-1.8"
        ds.title = "Sprtz SpritzMet terrain inputs on the target grid"
        ds.center_latitude = float(center_lat)
        ds.center_longitude = float(center_lon)
        ds.dx_m = float(args.dx)
        ds.dy_m = float(args.dy)
        ds.sprtzpp_terrain_metadata_json = json.dumps(metadata, sort_keys=False, default=str)
        ds.createDimension("y", ny)
        ds.createDimension("x", nx)
        if dem is not None:
            var = ds.createVariable("dem_elevation_m", "f8", ("y", "x"), zlib=True)
            var.units = "m"
            var.standard_name = "surface_altitude"
            var[:] = np.asarray(dem, dtype=float)
        if land_cover is not None:
            var = ds.createVariable("land_cover", "f8", ("y", "x"), zlib=True)
            var.units = "1"
            var.long_name = "categorical land-cover class"
            var[:] = np.asarray(land_cover, dtype=float)
    tmp.replace(out)
    LOGGER.info("wrote terrain inputs grid=%sx%s center=(%s, %s) to %s", nx, ny, center_lat, center_lon, out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

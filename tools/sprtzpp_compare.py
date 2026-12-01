#!/usr/bin/env python3
"""Compare Python (sprtz) and C++ (sprtzpp) products for format and numerical parity.

Supported inputs are NetCDF (``.nc``), JSON/GeoJSON and CSV files, or two
directories (every file present in the reference directory is compared with
the file of the same name in the candidate directory).

NetCDF checks: dimension names/sizes, variable names, dtypes, dimensions,
attributes (except volatile ones such as ``history``) and values. JSON and
CSV checks: structure and values. Numbers are compared with
``|a - b| <= atol + rtol * |b|``; NaNs must match NaNs. The default tolerance
(rtol=1e-9) absorbs the last-ulp differences between NumPy SIMD
transcendental functions and the C library; use ``--rtol 0`` for bit-exact
checks of RNG-driven products on Linux.

Direction variables (``*direction*`` in degrees) are compared as angles: the
difference is wrapped to [-180, 180] and, when the matching speed variable
exists (``wind_from_direction`` -> ``wind_speed``), the tolerance is the one
implied by the component tolerance, ``degrees(sqrt(2) * (atol + rtol * |U|) / |U|)``
plus ``--angle-atol``. Direction is ill-conditioned in near-calm cells, so a
relative test on the angle itself would flag differences far below the
component tolerance.

Float32 latitude/longitude auxiliary coordinates (``standard_name`` latitude
or longitude) are computed in float64 by two independent geodesy
implementations (pyproj in Python, a clean-room azimuthal-equidistant inverse
in C++) and rounded to float32. A float64 round-off difference can flip that
rounding, so these variables additionally accept one float32 unit in the last
place (about 4e-6 degrees, i.e. sub-metre). Every other variable uses the
plain ``atol + rtol * |b|`` test.

Exit status is 0 when every compared product is within tolerance.
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

LOGGER = logging.getLogger("sprtz.tools.sprtzpp_compare")
VOLATILE_ATTRIBUTES = {"history", "date_created", "creation_time"}
# Execution-mode metadata legitimately differs between serial and MPI runs of
# the same product (both implementations record it identically).
EXECUTION_ATTRIBUTES = {"spritzmet_parallel"}


@dataclass
class Report:
    name: str
    ok: bool = True
    messages: list[str] = field(default_factory=list)
    max_abs: float = 0.0
    max_rel: float = 0.0

    def fail(self, message: str) -> None:
        self.ok = False
        self.messages.append(message)

    def as_dict(self) -> dict[str, Any]:
        return {"name": self.name, "ok": self.ok, "max_abs_diff": self.max_abs, "max_rel_diff": self.max_rel, "messages": self.messages[:20]}


def _numeric_diff(a: np.ndarray, b: np.ndarray, rtol: float, atol: float, report: Report, label: str, ulp32: bool = False) -> None:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        report.fail(f"{label}: shape {a.shape} != {b.shape}")
        return
    nan_a, nan_b = np.isnan(a), np.isnan(b)
    if np.any(nan_a != nan_b):
        report.fail(f"{label}: NaN masks differ at {int(np.sum(nan_a != nan_b))} element(s)")
    finite = ~(nan_a | nan_b)
    if not np.any(finite):
        return
    fa, fb = a[finite], b[finite]
    inf_mismatch = np.isinf(fa) != np.isinf(fb)
    if np.any(inf_mismatch) or np.any(np.isinf(fa) & (fa != fb)):
        report.fail(f"{label}: infinite values differ")
    both = np.isfinite(fa) & np.isfinite(fb)
    diff = np.abs(fa[both] - fb[both])
    if diff.size:
        scale = np.abs(fb[both])
        rel = np.where(scale > 0, diff / np.where(scale > 0, scale, 1.0), diff)
        report.max_abs = max(report.max_abs, float(np.max(diff)))
        report.max_rel = max(report.max_rel, float(np.max(rel)))
        limit = atol + rtol * scale
        if ulp32:
            # One float32 ulp for geodesy-derived lat/lon (see module docstring).
            limit = np.maximum(limit, np.spacing(np.abs(fb[both]).astype(np.float32)).astype(float))
        bad = diff > limit
        if np.any(bad):
            report.fail(f"{label}: {int(np.sum(bad))} value(s) outside tolerance (max abs {float(np.max(diff)):.3e})")


def _is_direction(name: str, units: str) -> bool:
    return "direction" in name and units.strip().lower() in {"degree", "degrees", "deg"}


def _angle_diff(a: np.ndarray, b: np.ndarray, speed: np.ndarray | None, rtol: float, atol: float, angle_atol: float, report: Report, label: str) -> None:
    """Compare directions in degrees with a conditioning-aware tolerance."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        report.fail(f"{label}: shape {a.shape} != {b.shape}")
        return
    nan_a, nan_b = np.isnan(a), np.isnan(b)
    if np.any(nan_a != nan_b):
        report.fail(f"{label}: NaN masks differ at {int(np.sum(nan_a != nan_b))} element(s)")
    finite = ~(nan_a | nan_b)
    if not np.any(finite):
        return
    # Step 1: wrap the difference so 359.9 and 0.1 degrees are 0.2 degrees apart.
    diff = np.abs((a[finite] - b[finite] + 180.0) % 360.0 - 180.0)
    # Step 2: tolerance implied by the wind-component tolerance (|delta| <= sqrt(2) t, t = atol + rtol |U|).
    tol = np.full(diff.shape, angle_atol)
    if speed is not None and speed.shape == a.shape:
        u = np.abs(np.asarray(speed, dtype=float)[finite])
        with np.errstate(divide="ignore", invalid="ignore"):
            implied = np.degrees(np.sqrt(2.0) * (atol + rtol * u) / u)
        tol = tol + np.where(np.isfinite(implied), implied, np.inf)
    report.max_abs = max(report.max_abs, float(np.max(diff)))
    bad = diff > tol
    if np.any(bad):
        report.fail(f"{label}: {int(np.sum(bad))} direction value(s) outside tolerance (max abs {float(np.max(diff)):.3e} deg)")


def _attr_equal(a: Any, b: Any, rtol: float, atol: float) -> bool:
    if isinstance(a, (str, bytes)) or isinstance(b, (str, bytes)):
        return str(a) == str(b)
    try:
        aa, bb = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    except (TypeError, ValueError):
        return a == b
    if aa.shape != bb.shape:
        return False
    return bool(np.all((np.abs(aa - bb) <= atol + rtol * np.abs(bb)) | (np.isnan(aa) & np.isnan(bb))))


def compare_netcdf(ref: Path, cand: Path, rtol: float, atol: float, strict_types: bool, angle_atol: float = 1e-6) -> Report:
    from netCDF4 import Dataset

    report = Report(ref.name)
    with Dataset(ref) as a, Dataset(cand) as b:
        if a.data_model != b.data_model:
            report.fail(f"data model {a.data_model} != {b.data_model}")
        da = {k: len(v) for k, v in a.dimensions.items()}
        db = {k: len(v) for k, v in b.dimensions.items()}
        if da != db:
            report.fail(f"dimensions {da} != {db}")
        for key in sorted(set(a.ncattrs()) | set(b.ncattrs())):
            if key in VOLATILE_ATTRIBUTES or key in EXECUTION_ATTRIBUTES:
                continue
            if key not in a.ncattrs() or key not in b.ncattrs():
                report.fail(f"global attribute {key!r} missing in {'candidate' if key in a.ncattrs() else 'reference'}")
                continue
            va, vb = a.getncattr(key), b.getncattr(key)
            if strict_types and type(va) is not type(vb) and not (isinstance(va, str) and isinstance(vb, str)):
                if np.asarray(va).dtype != np.asarray(vb).dtype:
                    report.fail(f"global attribute {key!r} type {np.asarray(va).dtype} != {np.asarray(vb).dtype}")
            if not _attr_equal(va, vb, rtol, atol):
                report.fail(f"global attribute {key!r}: {va!r} != {vb!r}")
        va_names, vb_names = set(a.variables), set(b.variables)
        if va_names != vb_names:
            report.fail(f"variables only in reference: {sorted(va_names - vb_names)}; only in candidate: {sorted(vb_names - va_names)}")
        for name in sorted(va_names & vb_names):
            x, y = a.variables[name], b.variables[name]
            if x.dimensions != y.dimensions:
                report.fail(f"{name}: dimensions {x.dimensions} != {y.dimensions}")
                continue
            if strict_types and x.dtype != y.dtype:
                report.fail(f"{name}: dtype {x.dtype} != {y.dtype}")
            for key in sorted(set(x.ncattrs()) | set(y.ncattrs())):
                if key not in x.ncattrs() or key not in y.ncattrs():
                    report.fail(f"{name}: attribute {key!r} missing in one file")
                elif not _attr_equal(x.getncattr(key), y.getncattr(key), rtol, atol):
                    report.fail(f"{name}: attribute {key!r} {x.getncattr(key)!r} != {y.getncattr(key)!r}")
            xa, ya = x[...], y[...]
            if x.dtype == str or x.dtype.kind in {"S", "U", "O"}:
                if np.asarray(xa).tolist() != np.asarray(ya).tolist():
                    report.fail(f"{name}: string values differ")
                continue
            fx = np.ma.filled(np.ma.asarray(xa, dtype=float), np.nan)
            fy = np.ma.filled(np.ma.asarray(ya, dtype=float), np.nan)
            units = str(x.getncattr("units")) if "units" in x.ncattrs() else ""
            if _is_direction(name, units):
                partner = name.replace("wind_from_direction", "wind_speed").replace("wind_to_direction", "wind_speed")
                speed = None
                if partner != name and partner in a.variables:
                    speed = np.ma.filled(np.ma.asarray(a.variables[partner][...], dtype=float), np.nan)
                _angle_diff(fx, fy, speed, rtol, atol, angle_atol, report, name)
            else:
                standard = str(x.getncattr("standard_name")) if "standard_name" in x.ncattrs() else ""
                geodesy32 = x.dtype == np.float32 and standard in {"latitude", "longitude"}
                _numeric_diff(fx, fy, rtol, atol, report, name, ulp32=geodesy32)
    return report


def _walk_json(a: Any, b: Any, path: str, rtol: float, atol: float, report: Report) -> None:
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            report.fail(f"{path}: keys differ {sorted(set(a) ^ set(b))}")
        for key in sorted(set(a) & set(b)):
            if key in VOLATILE_ATTRIBUTES:
                continue
            _walk_json(a[key], b[key], f"{path}.{key}", rtol, atol, report)
        return
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            report.fail(f"{path}: length {len(a)} != {len(b)}")
            return
        if a and all(isinstance(v, (int, float)) or v is None for v in a) and all(isinstance(v, (int, float)) or v is None for v in b):
            _numeric_diff(np.asarray([np.nan if v is None else v for v in a], dtype=float), np.asarray([np.nan if v is None else v for v in b], dtype=float), rtol, atol, report, path)
            return
        for i, (x, y) in enumerate(zip(a, b)):
            _walk_json(x, y, f"{path}[{i}]", rtol, atol, report)
        return
    if isinstance(a, bool) or isinstance(b, bool) or isinstance(a, str) or isinstance(b, str) or a is None or b is None:
        if a != b:
            report.fail(f"{path}: {a!r} != {b!r}")
        return
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        _numeric_diff(np.asarray([a], dtype=float), np.asarray([b], dtype=float), rtol, atol, report, path)
        return
    if type(a) is not type(b):
        report.fail(f"{path}: type {type(a).__name__} != {type(b).__name__}")


def compare_json(ref: Path, cand: Path, rtol: float, atol: float) -> Report:
    report = Report(ref.name)
    _walk_json(json.loads(ref.read_text(encoding="utf-8")), json.loads(cand.read_text(encoding="utf-8")), "$", rtol, atol, report)
    return report


def _maybe_float(value: str) -> float | None:
    try:
        return float(value)
    except ValueError:
        return None


def compare_csv(ref: Path, cand: Path, rtol: float, atol: float) -> Report:
    report = Report(ref.name)
    with ref.open(newline="", encoding="utf-8") as fa, cand.open(newline="", encoding="utf-8") as fb:
        ra, rb = list(csv.reader(fa)), list(csv.reader(fb))
    if len(ra) != len(rb):
        report.fail(f"row count {len(ra)} != {len(rb)}")
        return report
    for i, (x, y) in enumerate(zip(ra, rb)):
        if len(x) != len(y):
            report.fail(f"row {i}: column count differs")
            continue
        for j, (u, v) in enumerate(zip(x, y)):
            fu, fv = _maybe_float(u), _maybe_float(v)
            if fu is None or fv is None:
                if u != v:
                    report.fail(f"row {i} col {j}: {u!r} != {v!r}")
            else:
                _numeric_diff(np.asarray([fu]), np.asarray([fv]), rtol, atol, report, f"row {i} col {j}")
    return report


def compare_path(ref: Path, cand: Path, rtol: float, atol: float, strict_types: bool = True, angle_atol: float = 1e-6) -> list[Report]:
    if ref.is_dir():
        reports: list[Report] = []
        for item in sorted(ref.rglob("*")):
            if item.is_file() and item.suffix.lower() in {".nc", ".json", ".geojson", ".csv"}:
                other = cand / item.relative_to(ref)
                if not other.exists():
                    missing = Report(str(item.relative_to(ref)))
                    missing.fail("missing in candidate")
                    reports.append(missing)
                else:
                    reports.extend(compare_path(item, other, rtol, atol, strict_types, angle_atol))
        return reports
    suffix = ref.suffix.lower()
    if suffix == ".nc":
        return [compare_netcdf(ref, cand, rtol, atol, strict_types, angle_atol)]
    if suffix in {".json", ".geojson"}:
        return [compare_json(ref, cand, rtol, atol)]
    if suffix == ".csv":
        return [compare_csv(ref, cand, rtol, atol)]
    report = Report(ref.name)
    if ref.read_bytes() != cand.read_bytes():
        report.fail("binary content differs")
    return [report]


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("reference", help="Python product (file or directory)")
    parser.add_argument("candidate", help="C++ product (file or directory)")
    parser.add_argument("--rtol", type=float, default=1e-9)
    parser.add_argument("--atol", type=float, default=1e-9)
    parser.add_argument("--angle-atol", type=float, default=1e-6, help="absolute tolerance (degrees) added to direction comparisons")
    parser.add_argument("--loose-types", action="store_true", help="do not require identical NetCDF dtypes")
    parser.add_argument("--json-report", default=None, help="optional JSON report path")
    args = parser.parse_args(argv)
    reports = compare_path(Path(args.reference), Path(args.candidate), args.rtol, args.atol, not args.loose_types, args.angle_atol)
    for r in reports:
        LOGGER.info("%-40s %s max_abs=%.3e max_rel=%.3e", r.name, "OK  " if r.ok else "FAIL", r.max_abs, r.max_rel)
        for message in r.messages[:10]:
            LOGGER.info("    %s", message)
    if args.json_report:
        Path(args.json_report).write_text(json.dumps([r.as_dict() for r in reports], indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0 if all(r.ok for r in reports) and reports else 1


if __name__ == "__main__":
    sys.exit(main())

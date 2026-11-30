#!/usr/bin/env python3
"""Parallel scaling benchmark for the SpritzWRF -> SpritzMet workflow.

The benchmark is self-contained and offline: it writes a synthetic hourly
WRF-like NetCDF series (spatially structured winds, 2 m temperature, humidity
and rain), then runs the use case 01 downscaling step with the Python suite
and, when ``--sprtzpp`` is given, with the C++ ``sprtzpp`` executable over a
matrix of execution modes:

* Python: serial, worker processes over time frames, kernel threads, MPI
  ``frames`` and ``rows`` decompositions (MPI only when ``mpi4py`` and a
  launcher are available);
* C++: serial, OpenMP over frames, MPI ``frames``/``rows`` and hybrid
  MPI x OpenMP.

Every product is compared with the Python serial product using
``tools/sprtzpp_compare.py`` (bit-exact for Python variants, ``1e-9`` for
C++). Wall-clock seconds, speed-up and parity are written to
``benchmark.csv`` and ``benchmark.json`` in ``--output-dir``; ``--plot``
adds a speed-up chart when matplotlib is installed.

Example (repository root)::

    python tools/sprtz_parallel_benchmark.py --output-dir data/output/bench \\
        --hours 12 --nx 161 --ny 121 --workers 4 --ranks 2 \\
        --sprtzpp build/sprtzpp/sprtzpp --plot
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import os
import platform
import shlex
import shutil
import subprocess
import sys
import time
from dataclasses import asdict, dataclass, field
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
STEP = REPO / "usecases" / "01_high_resolution_wind_field" / "demo" / "step_01_downscale_wind.py"
sys.path.insert(0, str(REPO / "tools"))

from sprtzpp_compare import compare_path  # noqa: E402

LOGGER = logging.getLogger("sprtz.benchmark")
LOG_FORMAT = "%(asctime)s +%(relativeCreated).0fms %(levelname)s %(message)s"
DATETIME_FORMAT = "%Y%m%dZ%H%M"
PYTHON_TOLERANCE = 0.0
CPP_TOLERANCE = 1e-9
# Synthetic WRF source domain (deg) and native vertical levels.
WRF_LAT0, WRF_LON0, WRF_SPAN_DEG = 40.0, 14.0, 0.6
WRF_LEVEL_HEIGHTS_M = (10, 50, 100, 200, 400, 800)
WRF_LEVELS = len(WRF_LEVEL_HEIGHTS_M)


@dataclass
class Variant:
    implementation: str
    mode: str
    ranks: int = 1
    workers: int = 1
    extra: list[str] = field(default_factory=list)

    @property
    def label(self) -> str:
        return f"{self.implementation}-{self.mode}-r{self.ranks}-w{self.workers}"


@dataclass
class Result:
    label: str
    implementation: str
    mode: str
    ranks: int
    workers: int
    seconds: float
    exit_code: int
    speedup: float | None = None
    parity: str = "n/a"


def _utc(value: str) -> datetime:
    try:
        return datetime.strptime(value, DATETIME_FORMAT).replace(tzinfo=timezone.utc)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected YYYYMMDDZhhmm, got {value!r}") from exc


def write_synthetic_wrf(directory: Path, start: datetime, hours: int, ny: int, nx: int) -> None:
    """Write ``hours`` hourly WRF-like files named like the meteo@uniparthenope series."""
    from netCDF4 import Dataset  # type: ignore

    directory.mkdir(parents=True, exist_ok=True)
    lat, lon = np.meshgrid(
        np.linspace(WRF_LAT0, WRF_LAT0 + WRF_SPAN_DEG, ny),
        np.linspace(WRF_LON0, WRF_LON0 + WRF_SPAN_DEG, nx),
        indexing="ij",
    )
    levels = np.arange(1, WRF_LEVELS + 1)[:, None, None]
    for hour in range(hours):
        valid = start + timedelta(hours=hour)
        path = directory / f"wrf5_d03_{valid:%Y%m%dZ%H}00.nc"
        if path.exists():
            continue
        with Dataset(path, "w") as ds:
            ds.createDimension("Time", 1)
            ds.createDimension("DateStrLen", 19)
            ds.createDimension("bottom_top", WRF_LEVELS)
            ds.createDimension("south_north", ny)
            ds.createDimension("west_east", nx)
            times = ds.createVariable("Times", "S1", ("Time", "DateStrLen"))
            times[0, :] = np.asarray(list(f"{valid:%Y-%m-%d_%H:%M:%S}"), dtype="S1")
            for name, values in (("XLAT", lat), ("XLONG", lon)):
                ds.createVariable(name, "f8", ("Time", "south_north", "west_east"))[0] = values
            phase = 0.3 * hour
            u = (3.0 + levels) * np.cos(6.0 * lat + phase) + 0.5 * np.sin(9.0 * lon)
            v = (1.0 + 0.5 * levels) * np.sin(7.0 * lon - phase) + 0.2 * np.cos(5.0 * lat)
            for name, values in (("U", u), ("V", v)):
                ds.createVariable(name, "f8", ("Time", "bottom_top", "south_north", "west_east"), zlib=True)[0] = values
            for name, values in (
                ("U10", 0.8 * u[0]),
                ("V10", 0.8 * v[0]),
                ("T2", 290.0 + hour + 2.0 * np.sin(4.0 * lat)),
                ("RH2", 55.0 + 10.0 * np.cos(3.0 * lon)),
                ("RAINRATE", np.abs(np.sin(lat * lon + hour))),
            ):
                ds.createVariable(name, "f8", ("Time", "south_north", "west_east"), zlib=True)[0] = values


def _mpi_launcher(ranks: int) -> list[str] | None:
    launcher = os.environ.get("MPIEXEC") or shutil.which("mpiexec") or shutil.which("mpirun")
    if launcher is None:
        return None
    parts = launcher.split()
    if len(parts) == 1:
        probe = subprocess.run([parts[0], "--version"], capture_output=True, text=True, check=False)
        if "Open MPI" in probe.stdout + probe.stderr or "OpenRTE" in probe.stdout:
            parts.append("--oversubscribe")
    return [*parts, "-n", str(ranks)]


def build_variants(workers: int, ranks: int, with_cpp: bool, with_mpi: bool) -> list[Variant]:
    variants = [
        Variant("python", "serial"),
        Variant("python", "processes", workers=workers, extra=["--thread-backend", "processes", "--threads-per-rank", str(workers)]),
        Variant("python", "threads", workers=workers, extra=["--thread-backend", "threads", "--threads-per-rank", str(workers)]),
    ]
    if with_mpi:
        variants += [
            Variant("python", "mpi-frames", ranks=ranks, extra=["--parallel", "mpi", "--decomposition", "frames"]),
            Variant("python", "mpi-rows", ranks=ranks, extra=["--parallel", "mpi", "--decomposition", "rows"]),
        ]
    if with_cpp:
        variants += [Variant("cpp", "serial"), Variant("cpp", "openmp", workers=workers)]
        if with_mpi:
            variants += [
                Variant("cpp", "mpi-frames", ranks=ranks, extra=["--parallel", "mpi", "--decomposition", "frames"]),
                Variant("cpp", "mpi-rows", ranks=ranks, extra=["--parallel", "mpi", "--decomposition", "rows"]),
                Variant("cpp", "hybrid", ranks=ranks, workers=max(1, workers // ranks), extra=["--parallel", "mpi"]),
            ]
    return variants


def run_variant(variant: Variant, common: list[str], output: Path, sprtzpp: Path | None) -> Result:
    env = {**os.environ, "PYTHONPATH": f"{REPO / 'src'}{os.pathsep}{os.environ.get('PYTHONPATH', '')}"}
    env["OMP_NUM_THREADS"] = str(variant.workers if variant.implementation == "cpp" else 1)
    if variant.implementation == "python":
        command = [sys.executable, str(STEP), *common, "--output", str(output), *variant.extra]
    else:
        assert sprtzpp is not None
        command = [str(sprtzpp), "spritzmet-wrf", *common, "--output", str(output), *variant.extra]
    if variant.ranks > 1:
        launcher = _mpi_launcher(variant.ranks)
        assert launcher is not None
        command = [*launcher, *command]
    log_path = output.with_suffix(".log")
    LOGGER.info("running %s", variant.label)
    started = time.perf_counter()
    with log_path.open("w") as log:
        completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env, check=False)
    seconds = time.perf_counter() - started
    if completed.returncode != 0:
        LOGGER.error("%s failed with exit %d; see %s", variant.label, completed.returncode, log_path)
    return Result(variant.label, variant.implementation, variant.mode, variant.ranks, variant.workers, seconds, completed.returncode)


def _plot(results: list[Result], path: Path) -> Path | None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        LOGGER.warning("matplotlib unavailable; skipping benchmark chart")
        return None
    ok = [r for r in results if r.exit_code == 0]
    labels = [f"{r.implementation}\n{r.mode}\n{r.ranks}x{r.workers}" for r in ok]
    colors = ["#3b6fb6" if r.implementation == "python" else "#d9822b" for r in ok]
    fig, ax = plt.subplots(figsize=(max(6.0, 0.9 * len(ok)), 4.0))
    bars = ax.bar(range(len(ok)), [r.seconds for r in ok], color=colors)
    for bar, result in zip(bars, ok):
        ax.annotate(f"{result.speedup:.1f}x" if result.speedup else "", (bar.get_x() + bar.get_width() / 2, bar.get_height()),
                    ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(ok)), labels, fontsize=7)
    ax.set_ylabel("wall-clock seconds")
    ax.set_title("SpritzWRF -> SpritzMet parallel benchmark (speed-up vs Python serial)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--output-dir", type=Path, default=REPO / "data" / "output" / "parallel_benchmark")
    parser.add_argument("--date", type=_utc, default=_utc("20260621Z0000"), help="first valid time, YYYYMMDDZhhmm")
    parser.add_argument("--hours", type=int, default=8)
    parser.add_argument("--wrf-nx", type=int, default=60)
    parser.add_argument("--wrf-ny", type=int, default=60)
    parser.add_argument("--nx", type=int, default=121, help="target grid columns")
    parser.add_argument("--ny", type=int, default=101, help="target grid rows")
    parser.add_argument("--dx", type=float, default=250.0)
    parser.add_argument("--mass-consistency-iterations", type=int, default=50)
    parser.add_argument("--workers", type=int, default=max(1, min(8, os.cpu_count() or 1)))
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--sprtzpp", type=Path, default=None, help="sprtzpp executable (enables the C++ matrix)")
    parser.add_argument("--no-mpi", action="store_true", help="skip MPI variants")
    parser.add_argument("--only", default="", help="comma-separated substrings selecting variant labels")
    parser.add_argument("--plot", action="store_true")
    parser.add_argument(
        "--extra-args",
        default="",
        help="extra step options for every variant, e.g. '--checkpoint-interval 0 --netcdf-deflate-level 0'",
    )
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format=LOG_FORMAT, datefmt="%Y-%m-%dT%H:%M:%S%z", force=True)

    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    wrf_dir = out / "wrf"
    write_synthetic_wrf(wrf_dir, args.date, args.hours, args.wrf_ny, args.wrf_nx)
    center_lat = WRF_LAT0 + WRF_SPAN_DEG / 2.0
    center_lon = WRF_LON0 + WRF_SPAN_DEG / 2.0
    common = [
        "--date", args.date.strftime(DATETIME_FORMAT), "--hours", str(args.hours), "--download-dir", str(wrf_dir),
        "--center-lat", f"{center_lat}", "--center-lon", f"{center_lon}",
        "--nx", str(args.nx), "--ny", str(args.ny), "--dx", str(args.dx), "--dy", str(args.dx),
        "--advanced-physics", "--mass-consistency-iterations", str(args.mass_consistency_iterations),
        "--field-z-levels", ",".join(str(z) for z in WRF_LEVEL_HEIGHTS_M),
        *shlex.split(args.extra_args),
    ]
    sprtzpp = args.sprtzpp.resolve() if args.sprtzpp else None
    if sprtzpp is not None and not sprtzpp.exists():
        parser.error(f"--sprtzpp {sprtzpp} does not exist")
    import importlib.util

    with_mpi = not args.no_mpi and _mpi_launcher(args.ranks) is not None
    python_mpi = with_mpi and importlib.util.find_spec("mpi4py") is not None
    variants = build_variants(args.workers, args.ranks, sprtzpp is not None, with_mpi)
    if not python_mpi:
        variants = [v for v in variants if not (v.implementation == "python" and v.ranks > 1)]
    if args.only:
        keys = [k.strip() for k in args.only.split(",") if k.strip()]
        variants = [v for v in variants if v.label == "python-serial-r1-w1" or any(k in v.label for k in keys)]

    results: list[Result] = []
    reference = out / "python-serial-r1-w1.nc"
    for variant in variants:
        product = out / f"{variant.label}.nc"
        result = run_variant(variant, common, product, sprtzpp)
        if result.exit_code == 0 and product != reference and reference.exists():
            tol = PYTHON_TOLERANCE if variant.implementation == "python" else CPP_TOLERANCE
            reports = compare_path(reference, product, rtol=tol, atol=tol)
            result.parity = "ok" if reports and all(r.ok for r in reports) else "FAIL"
        elif product == reference:
            result.parity = "reference"
        results.append(result)
    base = next((r.seconds for r in results if r.label == "python-serial-r1-w1" and r.exit_code == 0), None)
    for result in results:
        if base and result.exit_code == 0:
            result.speedup = base / result.seconds
        LOGGER.info("%-28s %8.2f s  speed-up %5s  parity %s", result.label, result.seconds,
                    f"{result.speedup:.2f}" if result.speedup else "-", result.parity)

    with (out / "benchmark.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(results[0]).keys()))
        writer.writeheader()
        writer.writerows(asdict(r) for r in results)
    meta = {
        "host": platform.node(), "machine": platform.machine(), "system": platform.platform(),
        "cpu_count": os.cpu_count(), "python": platform.python_version(),
        "grid": {"nx": args.nx, "ny": args.ny, "dx_m": args.dx, "hours": args.hours,
                 "wrf_nx": args.wrf_nx, "wrf_ny": args.wrf_ny},
        "results": [asdict(r) for r in results],
    }
    (out / "benchmark.json").write_text(json.dumps(meta, indent=2) + "\n")
    if args.plot:
        _plot(results, out / "benchmark.png")
    failed = [r.label for r in results if r.exit_code != 0 or r.parity == "FAIL"]
    if failed:
        LOGGER.error("failed variants: %s", ", ".join(failed))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

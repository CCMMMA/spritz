#!/usr/bin/env python3
"""OpenMP strong-scaling benchmark for the C++ ``sprtzpp`` models.

The benchmark runs four ``sprtzpp`` workloads over a list of OpenMP thread
counts, one thread pinned per physical core (``OMP_PROC_BIND=close``,
``OMP_PLACES=cores(N)``):

* ``spritzmet``  -- SpritzWRF -> SpritzMet three-dimensional WRF downscaling
  (``sprtzpp spritzmet-wrf``, use case 03 domain: 601 x 351 cells at 100 m,
  advanced physics and mass consistency). Real meteo@uniparthenope WRF files
  are used when present in ``--wrf-dir``; otherwise a synthetic WRF-like
  series is written so the benchmark stays offline.
* ``particles``  -- Spritz Lagrangian particle backend (``sprtzpp run
  --backend particles``) on the use case 02 configuration (401 x 401 x 35
  levels, 24 hourly outputs, 500 000 particles per output) with
  ``run.particle_rng_mode`` from ``--rng-mode``.
* ``gaussian``   -- Spritz Gaussian puff model (``sprtzpp run --backend
  gaussian``) on the same use case 02 configuration.
* ``spritzfire`` -- SpritzFire cellular-automaton ensemble (``sprtzpp run
  --backend firefront``) on ``examples/wildfire_scenario.json`` scaled to
  801 x 801 cells, 128 realizations and 12 h with ``fire.rng_mode`` from
  ``--rng-mode``.

``--rng-mode parallel`` (default) uses the order-independent random streams
of both stochastic models (spawned per-block particle streams, counter-based
SpritzFire draws), so no model has a serial random stream; ``--rng-mode
numpy`` measures the sequential NumPy-compatible streams instead.

Every product of an ``N``-thread run is compared with the 1-thread product
(``tools/sprtzpp_compare.py``, ``rtol = atol = 1e-9``): OpenMP must not change
results. The median wall-clock time of ``--repeat`` runs gives the speed-up
``S(N) = T(1) / T(N)`` and the parallel efficiency ``E(N) = S(N) / N``.
Results are written to ``scaling.csv`` and ``scaling.json``; ``--plot`` adds
``scaling_speedup.png`` and ``scaling_efficiency.png``.

Example (repository root, one Slurm node)::

    srun -N1 -c 8 --exclusive python tools/sprtzpp_openmp_scaling.py \\
        --sprtzpp build/sprtzpp/sprtzpp --threads 1,2,4,8 --repeat 3 \\
        --output-dir data/output/openmp_scaling --label rainbow --plot

``report`` mode redraws the charts from one or more ``scaling.csv`` files::

    python tools/sprtzpp_openmp_scaling.py report run1/scaling.csv \\
        --output docs/assets/openmp_scaling
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import os
import platform
import shutil
import statistics
import subprocess
import sys
import time
from dataclasses import asdict, dataclass, field
from datetime import datetime, timedelta
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

from sprtzpp_compare import compare_path  # noqa: E402

LOGGER = logging.getLogger("sprtz.openmp_scaling")
LOG_FORMAT = "%(asctime)s +%(relativeCreated).0fms %(levelname)s %(message)s"
DATETIME_FORMAT = "%Y%m%dZ%H%M"
PARITY_TOLERANCE = 1e-9
MODELS = ("spritzmet", "particles", "gaussian", "spritzfire")
# Use case 02 single-fire configuration (usecases/02_wildfire_arson_effects/demo/README.md).
UC02_LEVELS = "2.5,5,10,15,20,25,30,35,40,45,50,60,70,80,90,100,125,150,175,200,250,300,350,400,450,500,600,700,800,900,1000,1250,1500,1750,2000"
# Use case 03 large SpritzMet domain (tools/sprtzpp_usecase_parity.sh).
UC03_GRID = ["--center-lat", "40.9769", "--center-lon", "14.2168", "--nx", "601", "--ny", "351", "--dx", "100", "--dy", "100"]
UC03_PHYSICS = ["--advanced-physics", "--bulk-richardson-number", "0.0", "--mass-consistency-iterations", "80",
                "--mass-consistency-relaxation", "0.8"]


@dataclass
class Run:
    model: str
    threads: int
    seconds: list[float] = field(default_factory=list)
    status: int = -1
    parity: str = "n/a"
    max_abs_diff: float = float("nan")

    @property
    def median(self) -> float:
        return statistics.median(self.seconds) if self.seconds and self.status == 0 else float("nan")

    @property
    def best(self) -> float:
        return min(self.seconds) if self.seconds and self.status == 0 else float("nan")


def _utc(value: str) -> datetime:
    try:
        return datetime.strptime(value, DATETIME_FORMAT)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected YYYYMMDDZhhmm, got {value!r}") from exc


def prepare_inputs(args: argparse.Namespace, root: Path) -> dict[str, list[str]]:
    """Write the workload configurations and return each model's sprtzpp arguments."""
    inputs = root / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    py = [sys.executable]
    env = dict(os.environ, PYTHONPATH=f"{REPO / 'src'}{os.pathsep}{os.environ.get('PYTHONPATH', '')}")
    commands: dict[str, list[str]] = {}
    if "particles" in args.models or "gaussian" in args.models:
        # Step 1: build the use case 02 dispersion configuration with its own demo script.
        uc02 = inputs / "uc02.json"
        subprocess.run(
            [*py, str(REPO / "usecases/02_wildfire_arson_effects/demo/step_02_build_config.py"), "--output", str(uc02),
             "--center-lat", "40.827", "--center-lon", "14.518", "--nx", str(args.dispersion_nx), "--ny", str(args.dispersion_nx),
             "--dx", "100", "--dy", "100", "--material", "plastic", "--start", "20240731Z1000", "--end", "20240801Z1000",
             "--duration-s", "86400", "--area-m2", "2500", "--field-z-levels", UC02_LEVELS],
            check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT,
        )
        cfg = json.loads(uc02.read_text(encoding="utf-8"))
        cfg["run"]["particles"] = int(args.particles)
        cfg["run"]["particle_rng_mode"] = args.rng_mode
        uc02.write_text(json.dumps(cfg, indent=2) + "\n", encoding="utf-8")
        commands["particles"] = ["run", str(uc02), "--backend", "particles", "--output-interval", "3600"]
        commands["gaussian"] = ["run", str(uc02), "--backend", "gaussian", "--output-interval", "3600"]
    if "spritzmet" in args.models:
        # Step 2: WRF frames. Real files are used when all requested hours exist.
        start = args.wrf_date
        names = [f"wrf5_d03_{(start + timedelta(hours=h)).strftime('%Y%m%dZ%H00')}.nc" for h in range(args.wrf_hours)]
        wrf_dir = Path(args.wrf_dir)
        if not all((wrf_dir / n).exists() for n in names):
            from sprtz_parallel_benchmark import write_synthetic_wrf  # noqa: PLC0415

            wrf_dir = inputs / "wrf"
            LOGGER.info("WRF frames missing in %s; writing a synthetic series to %s", args.wrf_dir, wrf_dir)
            write_synthetic_wrf(wrf_dir, start, args.wrf_hours, 120, 120)
        commands["spritzmet"] = ["spritzmet-wrf", "--date", start.strftime(DATETIME_FORMAT), "--hours", str(args.wrf_hours),
                                 "--download-dir", str(wrf_dir), *UC03_GRID, *UC03_PHYSICS]
    if "spritzfire" in args.models:
        # Step 3: scaled SpritzFire scenario; both RNG modes are thread-count independent.
        from sprtz_fire_benchmark import write_scenario  # noqa: PLC0415

        fire = inputs / "fire.json"
        write_scenario(fire, args.fire_nx, args.fire_realizations, args.fire_hours, args.rng_mode)
        commands["spritzfire"] = ["run", str(fire), "--backend", "firefront"]
    return commands


def output_args(model: str, out: Path) -> list[str]:
    return ["--output", str(out / "meteo.nc")] if model == "spritzmet" else ["--output-dir", str(out)]


def run_model(binary: Path, model: str, base: list[str], threads: int, repeat: int, root: Path) -> tuple[Run, Path]:
    run = Run(model, threads)
    out = root / f"{model}_omp{threads}"
    env = dict(os.environ)
    # One OpenMP thread per physical core: the places are the first N cores
    # of the allocation and threads are packed on them (nested teams split
    # their parent's places).
    env.update(OMP_NUM_THREADS=str(threads), OMP_PROC_BIND="close", OMP_PLACES=f"cores({threads})", OMP_DYNAMIC="false")
    for k in range(max(1, repeat)):
        shutil.rmtree(out, ignore_errors=True)
        out.mkdir(parents=True)
        cmd = [str(binary), "--verbose", *base, *output_args(model, out), "--threads", str(threads)]
        if k == 0:
            env["OMP_DISPLAY_AFFINITY"] = "TRUE"
        else:
            env.pop("OMP_DISPLAY_AFFINITY", None)
        with (root / f"{model}_omp{threads}_r{k}.log").open("w", encoding="utf-8") as log:
            t0 = time.perf_counter()
            done = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env, check=False)
            elapsed = time.perf_counter() - t0
        run.status = done.returncode
        if done.returncode != 0:
            LOGGER.error("%s threads=%d failed (exit %d), see %s", model, threads, done.returncode, log.name)
            break
        run.seconds.append(elapsed)
    LOGGER.info("%-10s threads=%-2d median %8.3f s  runs %s", model, threads, run.median,
                " ".join(f"{s:.3f}" for s in run.seconds))
    return run, out


def check_parity(run: Run, reference: Path, candidate: Path) -> None:
    if run.status != 0:
        return
    reports = compare_path(reference, candidate, rtol=PARITY_TOLERANCE, atol=PARITY_TOLERANCE)
    run.parity = "ok" if reports and all(r.ok for r in reports) else "FAIL"
    run.max_abs_diff = max((r.max_abs for r in reports), default=float("nan"))
    if run.parity != "ok":
        for r in reports:
            if not r.ok:
                LOGGER.error("parity %s threads=%d: %s", run.model, run.threads, r)


def write_tables(runs: list[Run], root: Path, label: str, rng_mode: str = "parallel") -> Path:
    base = {r.model: r.median for r in runs if r.threads == 1}
    rows = []
    for r in runs:
        t1 = base.get(r.model, float("nan"))
        speedup = t1 / r.median if r.median == r.median and r.median > 0 else float("nan")
        rows.append({"host": label, "model": r.model, "threads": r.threads, "median_s": round(r.median, 4),
                     "best_s": round(r.best, 4), "runs": len(r.seconds), "speedup": round(speedup, 4),
                     "efficiency": round(speedup / r.threads, 4), "parity": r.parity,
                     "max_abs_diff": r.max_abs_diff, "status": r.status})
    path = root / "scaling.csv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    meta = {"host": label, "platform": platform.platform(), "cpu_count": os.cpu_count(), "rng_mode": rng_mode, "runs": [asdict(r) for r in runs], "rows": rows}
    (root / "scaling.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return path


def _read_rows(paths: list[Path]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for p in paths:
        with Path(p).open(encoding="utf-8") as fh:
            rows.extend(csv.DictReader(fh))
    return rows


# Fixed colour per model (categorical slots in fixed order, never cycled) and
# a line style per run label, so a model keeps its colour across runs.
MODEL_COLORS = {"spritzmet": "#2a78d6", "particles": "#eb6834", "gaussian": "#1baf7a", "spritzfire": "#eda100"}
MODEL_NAMES = {"spritzmet": "SpritzMet (WRF)", "particles": "Spritz particles", "gaussian": "Spritz Gaussian", "spritzfire": "SpritzFire"}
HOST_STYLES = ("-", "--", ":", "-.")


def plot(rows: list[dict[str, str]], prefix: Path, title: str) -> list[Path]:
    """Speed-up and efficiency charts: colour = model, line style = run label (host)."""
    try:
        import matplotlib  # noqa: PLC0415

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt  # noqa: PLC0415
    except ImportError:
        LOGGER.warning("matplotlib not installed; skipping charts")
        return []
    hosts = list(dict.fromkeys(r["host"] for r in rows))
    # The last label is the newest run: solid; earlier labels get dashes.
    style = {h: HOST_STYLES[(len(hosts) - 1 - i) % len(HOST_STYLES)] for i, h in enumerate(hosts)}
    series: dict[tuple[str, str], list[tuple[int, float, float]]] = {}
    for r in rows:
        if r["speedup"] in ("", "nan"):
            continue
        series.setdefault((r["model"], r["host"]), []).append((int(r["threads"]), float(r["speedup"]), float(r["efficiency"])))
    threads = sorted({int(r["threads"]) for r in rows})
    models = [m for m in MODELS if any(k[0] == m for k in series)] + sorted({k[0] for k in series} - set(MODELS))
    written = []
    for kind, idx, ylabel in (("speedup", 1, "speed-up  T(1) / T(N)"), ("efficiency", 2, "parallel efficiency  S(N) / N")):
        fig, ax = plt.subplots(figsize=(6.8, 4.6), dpi=150)
        if kind == "speedup":
            ax.plot(threads, threads, color="#a3a29d", linestyle=(0, (2, 2)), linewidth=1, label="ideal")
        else:
            ax.axhline(1.0, color="#a3a29d", linestyle=(0, (2, 2)), linewidth=1, label="ideal")
        for model in models:
            for host in hosts:
                pts = sorted(series.get((model, host), []))
                if not pts:
                    continue
                label = MODEL_NAMES.get(model, model) + ("" if len(hosts) == 1 else f" ({host})")
                ax.plot([p[0] for p in pts], [p[idx] for p in pts], color=MODEL_COLORS.get(model, "#52514e"), linestyle=style[host],
                        marker="o", markersize=5, linewidth=2, label=label)
        ax.set_xscale("log", base=2)
        ax.set_xticks(threads)
        ax.set_xticklabels([str(t) for t in threads])
        ax.set_xlabel("OpenMP threads (one per core)", color="#52514e")
        ax.set_ylabel(ylabel, color="#52514e")
        ax.set_ylim(0, 1.1 if kind == "efficiency" else max(threads) * 1.05)
        ax.grid(True, color="#e6e5e0", linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#a3a29d")
        ax.tick_params(colors="#52514e")
        ax.set_title(f"{title}: {kind.replace('speedup', 'speed-up')}", color="#0b0b0b", fontsize=11)
        ax.legend(fontsize=7, frameon=False, loc="upper left" if kind == "speedup" else "lower left")
        fig.tight_layout()
        path = Path(f"{prefix}_{kind}.png")
        fig.savefig(path, facecolor="#fcfcfb")
        plt.close(fig)
        written.append(path)
    return written


def markdown(rows: list[dict[str, str]]) -> str:
    lines = ["| host | model | threads | median s | speed-up | efficiency | parity |", "|---|---|---:|---:|---:|---:|---|"]
    for r in rows:
        lines.append(f"| {r['host']} | {r['model']} | {r['threads']} | {float(r['median_s']):.3f} | {float(r['speedup']):.2f} | "
                     f"{float(r['efficiency']):.2f} | {r['parity']} |")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    logging.basicConfig(level=logging.INFO, format=LOG_FORMAT)
    if argv and argv[0] == "report":
        rparser = argparse.ArgumentParser(description="redraw OpenMP scaling charts from scaling.csv files")
        rparser.add_argument("csv", nargs="+", type=Path)
        rparser.add_argument("--output", required=True, help="output prefix (writes _speedup.png, _efficiency.png and .md)")
        rparser.add_argument("--title", default="sprtzpp OpenMP scaling")
        rargs = rparser.parse_args(argv[1:])
        rows = _read_rows(rargs.csv)
        for p in plot(rows, Path(rargs.output), rargs.title):
            LOGGER.info("chart: %s", p)
        Path(f"{rargs.output}.md").write_text(markdown(rows), encoding="utf-8")
        return 0
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sprtzpp", type=Path, required=True, help="sprtzpp executable")
    parser.add_argument("--output-dir", type=Path, default=REPO / "data" / "output" / "openmp_scaling")
    parser.add_argument("--threads", default="1,2,4,8", help="comma-separated OpenMP thread counts (must include 1)")
    parser.add_argument("--models", default=",".join(MODELS), help=f"comma-separated subset of {','.join(MODELS)}")
    parser.add_argument("--repeat", type=int, default=3, help="runs per thread count; the median is reported")
    parser.add_argument("--wrf-dir", default=str(REPO / "data" / "wrf" / "d03"))
    parser.add_argument("--wrf-date", type=_utc, default=_utc("20240619Z1000"), help="first WRF frame, YYYYMMDDZhhmm")
    parser.add_argument("--wrf-hours", type=int, default=4)
    parser.add_argument("--dispersion-nx", type=int, default=401, help="use case 02 grid cells per side (100 m cells)")
    parser.add_argument("--particles", type=int, default=500000, help="particles released per output interval")
    parser.add_argument("--fire-nx", type=int, default=801)
    parser.add_argument("--fire-realizations", type=int, default=128)
    parser.add_argument("--fire-hours", type=float, default=12.0)
    parser.add_argument("--rng-mode", choices=("parallel", "numpy"), default="parallel",
                        help="particle and SpritzFire random streams: order-independent (parallel) or sequential NumPy-compatible")
    parser.add_argument("--label", default=platform.node().split(".")[0])
    parser.add_argument("--keep-products", action="store_true", help="keep every product (default: only 1-thread products)")
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args(argv)
    args.models = [m for m in args.models.split(",") if m]
    unknown = set(args.models) - set(MODELS)
    if unknown:
        parser.error(f"unknown models: {sorted(unknown)}")
    threads = sorted({int(t) for t in args.threads.split(",") if t.strip()})
    if threads[0] != 1:
        parser.error("--threads must include 1 (the speed-up reference)")
    root = args.output_dir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    binary = args.sprtzpp.resolve()
    LOGGER.info("host %s, %s cpus, sprtzpp %s, threads %s, rng_mode %s", args.label, os.cpu_count(), binary, threads, args.rng_mode)
    commands = prepare_inputs(args, root)
    runs: list[Run] = []
    for model in args.models:
        reference: Path | None = None
        for n in threads:
            run, out = run_model(binary, model, commands[model], n, args.repeat, root)
            runs.append(run)
            if n == 1:
                reference = out
            elif reference is not None:
                check_parity(run, reference, out)
                if not args.keep_products:
                    shutil.rmtree(out, ignore_errors=True)
    csv_path = write_tables(runs, root, args.label, args.rng_mode)
    rows = _read_rows([csv_path])
    (root / "scaling.md").write_text(markdown(rows), encoding="utf-8")
    LOGGER.info("table:\n%s", markdown(rows))
    if args.plot:
        for p in plot(rows, root / "scaling", f"sprtzpp OpenMP scaling ({args.label})"):
            LOGGER.info("chart: %s", p)
    return 0 if all(r.status == 0 and r.parity in ("ok", "n/a") for r in runs) else 1


if __name__ == "__main__":
    raise SystemExit(main())

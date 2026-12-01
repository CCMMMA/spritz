#!/usr/bin/env python3
"""Parallel scaling benchmark for SpritzFire (use cases 06-09 and 11).

The benchmark is offline and self-contained.  It scales the georeferenced
``examples/wildfire_scenario.json`` scenario to ``--nx`` x ``--nx`` cells,
``--realizations`` ensemble members and ``--hours`` of spread, then runs the
``firefront`` workflow with the Python suite and, when ``--sprtzpp`` is
given, with the C++ ``sprtzpp`` executable:

* Python: serial with the NumPy stream, serial with the counter-based
  ``fire.rng_mode = "parallel"`` stream, MPI realization splitting;
* C++: serial and OpenMP with the NumPy stream, serial/OpenMP (thread sweep)
  with the parallel stream, MPI realization splitting, CUDA (``--gpu cuda``).

Parity is checked with ``tools/sprtzpp_compare.py``: C++ NumPy-stream runs
against the Python NumPy-stream run, C++ parallel-stream runs against the
Python parallel-stream run, and the C++ MPI run against the Python MPI run
(SpritzFire MPI draws rank r from ``seed + r`` in both implementations).
Wall-clock seconds (best of ``--repeat``, process start included), speed-up
over the Python NumPy-stream serial run and parity are written to
``fire_benchmark.csv``/``.json``; ``--plot`` adds a chart.

Example (repository root)::

    python tools/sprtz_fire_benchmark.py --output-dir data/output/fire_bench \\
        --nx 401 --realizations 64 --hours 6 --threads 1,2,4,8 --ranks 4 \\
        --sprtzpp build/sprtzpp/sprtzpp --plot

Merge several hosts into a chart and Markdown table::

    python tools/sprtz_fire_benchmark.py report host1/fire_benchmark.csv \\
        host2/fire_benchmark.csv --output docs/assets/fire_scaling --title "..."
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import os
import platform
import shutil
import subprocess
import sys
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCENARIO = REPO / "examples" / "wildfire_scenario.json"
sys.path.insert(0, str(REPO / "tools"))

from sprtzpp_compare import compare_path  # noqa: E402

LOGGER = logging.getLogger("sprtz.fire_benchmark")
LOG_FORMAT = "%(asctime)s +%(relativeCreated).0fms %(levelname)s %(message)s"
# Python and C++ fire products are bit-identical for the same RNG stream.
PARITY_TOLERANCE = 1e-9


@dataclass
class Variant:
    implementation: str
    name: str
    rng_mode: str = "numpy"
    threads: int = 1
    ranks: int = 1
    gpu: str = ""
    reference: str = "python/serial"
    seconds: float = float("nan")
    status: int = -1
    speedup: float = float("nan")
    parity: str = "n/a"
    max_abs_diff: float = float("nan")
    extra: dict = field(default_factory=dict)

    @property
    def key(self) -> str:
        return f"{self.implementation}/{self.name}"


def write_scenario(path: Path, nx: int, realizations: int, hours: float, rng_mode: str) -> None:
    """Scale the didactic scenario: square grid centred on the metadata origin."""
    cfg = json.loads(SCENARIO.read_text(encoding="utf-8"))
    dx = float(cfg["grid"]["dx"])
    half = (nx - 1) / 2.0 * dx
    cfg["grid"].update(nx=nx, ny=nx, x0=-half, y0=-half)
    cfg["fire"].update(realizations=realizations, t_max_seconds=hours * 3600.0, rng_mode=rng_mode)
    # Keep the row/col ignition at the same geographic place on the new grid.
    shift = int(round((half - 8000.0) / dx))
    for ign in cfg["fire"]["ignitions"]:
        if ign.get("row") is not None:
            ign["row"] = int(ign["row"]) + shift
            ign["col"] = int(ign["col"]) + shift
    path.write_text(json.dumps(cfg, indent=2) + "\n", encoding="utf-8")


def mpi_launcher(ranks: int) -> list[str] | None:
    launcher = os.environ.get("MPIEXEC") or shutil.which("mpiexec") or shutil.which("mpirun")
    if launcher is None:
        return None
    parts = launcher.split()
    if len(parts) == 1:
        probe = subprocess.run([parts[0], "--version"], capture_output=True, text=True, check=False)
        if "Open MPI" in probe.stdout + probe.stderr or "OpenRTE" in probe.stdout:
            parts.append("--oversubscribe")
    return [*parts, "-n", str(ranks)]


def build_variants(args: argparse.Namespace, has_mpi: bool) -> list[Variant]:
    threads = [int(t) for t in args.threads.split(",") if t.strip()]
    top = max(threads)
    # Python variants define the references; different RNG streams (parallel
    # mode, MPI seed + rank) are statistically, not bitwise, equivalent.
    out = [Variant("python", "serial", reference=""), Variant("python", "serial-parallel-rng", rng_mode="parallel", reference="")]
    if has_mpi and args.ranks > 1:
        out.append(Variant("python", f"mpi{args.ranks}", ranks=args.ranks, reference=""))
    if args.sprtzpp:
        out.append(Variant("cpp", "serial"))
        out.append(Variant("cpp", f"openmp{top}", threads=top))
        for t in threads:
            out.append(Variant("cpp", f"parallel-rng-omp{t}", rng_mode="parallel", threads=t, reference="python/serial-parallel-rng"))
        if has_mpi and args.ranks > 1:
            out.append(Variant("cpp", f"mpi{args.ranks}", ranks=args.ranks, reference=f"python/mpi{args.ranks}"))
            if top > 1:
                per = max(1, top // args.ranks)
                out.append(
                    Variant("cpp", f"mpi{args.ranks}x{per}-parallel-rng", rng_mode="parallel", ranks=args.ranks, threads=per, reference="")
                )
        if args.gpu:
            out.append(Variant("cpp", args.gpu, rng_mode="parallel", gpu=args.gpu, reference="python/serial-parallel-rng"))
    return out


def command_for(v: Variant, args: argparse.Namespace, config: Path, out: Path) -> list[str]:
    if v.implementation == "python":
        cmd = [sys.executable, "-m", "sprtz", "run", str(config), "--backend", "firefront", "--output-dir", str(out)]
        if v.ranks > 1:
            cmd += ["--parallel", "mpi"]
    else:
        cmd = [str(Path(args.sprtzpp).resolve()), "run", str(config), "--backend", "firefront", "--output-dir", str(out)]
        if v.ranks > 1:
            cmd += ["--parallel", "mpi"]
        if v.gpu:
            cmd += ["--gpu-backend", v.gpu]
    if v.ranks > 1:
        launcher = mpi_launcher(v.ranks)
        assert launcher is not None
        cmd = [*launcher, *cmd]
    return cmd


def run_variant(v: Variant, args: argparse.Namespace, configs: dict[str, Path], root: Path) -> Path:
    out = root / v.key.replace("/", "_")
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(v.threads)
    env["PYTHONPATH"] = f"{REPO / 'src'}{os.pathsep}{env.get('PYTHONPATH', '')}"
    env.setdefault("OMPI_MCA_rmaps_base_oversubscribe", "1")
    best = float("inf")
    status = 0
    for _ in range(max(1, args.repeat)):
        shutil.rmtree(out, ignore_errors=True)
        with (root / f"{out.name}.log").open("w", encoding="utf-8") as log:
            t0 = time.perf_counter()
            done = subprocess.run(command_for(v, args, configs[v.rng_mode], out), stdout=log, stderr=subprocess.STDOUT, env=env, check=False)
            elapsed = time.perf_counter() - t0
        status = done.returncode
        if status != 0:
            break
        best = min(best, elapsed)
    v.status = status
    v.seconds = best if status == 0 else float("nan")
    LOGGER.info("%-34s %8.3f s (exit %d)", v.key, v.seconds, status)
    return out


def check_parity(v: Variant, outputs: dict[str, Path]) -> None:
    if not v.reference or v.reference not in outputs or v.key == v.reference or v.status != 0:
        return
    reports = compare_path(outputs[v.reference], outputs[v.key], rtol=PARITY_TOLERANCE, atol=PARITY_TOLERANCE)
    v.parity = "ok" if reports and all(r.ok for r in reports) else "FAIL"
    v.max_abs_diff = max((r.max_abs for r in reports), default=float("nan"))


def plot(variants: list[Variant], path: Path, title: str) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        LOGGER.warning("matplotlib unavailable; skipping chart")
        return
    rows = [v for v in variants if v.status == 0]
    fig, ax = plt.subplots(figsize=(8.5, 0.42 * len(rows) + 1.6), constrained_layout=True)
    colors = ["#3b6ea8" if v.implementation == "python" else "#d9822b" for v in rows]
    ax.barh([v.key for v in rows], [v.seconds for v in rows], color=colors)
    for i, v in enumerate(rows):
        ax.text(v.seconds, i, f"  {v.seconds:.2f} s  ×{v.speedup:.1f}", va="center", fontsize=8)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlabel("wall-clock seconds (log scale, lower is better)")
    ax.set_title(title, fontsize=10)
    ax.grid(axis="x", alpha=0.3)
    fig.savefig(path, dpi=150)
    plt.close(fig)


# Series colours: implementation identity (Python blue, C++ orange).
REPORT_COLORS = {"python": "#2a78d6", "cpp": "#eb6834"}


def _report_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return [row for row in csv.DictReader(fh) if row["seconds"] not in ("nan", "")]


def report(csv_paths: list[Path], output_prefix: Path, title: str) -> None:
    """Merge per-host ``fire_benchmark.csv`` files into a Markdown table and a
    small-multiple chart (one panel per host, speed-up over Python serial)."""
    hosts = [(path, _report_rows(path)) for path in csv_paths]
    lines = ["| Host | Variant | Threads x ranks | Seconds | Speed-up | Parity |", "| --- | --- | ---: | ---: | ---: | --- |"]
    for _, rows in hosts:
        for row in rows:
            label = f"{'Python' if row['implementation'] == 'python' else 'C++'} {row['variant']}"
            lines.append(
                f"| {row['host']} | {label} | {row['threads']} x {row['ranks']} | {float(row['seconds']):.2f} | "
                f"{float(row['speedup']):.1f}x | {row['parity']} |"
            )
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    output_prefix.with_suffix(".md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        LOGGER.warning("matplotlib unavailable; skipping report chart")
        return
    n = len(hosts)
    height = max(len(rows) for _, rows in hosts) * 0.24 + 1.2
    fig, axes = plt.subplots(1, n, figsize=(3.6 * n, height), sharex=True, constrained_layout=True, squeeze=False)
    for ax, (_, rows) in zip(axes[0], hosts):
        labels = [f"{'Py' if r['implementation'] == 'python' else 'C++'} {r['variant']}" for r in rows]
        values = [float(r["speedup"]) for r in rows]
        ax.barh(labels, values, color=[REPORT_COLORS.get(r["implementation"], "#777777") for r in rows], height=0.7)
        for i, v in enumerate(values):
            ax.text(v, i, f" {v:.1f}x", va="center", fontsize=7, color="#333333")
        ax.axvline(1.0, color="#999999", linewidth=0.8)
        ax.invert_yaxis()
        ax.set_xscale("log")
        ax.tick_params(axis="y", labelsize=7)
        ax.tick_params(axis="x", labelsize=7)
        ax.set_title(rows[0]["host"] if rows else "", fontsize=9)
        ax.grid(axis="x", alpha=0.25)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0][0].set_xlabel("speed-up over Python serial (log)", fontsize=8)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in REPORT_COLORS.values()]
    fig.legend(handles, ["Python", "C++"], loc="outside upper right", fontsize=8, frameon=False, ncols=2)
    fig.suptitle(title, fontsize=10)
    fig.savefig(output_prefix.with_suffix(".png"), dpi=150)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    if argv is None:
        argv = sys.argv[1:]
    if argv and argv[0] == "report":
        rparser = argparse.ArgumentParser(description="Merge fire_benchmark.csv files into a chart and Markdown table")
        rparser.add_argument("csv", nargs="+", help="per-host fire_benchmark.csv files")
        rparser.add_argument("--output", required=True, help="output prefix (writes .png and .md)")
        rparser.add_argument("--title", default="SpritzFire scaling")
        rargs = rparser.parse_args(argv[1:])
        logging.basicConfig(level=logging.INFO, format=LOG_FORMAT)
        report([Path(c) for c in rargs.csv], Path(rargs.output), rargs.title)
        return 0
    parser = argparse.ArgumentParser(description="SpritzFire Python/C++ parallel scaling benchmark")
    parser.add_argument("--output-dir", default=str(REPO / "data" / "output" / "fire_benchmark"))
    parser.add_argument("--nx", type=int, default=401, help="grid cells per side (100 m cells)")
    parser.add_argument("--realizations", type=int, default=64)
    parser.add_argument("--hours", type=float, default=6.0)
    parser.add_argument("--threads", default="1,2,4,8", help="comma-separated OpenMP thread counts for the parallel-RNG sweep")
    parser.add_argument("--ranks", type=int, default=4, help="MPI ranks (0 or 1 disables MPI runs)")
    parser.add_argument("--sprtzpp", default=None, help="sprtzpp executable")
    parser.add_argument("--gpu", default="", help="add a C++ GPU run, e.g. cuda")
    parser.add_argument("--repeat", type=int, default=1, help="runs per variant; the best time is kept")
    parser.add_argument("--label", default=platform.node().split(".")[0], help="host label for the chart title")
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format=LOG_FORMAT)
    root = Path(args.output_dir)
    root.mkdir(parents=True, exist_ok=True)
    configs = {mode: root / f"scenario_{mode}.json" for mode in ("numpy", "parallel")}
    for mode, path in configs.items():
        write_scenario(path, args.nx, args.realizations, args.hours, mode)
    has_mpi = mpi_launcher(2) is not None
    try:
        import mpi4py  # noqa: F401
    except Exception:
        has_mpi = False
    variants = build_variants(args, has_mpi)
    LOGGER.info("SpritzFire benchmark on %s: %dx%d cells, %d realizations, %.1f h", args.label, args.nx, args.nx, args.realizations, args.hours)
    outputs: dict[str, Path] = {}
    for v in variants:
        outputs[v.key] = run_variant(v, args, configs, root)
    base = next((v.seconds for v in variants if v.key == "python/serial"), float("nan"))
    for v in variants:
        v.speedup = base / v.seconds if v.seconds == v.seconds and v.seconds > 0 else float("nan")
        check_parity(v, outputs)
        LOGGER.info("%-34s speed-up %6.1fx parity %s", v.key, v.speedup, v.parity)
    meta = {
        "host": args.label,
        "platform": platform.platform(),
        "cpus": os.cpu_count(),
        "nx": args.nx,
        "realizations": args.realizations,
        "hours": args.hours,
    }
    with (root / "fire_benchmark.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["host", "implementation", "variant", "rng_mode", "threads", "ranks", "seconds", "speedup", "parity", "max_abs_diff"])
        for v in variants:
            writer.writerow([args.label, v.implementation, v.name, v.rng_mode, v.threads, v.ranks, f"{v.seconds:.4f}", f"{v.speedup:.3f}", v.parity, v.max_abs_diff])
    (root / "fire_benchmark.json").write_text(json.dumps({"meta": meta, "variants": [asdict(v) for v in variants]}, indent=2) + "\n")
    if args.plot:
        plot(variants, root / "fire_benchmark.png", f"SpritzFire {args.nx}x{args.nx}, {args.realizations} realizations, {args.hours:g} h — {args.label}")
    for v in variants:
        if v.key in outputs:
            for nc in outputs[v.key].glob("*.csv"):
                nc.unlink()
    failures = [v.key for v in variants if v.status != 0 or v.parity == "FAIL"]
    if failures:
        LOGGER.error("failed or non-matching variants: %s", ", ".join(failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

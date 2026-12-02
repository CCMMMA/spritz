#!/usr/bin/env python3
"""MPI strong-scaling benchmark for the C++ ``sprtzpp`` models, with and without GPUs.

The benchmark runs the four ``sprtzpp`` workloads of
``tools/sprtzpp_openmp_scaling.py`` (SpritzWRF -> SpritzMet, Spritz particles,
Spritz Gaussian and SpritzFire) under an MPI launcher over a list of rank
counts, ``--threads-per-rank`` OpenMP threads each (default 1, one rank per
core). ``--gpu`` adds ``--gpu-backend cuda``: every rank selects CUDA device
``rank % devices`` of its node. Models without CUDA kernels (particles) run on
the CPU in both variants.

Every product of an ``N``-rank run is compared with the 1-rank product of the
same variant, and every GPU product with the 1-rank CPU product, using
``tools/sprtzpp_compare.py`` (``rtol = atol = 1e-9``): MPI and CUDA must not
change results. The median wall-clock time of ``--repeat`` runs gives the
speed-up ``S(N) = T(1) / T(N)`` and the efficiency ``E(N) = S(N) / N``, both
relative to the 1-rank run of the same variant; ``speedup_vs_cpu1`` is
relative to the 1-rank CPU run. Results are written to ``scaling.csv`` and
``scaling.json``.

Example (inside a two-node Slurm allocation, 32 cores per node)::

    python tools/sprtzpp_mpi_scaling.py --sprtzpp build/sprtzpp/sprtzpp \\
        --ranks 1,2,4,8,16,32,64 --repeat 3 --launcher "mpiexec --map-by core --bind-to core" \\
        --output-dir data/output/mpi_scaling/cpu --label purplejeans-cpu

``report`` draws speed-up, efficiency and wall-time charts from one or more
``scaling.csv`` files (colour = model, solid = CPU, dashed = GPU)::

    python tools/sprtzpp_mpi_scaling.py report cpu/scaling.csv gpu/scaling.csv \\
        --output docs/assets/mpi_scaling/purplejeans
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
from dataclasses import asdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

from sprtzpp_openmp_scaling import (  # noqa: E402
    MODEL_COLORS,
    MODEL_NAMES,
    MODELS,
    PARITY_TOLERANCE,
    Run,
    _utc,
    output_args,
    prepare_inputs,
)
from sprtzpp_compare import compare_path  # noqa: E402

LOGGER = logging.getLogger("sprtz.mpi_scaling")
LOG_FORMAT = "%(asctime)s +%(relativeCreated).0fms %(levelname)s %(message)s"
# Models with CUDA kernels; the others ignore --gpu-backend.
GPU_MODELS = ("spritzmet", "gaussian", "spritzfire")


def run_model(args: argparse.Namespace, binary: Path, model: str, base: list[str], ranks: int, root: Path) -> tuple[Run, Path]:
    """Run one model ``--repeat`` times on ``ranks`` MPI ranks; return timings and the product folder."""
    run = Run(model, ranks)
    tag = f"{model}_np{ranks}"
    out = root / tag
    env = dict(os.environ)
    # Step 1: one OpenMP team per rank; the launcher binds each rank to its cores.
    env.update(OMP_NUM_THREADS=str(args.threads_per_rank), OMP_DYNAMIC="false")
    if args.threads_per_rank > 1:
        env.update(OMP_PROC_BIND="close", OMP_PLACES="cores")
    launcher = shlex.split(args.launcher)
    extra = ["--parallel", "mpi", "--threads", str(args.threads_per_rank)]
    if args.gpu:
        extra += ["--gpu-backend", "cuda"]
    retries = max(0, args.retries)
    k = 0
    while k < max(1, args.repeat):
        shutil.rmtree(out, ignore_errors=True)
        out.mkdir(parents=True)
        cmd = [*launcher, "-n", str(ranks), str(binary), "--verbose", *base, *output_args(model, out), *extra]
        with (root / f"{tag}_r{k}.log").open("w", encoding="utf-8") as log:
            log.write("# " + " ".join(shlex.quote(c) for c in cmd) + "\n")
            log.flush()
            t0 = time.perf_counter()
            proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
            try:
                returncode = proc.wait(timeout=args.timeout)
            except subprocess.TimeoutExpired:
                # Step 2: a launch that hangs (for example ranks stuck in
                # MPI start-up) is stopped and repeated; it is not timed.
                # SIGTERM first lets the launcher tear down its remote ranks.
                proc.terminate()
                try:
                    proc.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait()
                if retries > 0:
                    retries -= 1
                    LOGGER.warning("%s ranks=%d run %d timed out after %.0f s; retrying", model, ranks, k, args.timeout)
                    continue
                LOGGER.error("%s ranks=%d run %d timed out after %.0f s, see %s", model, ranks, k, args.timeout, log.name)
                run.status = 124
                break
            elapsed = time.perf_counter() - t0
        run.status = returncode
        if returncode != 0:
            LOGGER.error("%s ranks=%d failed (exit %d), see %s", model, ranks, returncode, log.name)
            break
        run.seconds.append(elapsed)
        k += 1
    LOGGER.info("%-10s ranks=%-3d median %8.3f s  runs %s", model, ranks, run.median, " ".join(f"{s:.3f}" for s in run.seconds))
    return run, out


def check_parity(run: Run, reference: Path, candidate: Path) -> None:
    if run.status != 0:
        return
    reports = compare_path(reference, candidate, rtol=PARITY_TOLERANCE, atol=PARITY_TOLERANCE)
    run.parity = "ok" if reports and all(r.ok for r in reports) else "FAIL"
    run.max_abs_diff = max((r.max_abs for r in reports), default=float("nan"))
    for r in reports:
        if not r.ok:
            LOGGER.error("parity %s ranks=%d: %s", run.model, run.threads, r)


def write_tables(runs: list[Run], root: Path, args: argparse.Namespace, cpu_parity: dict[str, str]) -> Path:
    base = {r.model: r.median for r in runs if r.threads == 1}
    cpu1 = _cpu_reference(args.cpu_reference)
    rows = []
    for r in runs:
        t1 = base.get(r.model, float("nan"))
        ok = r.median == r.median and r.median > 0
        speedup = t1 / r.median if ok else float("nan")
        ref = cpu1.get(r.model, t1 if not args.gpu else float("nan"))
        rows.append({"host": args.label, "variant": "gpu" if args.gpu else "cpu", "model": r.model, "ranks": r.threads,
                     "threads_per_rank": args.threads_per_rank, "median_s": round(r.median, 4), "best_s": round(r.best, 4),
                     "runs": len(r.seconds), "speedup": round(speedup, 4), "efficiency": round(speedup / r.threads, 4),
                     "speedup_vs_cpu1": round(ref / r.median, 4) if ok else float("nan"), "parity": r.parity,
                     "parity_vs_cpu": cpu_parity.get(r.model, "n/a") if r.threads == 1 else "", "max_abs_diff": r.max_abs_diff,
                     "status": r.status})
    path = root / "scaling.csv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    meta = {"host": args.label, "platform": platform.platform(), "cpu_count": os.cpu_count(), "launcher": args.launcher,
            "gpu": args.gpu, "rng_mode": args.rng_mode, "runs": [asdict(r) for r in runs], "rows": rows}
    (root / "scaling.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return path


def _cpu_reference(path: Path | None) -> dict[str, float]:
    """1-rank CPU medians from a previous CPU ``scaling.csv`` (GPU speed-up versus CPU)."""
    if path is None or not Path(path).exists():
        return {}
    with Path(path).open(encoding="utf-8") as fh:
        return {r["model"]: float(r["median_s"]) for r in csv.DictReader(fh) if r["ranks"] == "1" and r["median_s"] not in ("", "nan")}


def read_rows(paths: list[Path]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for p in paths:
        with Path(p).open(encoding="utf-8") as fh:
            rows.extend(csv.DictReader(fh))
    return rows


def plot(rows: list[dict[str, str]], prefix: Path, title: str) -> list[Path]:
    """Speed-up, efficiency and wall-time charts: colour = model, line style = CPU (solid) / GPU (dashed)."""
    try:
        import matplotlib  # noqa: PLC0415

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt  # noqa: PLC0415
    except ImportError:
        LOGGER.warning("matplotlib not installed; skipping charts")
        return []
    styles = {"cpu": "-", "gpu": (0, (5, 2))}
    markers = {"cpu": "o", "gpu": "s"}
    series: dict[tuple[str, str, str], list[tuple[int, float, float, float]]] = {}
    for r in rows:
        if r["median_s"] in ("", "nan") or r["status"] != "0":
            continue
        key = (r["model"], r["variant"], r["host"])
        series.setdefault(key, []).append((int(r["ranks"]), float(r["speedup"]), float(r["efficiency"]), float(r["median_s"])))
    hosts = list(dict.fromkeys(r["host"] for r in rows))
    ranks = sorted({int(r["ranks"]) for r in rows})
    models = [m for m in MODELS if any(k[0] == m for k in series)]
    written = []
    charts = (("speedup", 1, "speed-up  T(1) / T(N)"), ("efficiency", 2, "parallel efficiency  S(N) / N"), ("time", 3, "wall-clock time (s)"))
    for kind, idx, ylabel in charts:
        fig, ax = plt.subplots(figsize=(7.2, 4.8), dpi=150)
        if kind == "speedup":
            ax.plot(ranks, ranks, color="#a3a29d", linestyle=(0, (2, 2)), linewidth=1, label="ideal")
        elif kind == "efficiency":
            ax.axhline(1.0, color="#a3a29d", linestyle=(0, (2, 2)), linewidth=1, label="ideal")
        for model in models:
            for variant in ("cpu", "gpu"):
                for host in hosts:
                    pts = sorted(series.get((model, variant, host), []))
                    if not pts:
                        continue
                    label = f"{MODEL_NAMES.get(model, model)} ({variant.upper()}{'' if len(hosts) <= 2 else ', ' + host})"
                    ax.plot([p[0] for p in pts], [p[idx] for p in pts], color=MODEL_COLORS.get(model, "#52514e"),
                            linestyle=styles[variant], marker=markers[variant], markersize=4.5, linewidth=1.8, label=label)
        ax.set_xscale("log", base=2)
        if kind == "time":
            ax.set_yscale("log")
        ax.set_xticks(ranks)
        ax.set_xticklabels([str(t) for t in ranks])
        ax.set_xlabel("MPI processes (one per core)", color="#52514e")
        ax.set_ylabel(ylabel, color="#52514e")
        if kind == "speedup":
            ax.set_ylim(0, max(ranks) * 1.05)
        elif kind == "efficiency":
            ax.set_ylim(0, 1.15)
        ax.grid(True, color="#e6e5e0", linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#a3a29d")
        ax.tick_params(colors="#52514e")
        ax.set_title(f"{title}: {dict(speedup='speed-up', efficiency='efficiency', time='wall-clock time')[kind]}", color="#0b0b0b", fontsize=11)
        ax.legend(fontsize=6.5, frameon=False, ncol=2, loc="upper left" if kind == "speedup" else ("lower left" if kind == "efficiency" else "upper right"))
        fig.tight_layout()
        path = Path(f"{prefix}_{kind}.png")
        path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path, facecolor="#fcfcfb")
        plt.close(fig)
        written.append(path)
    return written


def markdown(rows: list[dict[str, str]]) -> str:
    """One table per variant: median seconds per rank count, S and E at the largest count."""
    out = []
    ranks = sorted({int(r["ranks"]) for r in rows})
    for variant in dict.fromkeys(r["variant"] for r in rows):
        out.append(f"| Model ({variant.upper()}) | " + " | ".join(str(n) for n in ranks) + f" | S({ranks[-1]}) | E({ranks[-1]}) | parity |")
        out.append("| --- | " + " | ".join("---:" for _ in ranks) + " | ---: | ---: | --- |")
        for model in MODELS:
            sel = {int(r["ranks"]): r for r in rows if r["variant"] == variant and r["model"] == model}
            if not sel:
                continue
            last = sel.get(ranks[-1], {})
            times = " | ".join(f"{float(sel[n]['median_s']):.2f}" if n in sel and sel[n]["median_s"] != "nan" else "–" for n in ranks)
            parity = "ok" if all(r["parity"] in ("ok", "n/a") for r in sel.values()) else "FAIL"
            out.append(f"| {MODEL_NAMES.get(model, model)} | {times} | {float(last.get('speedup', 'nan')):.2f} | "
                       f"{float(last.get('efficiency', 'nan')):.2f} | {parity} |")
        out.append("")
    return "\n".join(out)


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    logging.basicConfig(level=logging.INFO, format=LOG_FORMAT)
    if argv and argv[0] == "report":
        rparser = argparse.ArgumentParser(description="draw MPI scaling charts from scaling.csv files")
        rparser.add_argument("csv", nargs="+", type=Path)
        rparser.add_argument("--output", required=True, help="output prefix (writes _speedup.png, _efficiency.png, _time.png and .md)")
        rparser.add_argument("--title", default="sprtzpp MPI scaling")
        rargs = rparser.parse_args(argv[1:])
        rows = read_rows(rargs.csv)
        for p in plot(rows, Path(rargs.output), rargs.title):
            LOGGER.info("chart: %s", p)
        Path(f"{rargs.output}.md").write_text(markdown(rows), encoding="utf-8")
        return 0
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sprtzpp", type=Path, required=True, help="sprtzpp executable (CUDA build for --gpu)")
    parser.add_argument("--output-dir", type=Path, default=REPO / "data" / "output" / "mpi_scaling")
    parser.add_argument("--ranks", default="1,2,4,8,16,32,64", help="comma-separated MPI rank counts (must include 1)")
    parser.add_argument("--threads-per-rank", type=int, default=1)
    parser.add_argument("--launcher", default="mpiexec --map-by core --bind-to core", help="MPI launcher; '-n N' is appended")
    parser.add_argument("--gpu", action="store_true", help="run with --gpu-backend cuda")
    parser.add_argument("--cpu-reference", type=Path, help="CPU scaling.csv: GPU parity and speed-up versus the 1-rank CPU run")
    parser.add_argument("--models", default=",".join(MODELS), help=f"comma-separated subset of {','.join(MODELS)}")
    parser.add_argument("--repeat", type=int, default=3, help="runs per rank count; the median is reported")
    parser.add_argument("--timeout", type=float, default=1800.0, help="seconds before a run is killed")
    parser.add_argument("--retries", type=int, default=2, help="timed-out runs repeated before the point fails")
    parser.add_argument("--wrf-dir", default=str(REPO / "data" / "wrf" / "d03"))
    parser.add_argument("--wrf-date", type=_utc, default=_utc("20240731Z1000"), help="first WRF frame, YYYYMMDDZhhmm")
    parser.add_argument("--wrf-hours", type=int, default=24)
    parser.add_argument("--dispersion-nx", type=int, default=401, help="use case 02 grid cells per side (100 m cells)")
    parser.add_argument("--particles", type=int, default=2000000, help="particles released per output interval")
    parser.add_argument("--fire-nx", type=int, default=801)
    parser.add_argument("--fire-realizations", type=int, default=128)
    parser.add_argument("--fire-hours", type=float, default=12.0)
    parser.add_argument("--rng-mode", choices=("parallel", "numpy"), default="parallel")
    parser.add_argument("--label", default=platform.node().split(".")[0])
    parser.add_argument("--keep-products", action="store_true", help="keep every product (default: only 1-rank products)")
    args = parser.parse_args(argv)
    args.models = [m for m in args.models.split(",") if m]
    if set(args.models) - set(MODELS):
        parser.error(f"unknown models: {sorted(set(args.models) - set(MODELS))}")
    ranks = sorted({int(t) for t in args.ranks.split(",") if t.strip()})
    if ranks[0] != 1:
        parser.error("--ranks must include 1 (the speed-up reference)")
    root = args.output_dir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    binary = args.sprtzpp.resolve()
    LOGGER.info("host %s, sprtzpp %s, ranks %s x %d threads, gpu %s, launcher %r", args.label, binary, ranks, args.threads_per_rank,
                args.gpu, args.launcher)
    commands = prepare_inputs(args, root)
    runs: list[Run] = []
    cpu_parity: dict[str, str] = {}
    cpu_root = args.cpu_reference.parent if args.cpu_reference else None
    for model in args.models:
        if args.gpu and model not in GPU_MODELS:
            LOGGER.info("%s has no CUDA kernels; skipped in the GPU variant", model)
            continue
        reference: Path | None = None
        for n in ranks:
            run, out = run_model(args, binary, model, commands[model], n, root)
            runs.append(run)
            if n == 1:
                reference = out
                # Step 2: CUDA must reproduce the CPU product.
                if cpu_root is not None and (cpu_root / f"{model}_np1").exists() and run.status == 0:
                    reps = compare_path(cpu_root / f"{model}_np1", out, rtol=PARITY_TOLERANCE, atol=PARITY_TOLERANCE)
                    cpu_parity[model] = "ok" if reps and all(r.ok for r in reps) else "FAIL"
                    LOGGER.info("%s GPU vs CPU parity: %s", model, cpu_parity[model])
            elif reference is not None:
                check_parity(run, reference, out)
                if not args.keep_products:
                    shutil.rmtree(out, ignore_errors=True)
    csv_path = write_tables(runs, root, args, cpu_parity)
    rows = read_rows([csv_path])
    (root / "scaling.md").write_text(markdown(rows), encoding="utf-8")
    LOGGER.info("table:\n%s", markdown(rows))
    return 0 if all(r.status == 0 and r.parity in ("ok", "n/a") for r in runs) else 1


if __name__ == "__main__":
    raise SystemExit(main())

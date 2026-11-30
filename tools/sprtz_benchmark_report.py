#!/usr/bin/env python3
"""Render the performance charts of ``docs/performance.md``.

Inputs are the directories written by ``tools/sprtz_parallel_benchmark.py``
(one per host: ``<root>/<host>/matrix``, ``scale_w*``, ``scale_r*``) and the
use-case timing table ``docs/assets/data/usecase_before_after.csv``.
Outputs (PNG, light surface) go to ``--output-dir``:

* ``performance[_compute]_matrix.png``  wall-clock per execution mode, one panel per host;
* ``performance[_compute]_scaling.png`` speed-up vs workers (C++ OpenMP, Python processes);
* ``performance_usecases.png`` use-case wall-clock before/after optimisation.

A Markdown summary table is written to ``performance_tables.md``.
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
from pathlib import Path

LOGGER = logging.getLogger("sprtz.benchmark_report")
REPO = Path(__file__).resolve().parents[1]
# Validated categorical slots (blue, orange, aqua) on a #fcfcfb surface.
SURFACE = "#fcfcfb"
COLORS = {"python": "#2a78d6", "cpp": "#eb6834", "third": "#1baf7a"}
INK, MUTED, GRID = "#1f2328", "#5b6470", "#e3e5e8"
BEFORE = "#b7bcc3"


def _style(ax) -> None:
    ax.set_facecolor(SURFACE)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def _load(path: Path) -> dict | None:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def matrix_chart(hosts: dict[str, dict], out: Path, plt, heading: str) -> None:
    fig, axes = plt.subplots(1, len(hosts), figsize=(4.2 * len(hosts), 4.6), sharey=False, facecolor=SURFACE)
    axes = [axes] if len(hosts) == 1 else list(axes)
    for ax, (host, data) in zip(axes, hosts.items()):
        rows = [r for r in data["results"] if r["exit_code"] == 0]
        labels = [f"{r['mode']} {r['ranks']}×{r['workers']}" for r in rows]
        ax.barh(range(len(rows)), [r["seconds"] for r in rows], height=0.7,
                color=[COLORS[r["implementation"]] for r in rows], edgecolor=SURFACE, linewidth=2)
        for i, r in enumerate(rows):
            ax.text(r["seconds"], i, f"  {r['seconds']:.1f} s ({r['speedup']:.1f}×)", va="center", fontsize=7, color=INK)
        ax.set_yticks(range(len(rows)), labels, fontsize=8, color=INK)
        ax.invert_yaxis()
        ax.set_xlabel("wall-clock seconds", fontsize=8, color=MUTED)
        ax.set_title(f"{host}\n{data.get('cpu_count')} logical CPUs", fontsize=10, color=INK, loc="left")
        ax.set_xlim(0, max(r["seconds"] for r in rows) * 1.45)
        _style(ax)
    handles = [plt.Rectangle((0, 0), 1, 1, color=COLORS[k]) for k in ("python", "cpp")]
    fig.legend(handles, ["Python (sprtz)", "C++ (sprtzpp)"], loc="upper right", frameon=False, fontsize=8)
    grid = next(iter(hosts.values()))["grid"]
    fig.suptitle(
        f"{heading}: SpritzWRF → SpritzMet, {grid['hours']} h, {grid['nx']}×{grid['ny']}×6; speed-up vs Python serial",
        x=0.01, ha="left", fontsize=11, color=INK,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(out, dpi=130, facecolor=SURFACE)
    plt.close(fig)


def scaling_chart(scaling: dict[str, dict[str, list[tuple[int, float]]]], out: Path, plt) -> None:
    fig, axes = plt.subplots(1, len(scaling), figsize=(4.2 * len(scaling), 3.6), sharey=True, facecolor=SURFACE)
    axes = [axes] if len(scaling) == 1 else list(axes)
    for ax, (host, series) in zip(axes, scaling.items()):
        for key, label in (("cpp-openmp", "C++ OpenMP"), ("python-processes", "Python processes")):
            pts = sorted(series.get(key, []))
            if not pts:
                continue
            color = COLORS["cpp" if key.startswith("cpp") else "python"]
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color=color, linewidth=2, marker="o", markersize=5,
                    markeredgecolor=SURFACE, markeredgewidth=1.5, label=label)
            ax.annotate(label, (pts[-1][0], pts[-1][1]), xytext=(4, 0), textcoords="offset points",
                        fontsize=7, color=INK, va="center")
        ax.set_xscale("log", base=2)
        ticks = sorted({p[0] for pts in series.values() for p in pts})
        ax.set_xticks(ticks, [str(t) for t in ticks])
        ax.minorticks_off()
        ax.set_xlabel("workers per rank", fontsize=8, color=MUTED)
        ax.set_title(host, fontsize=10, color=INK, loc="left")
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        _style(ax)
    axes[0].set_ylabel("speed-up vs Python serial", fontsize=8, color=MUTED)
    axes[-1].legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(out, dpi=130, facecolor=SURFACE)
    plt.close(fig)


def usecase_chart(csv_path: Path, out: Path, plt) -> None:
    rows = list(csv.DictReader(csv_path.open()))
    fig, ax = plt.subplots(figsize=(8.4, 0.42 * len(rows) + 1.6), facecolor=SURFACE)
    for i, r in enumerate(rows):
        before, after = float(r["before_s"]), float(r["after_s"])
        color = COLORS["cpp" if r["implementation"] == "C++" else "python"]
        ax.barh(i - 0.18, before, height=0.34, color=BEFORE, edgecolor=SURFACE, linewidth=1)
        ax.barh(i + 0.18, after, height=0.34, color=color, edgecolor=SURFACE, linewidth=1)
        ax.text(after, i + 0.18, f"  {after:.1f} s ({before / after:.1f}× faster)", va="center", fontsize=7, color=INK)
    ax.set_yticks(range(len(rows)), [f"{r['use_case']} · {r['implementation']} {r['mode']}" for r in rows], fontsize=8, color=INK)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlabel("wall-clock seconds (log scale), Apple M4 Max", fontsize=8, color=MUTED)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (BEFORE, COLORS["python"], COLORS["cpp"])]
    ax.legend(handles, ["before (0.4.4 HEAD)", "after, Python", "after, C++"], frameon=False, fontsize=8,
              loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3)
    ax.set_title("Use-case wall-clock before and after the optimisation campaign", fontsize=10, color=INK, loc="left")
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=130, facecolor=SURFACE)
    plt.close(fig)


def _collect(roots: list[tuple[Path, str]], matrix_name: str, sweep_glob: str):
    hosts: dict[str, dict] = {}
    scaling: dict[str, dict[str, list[tuple[int, float]]]] = {}
    tables: list[str] = []
    for root, label in roots:
        matrix = _load(root / matrix_name / "benchmark.json")
        if matrix is None:
            LOGGER.warning("no %s benchmark under %s", matrix_name, root)
            continue
        hosts[label] = matrix
        series: dict[str, list[tuple[int, float]]] = {}
        for sub in sorted(root.glob(sweep_glob)):
            data = _load(sub / "benchmark.json")
            for r in (data or {}).get("results", []):
                if r["exit_code"] == 0 and r["mode"] in ("openmp", "processes") and r["speedup"]:
                    series.setdefault(f"{r['implementation']}-{r['mode']}", []).append((r["workers"], r["speedup"]))
        scaling[label] = series
        tables.append(f"\n**{label}** ({matrix.get('cpu_count')} logical CPUs, {matrix.get('system')})\n")
        tables.append("| variant | ranks × workers | seconds | speed-up | parity |\n|---|---|---:|---:|---|")
        for r in matrix["results"]:
            speed = f"{r['speedup']:.2f}" if r["speedup"] else "-"
            tables.append(f"| {r['implementation']} {r['mode']} | {r['ranks']} × {r['workers']} | {r['seconds']:.2f} | {speed} | {r['parity']} |")
    return hosts, scaling, tables


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("roots", nargs="+", help="per-host benchmark directories, optionally DIR=Label")
    parser.add_argument("--usecases", type=Path, default=REPO / "docs" / "assets" / "data" / "usecase_before_after.csv")
    parser.add_argument("--output-dir", type=Path, default=REPO / "docs" / "assets")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s +%(relativeCreated).0fms %(message)s",
                        datefmt="%Y-%m-%dT%H:%M:%S%z")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    roots = [(Path(item.split("=", 1)[0]), item.split("=", 1)[1] if "=" in item else Path(item).name) for item in args.roots]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    all_tables: list[str] = []
    # Regime 1: default product (deflate 4, checkpoints); regime 2: compute-bound
    # (400 mass-consistency iterations, uncompressed output).
    for suffix, matrix_name, sweep, heading in (
        ("", "matrix", "scale_w*", "Default product (zlib level 4, checkpoint every 6 frames)"),
        ("_compute", "compute_matrix", "compute_w*", "Compute-bound (400 mass-consistency iterations, deflate 0)"),
    ):
        hosts, scaling, tables = _collect(roots, matrix_name, sweep)
        if hosts:
            matrix_chart(hosts, args.output_dir / f"performance{suffix}_matrix.png", plt, heading)
            all_tables.append(f"\n### {heading}\n")
            all_tables.extend(tables)
        if any(scaling.values()):
            scaling_chart({k: v for k, v in scaling.items() if v}, args.output_dir / f"performance{suffix}_scaling.png", plt)
    if args.usecases.exists():
        usecase_chart(args.usecases, args.output_dir / "performance_usecases.png", plt)
    (args.output_dir / "performance_tables.md").write_text("\n".join(all_tables) + "\n")
    LOGGER.info("wrote charts and tables to %s", args.output_dir)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())

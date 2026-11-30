#!/usr/bin/env python3
"""Summarise Python (sprtz) versus C++ (sprtzpp) use-case parity runs.

Two sub-commands are provided:

``summary``
    Read one or more results folders written by
    ``tools/sprtzpp_usecase_parity.sh`` (``timings.csv`` and ``parity.csv``),
    write a Markdown table with wall-clock times, speed-ups and parity status,
    and optionally a bar chart (PNG/SVG, requires matplotlib).

``diffmap``
    Plot one horizontal slice of the same NetCDF variable from a Python and a
    C++ product side by side with their absolute difference (requires
    netCDF4 and matplotlib).

The tool never contacts the network and only reads the files it is given.
"""

from __future__ import annotations

import argparse
import csv
import logging
import math
import sys
from collections import defaultdict
from pathlib import Path

LOGGER = logging.getLogger("sprtz.tools.sprtzpp_report")

# Display order of the parity-script variants.
VARIANTS = ("serial", "openmp", "mpi", "gpu")


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def normalise_variant(variant: str) -> str:
    """Map parity-script variant labels (``openmp32``, ``mpi4``, ``cuda``...) to a display column."""
    for prefix, column in (("openmp", "openmp"), ("mpi", "mpi"), ("cuda", "gpu"), ("gpu", "gpu")):
        if variant.startswith(prefix):
            return column
    return "serial"


def load_results(folder: Path, label: str) -> tuple[dict, dict]:
    """Return ``timings[(case, impl, variant)] = seconds`` and parity rows per case."""
    timings: dict[tuple[str, str, str], float] = {}
    for row in _read_csv(folder / "timings.csv"):
        if row.get("status", "0") != "0":
            continue
        key = (row["case"], row["implementation"], normalise_variant(row["variant"]))
        timings[key] = float(row["seconds"])
    parity: dict[str, list[dict[str, str]]] = defaultdict(list)
    parity_path = folder / "parity.csv"
    if parity_path.exists():
        for row in _read_csv(parity_path):
            parity[row["case"]].append(row)
    LOGGER.info("%s: %d timing rows, %d parity cases from %s", label, len(timings), len(parity), folder)
    return timings, parity


def _fmt_seconds(value: float | None) -> str:
    return "-" if value is None else f"{value:.1f}"


def _is_ok(row: dict[str, str]) -> bool:
    return str(row.get("ok", "")).strip().lower() in {"1", "true"}


def _max_of(rows: list[dict[str, str]], key: str) -> float:
    values = [float(r[key]) for r in rows if r.get(key) not in (None, "", "nan")]
    return max(values) if values else 0.0


def markdown_summary(timings: dict, parity: dict, platform: str) -> str:
    """Build the Markdown benchmark table for one platform."""
    cases = sorted({key[0] for key in timings})
    lines = [
        f"### {platform}",
        "",
        "| Use case | Python serial (s) | C++ serial (s) | C++ OpenMP (s) | C++ MPI (s) | C++ GPU (s) | Best speed-up | Parity | Products | Max abs. diff |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |",
    ]
    for case in cases:
        py = timings.get((case, "python", "serial"))
        cpp = {v: timings.get((case, "cpp", v)) for v in VARIANTS}
        best = min((t for t in cpp.values() if t), default=None)
        speedup = "-" if not (py and best) else f"{py / best:.1f}x"
        rows = parity.get(case, [])
        status = "-" if not rows else ("pass" if all(_is_ok(r) for r in rows) else "FAIL")
        lines.append(
            f"| {case} | {_fmt_seconds(py)} | {_fmt_seconds(cpp['serial'])} | {_fmt_seconds(cpp['openmp'])} | "
            f"{_fmt_seconds(cpp['mpi'])} | {_fmt_seconds(cpp['gpu'])} | {speedup} | {status} | {len(rows)} | {_max_of(rows, 'max_abs_diff'):.1e} |"
        )
    failures = [(case, r) for case, rows in parity.items() for r in rows if not _is_ok(r)]
    if failures:
        lines += ["", "Products outside tolerance:", ""]
        for case, row in failures:
            lines.append(f"- `{case}` / `{row['variant']}` / `{row['product']}` (max rel {row['max_rel_diff']})")
    return "\n".join(lines) + "\n"


def plot_timings(series: list[tuple[str, dict]], output: Path) -> None:
    """Grouped horizontal bars (log scale) of wall-clock time per use case."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    bars = [("python", "serial", "Python serial", "#2563eb"),
            ("cpp", "serial", "C++ serial", "#d97706"),
            ("cpp", "openmp", "C++ OpenMP", "#b45309"),
            ("cpp", "mpi", "C++ MPI+OpenMP", "#7c2d12"),
            ("cpp", "gpu", "C++ CUDA", "#047857")]
    fig, axes = plt.subplots(1, len(series), figsize=(6.2 * len(series), 5.4), squeeze=False)
    for ax, (platform, timings) in zip(axes[0], series):
        cases = sorted({key[0] for key in timings}, reverse=True)
        present = [b for b in bars if any((c, b[0], b[1]) in timings for c in cases)]
        height = 0.8 / max(len(present), 1)
        for i, (impl, variant, label, colour) in enumerate(present):
            ys = [j + (i - (len(present) - 1) / 2) * height for j in range(len(cases))]
            xs = [timings.get((c, impl, variant), math.nan) for c in cases]
            ax.barh(ys, xs, height=height * 0.92, color=colour, label=label)
        ax.set_yticks(range(len(cases)))
        ax.set_yticklabels(cases)
        ax.set_xscale("log")
        ax.set_xlabel("wall-clock time (s, log scale)")
        ax.set_title(platform, fontsize=11)
        ax.grid(axis="x", which="both", color="#e5e7eb", linewidth=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    handles: dict[str, object] = {}
    for ax in axes[0]:
        for handle, label in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(label, handle)
    fig.legend(list(handles.values()), list(handles.keys()), frameon=False, fontsize=9, loc="lower center", ncol=len(handles))
    fig.suptitle("Sprtz use cases: Python versus C++ (sprtzpp) wall-clock time", fontsize=12)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=130)
    plt.close(fig)
    LOGGER.info("wrote %s", output)


def diffmap(reference: Path, candidate: Path, variable: str, time_index: int, level_index: int, output: Path, title: str) -> None:
    """Python field, C++ field and |difference| for one slice of ``variable``."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from netCDF4 import Dataset

    def _slice(path: Path) -> np.ndarray:
        with Dataset(path) as ds:
            var = ds.variables[variable]
            index: list[int | slice] = []
            for dim in var.dimensions:
                if dim == "time":
                    index.append(time_index)
                elif dim in {"z", "field_z", "level", "height", "zlev"}:
                    index.append(level_index)
                elif len(index) < var.ndim - 2:
                    index.append(0)
                else:
                    index.append(slice(None))
            return np.ma.filled(np.ma.asarray(var[tuple(index)], dtype=float), np.nan)

    a, b = _slice(reference), _slice(candidate)
    diff = np.abs(a - b)
    vmin, vmax = float(np.nanmin(a)), float(np.nanmax(a))
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4))
    for ax, data, label in ((axes[0], a, "Python (sprtz)"), (axes[1], b, "C++ (sprtzpp)")):
        image = ax.imshow(data, origin="lower", vmin=vmin, vmax=vmax, cmap="viridis")
        ax.set_title(label, fontsize=10)
        fig.colorbar(image, ax=ax, shrink=0.8)
    peak = float(np.nanmax(diff)) if np.any(np.isfinite(diff)) else 0.0
    image = axes[2].imshow(diff, origin="lower", cmap="magma", vmin=0.0, vmax=peak if peak > 0 else 1e-12)
    axes[2].set_title(f"|difference| (max {peak:.2e})", fontsize=10)
    fig.colorbar(image, ax=axes[2], shrink=0.8)
    for ax in axes:
        ax.set_xticks([])
        ax.set_yticks([])
    fig.suptitle(title or f"{variable}: Python versus C++", fontsize=12)
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=120)
    plt.close(fig)
    LOGGER.info("wrote %s (max |diff| %.3e)", output, peak)


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    summary = sub.add_parser("summary", help="Markdown table and chart from parity results folders")
    summary.add_argument("results", nargs="+", help="LABEL=FOLDER pairs (folder holds timings.csv/parity.csv)")
    summary.add_argument("--markdown", default=None, help="write the Markdown tables to this file")
    summary.add_argument("--chart", default=None, help="write a timing chart (PNG/SVG) to this file")
    dm = sub.add_parser("diffmap", help="side-by-side Python/C++ field and difference map")
    dm.add_argument("reference")
    dm.add_argument("candidate")
    dm.add_argument("--variable", required=True)
    dm.add_argument("--time-index", type=int, default=0)
    dm.add_argument("--level-index", type=int, default=0)
    dm.add_argument("--title", default="")
    dm.add_argument("--output", required=True)
    args = parser.parse_args(argv)

    if args.command == "diffmap":
        diffmap(Path(args.reference), Path(args.candidate), args.variable, args.time_index, args.level_index, Path(args.output), args.title)
        return 0

    series = []
    text = []
    all_pass = True
    for item in args.results:
        label, _, folder = item.partition("=")
        if not folder:
            label, folder = Path(item).name, item
        timings, parity = load_results(Path(folder), label)
        series.append((label, timings))
        text.append(markdown_summary(timings, parity, label))
        all_pass &= all(_is_ok(r) for rows in parity.values() for r in rows)
    body = "\n".join(text)
    if args.markdown:
        Path(args.markdown).write_text(body, encoding="utf-8")
        LOGGER.info("wrote %s", args.markdown)
    else:
        for line in body.splitlines():
            LOGGER.info("%s", line)
    if args.chart:
        plot_timings(series, Path(args.chart))
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())

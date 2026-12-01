"""Report mode of tools/sprtzpp_openmp_scaling.py (no sprtzpp binary needed)."""

from __future__ import annotations

import csv
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
TOOL = REPO / "tools" / "sprtzpp_openmp_scaling.py"


def _load():
    spec = importlib.util.spec_from_file_location("sprtzpp_openmp_scaling", TOOL)
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(REPO / "tools"))
    sys.modules[spec.name] = module  # dataclasses resolve their module by name
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def _write_csv(path: Path) -> None:
    rows = []
    for model, times in (("spritzmet", [8.0, 4.2, 2.3, 1.4]), ("spritzfire", [4.0, 2.1, 1.1, 0.7])):
        for n, t in zip((1, 2, 4, 8), times):
            s = times[0] / t
            rows.append({"host": "test", "model": model, "threads": n, "median_s": t, "best_s": t, "runs": 3,
                         "speedup": round(s, 4), "efficiency": round(s / n, 4), "parity": "ok" if n > 1 else "n/a",
                         "max_abs_diff": 0.0, "status": 0})
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def test_markdown_table_lists_speedup_and_efficiency(tmp_path: Path) -> None:
    tool = _load()
    path = tmp_path / "scaling.csv"
    _write_csv(path)
    table = tool.markdown(tool._read_rows([path]))
    assert "| test | spritzmet | 8 | 1.400 | 5.71 | 0.71 | ok |" in table
    assert table.count("\n") == 2 + 8


def test_report_mode_writes_charts(tmp_path: Path) -> None:
    pytest.importorskip("matplotlib")
    path = tmp_path / "scaling.csv"
    _write_csv(path)
    prefix = tmp_path / "chart"
    env = dict(os.environ, MPLBACKEND="Agg")
    subprocess.run([sys.executable, str(TOOL), "report", str(path), "--output", str(prefix)], check=True, env=env,
                   capture_output=True)
    for suffix in ("_speedup.png", "_efficiency.png", ".md"):
        assert Path(f"{prefix}{suffix}").stat().st_size > 0


def test_threads_must_include_one(tmp_path: Path) -> None:
    done = subprocess.run([sys.executable, str(TOOL), "--sprtzpp", "missing", "--threads", "2,4", "--output-dir", str(tmp_path)],
                          capture_output=True, text=True)
    assert done.returncode == 2
    assert "must include 1" in done.stderr

"""Report mode of tools/sprtz_fire_benchmark.py (merging per-host CSVs)."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))

from sprtz_fire_benchmark import main  # noqa: E402

HEADER = "host,implementation,variant,rng_mode,threads,ranks,seconds,speedup,parity,max_abs_diff\n"


def _csv(path: Path, host: str) -> Path:
    path.write_text(
        HEADER
        + f"{host},python,serial,numpy,1,1,10.0,1.000,n/a,nan\n"
        + f"{host},cpp,openmp8,numpy,8,1,1.0,10.000,ok,0.0\n"
        + f"{host},cpp,cuda,parallel,1,1,nan,nan,n/a,nan\n",
        encoding="utf-8",
    )
    return path


def test_report_merges_hosts_and_skips_failed_runs(tmp_path: Path) -> None:
    pytest.importorskip("matplotlib")
    a = _csv(tmp_path / "a.csv", "hostA")
    b = _csv(tmp_path / "b.csv", "hostB")
    assert main(["report", str(a), str(b), "--output", str(tmp_path / "out" / "fire"), "--title", "t"]) == 0
    table = (tmp_path / "out" / "fire.md").read_text()
    assert "| hostA | C++ openmp8 | 8 x 1 | 1.00 | 10.0x | ok |" in table
    assert "hostB" in table and "cuda" not in table
    assert (tmp_path / "out" / "fire.png").stat().st_size > 0

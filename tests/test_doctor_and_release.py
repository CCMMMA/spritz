from __future__ import annotations

import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path

from sprtz.doctor import run_diagnostics

ROOT = Path(__file__).resolve().parents[1]


def _repo_pythonpath_env() -> dict[str, str]:
    env = os.environ.copy()
    src = str(ROOT / "src")
    env["PYTHONPATH"] = (
        src if not env.get("PYTHONPATH") else os.pathsep.join((src, env["PYTHONPATH"]))
    )
    return env


def test_doctor_report_is_deterministic_and_ok_for_required_core_dependencies() -> None:
    report = run_diagnostics()
    assert report["component"] == "sprtz.doctor"
    assert report["ok"] is True
    names = {check["name"] for check in report["checks"]}
    assert {"python_version", "numpy", "pyproj", "typed_package"}.issubset(names)


def test_doctor_cli_json() -> None:
    completed = subprocess.run(
        [sys.executable, "-m", "sprtz", "doctor", "--json"],
        check=True,
        text=True,
        capture_output=True,
        env=_repo_pythonpath_env(),
    )
    assert '"component": "sprtz.doctor"' in completed.stdout


def _release_tree(tmp_path: Path) -> Path:
    # Build a throw-away tree holding only the required release files, so the
    # test never deletes build/, dist/ or caches from the developer checkout.
    spec = importlib.util.spec_from_file_location("check_release", ROOT / "scripts" / "check_release.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    tree = tmp_path / "release"
    for item in module.REQUIRED:
        target = tree / item
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text("placeholder\n", encoding="utf-8")
    return tree


def test_release_check_script_passes_clean_tree(tmp_path: Path) -> None:
    tree = _release_tree(tmp_path)
    completed = subprocess.run(
        [sys.executable, "scripts/check_release.py", "--root", str(tree)],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "release check passed" in completed.stdout
    assert re.match(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}[+-]\d{4} \+\d+ms release check passed", completed.stdout)


def test_release_check_rejects_build_artifacts(tmp_path: Path) -> None:
    tree = _release_tree(tmp_path)
    (tree / "build" / "sprtzpp").mkdir(parents=True)
    (tree / "src" / "sprtz" / "__pycache__").mkdir(parents=True)
    completed = subprocess.run(
        [sys.executable, "scripts/check_release.py", "--root", str(tree)],
        cwd=ROOT,
        text=True,
        capture_output=True,
    )
    assert completed.returncode == 1
    assert "generated artifact/cache: build" in completed.stderr
    assert "__pycache__" in completed.stderr
    assert (ROOT / "src").is_dir()

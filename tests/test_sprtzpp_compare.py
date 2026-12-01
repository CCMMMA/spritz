"""Tests for the Python/C++ product comparison tool (tools/sprtzpp_compare.py)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))

from sprtzpp_compare import Report, _angle_diff, _is_direction, _numeric_diff, compare_path  # noqa: E402


def test_direction_variables_are_detected_by_name_and_units():
    assert _is_direction("wind_from_direction", "degree")
    assert _is_direction("wind_from_direction_10m", "degrees")
    assert not _is_direction("wind_speed", "m s-1")
    assert not _is_direction("wind_from_direction", "rad")


def test_angle_difference_wraps_around_north():
    report = Report("x")
    _angle_diff(np.array([359.9999999]), np.array([0.0000001]), None, 0.0, 0.0, 1e-6, report, "dir")
    assert report.ok, report.messages


def test_near_calm_direction_uses_component_implied_tolerance():
    # A 1e-10 m/s component difference at |U| = 0.1 m/s turns 40 degrees into
    # 40 + 5.7e-8 degrees: far below the component tolerance, so it must pass.
    speed = np.array([0.1, 10.0])
    ref = np.array([40.0, 40.0])
    cand = ref + np.degrees(np.array([1e-10, 1e-10]) / speed)
    report = Report("x")
    _angle_diff(ref, cand, speed, 1e-9, 1e-9, 1e-6, report, "dir")
    assert report.ok, report.messages
    # A genuine 0.01 degree disagreement at a well-defined wind still fails.
    bad = Report("y")
    _angle_diff(ref, ref + np.array([0.0, 0.01]), speed, 1e-9, 1e-9, 1e-6, bad, "dir")
    assert not bad.ok


def test_numeric_diff_requires_matching_nan_masks():
    report = Report("x")
    _numeric_diff(np.array([1.0, np.nan]), np.array([1.0, 2.0]), 1e-9, 1e-9, report, "v")
    assert not report.ok


def test_json_directory_comparison(tmp_path):
    ref, cand = tmp_path / "ref", tmp_path / "cand"
    ref.mkdir()
    cand.mkdir()
    (ref / "post.json").write_text(json.dumps({"receptors": {"R1": {"max": 1.0}}, "history": "a"}), encoding="utf-8")
    (cand / "post.json").write_text(json.dumps({"receptors": {"R1": {"max": 1.0 + 1e-12}}, "history": "b"}), encoding="utf-8")
    reports = compare_path(ref, cand, 1e-9, 1e-9)
    assert len(reports) == 1 and reports[0].ok


def test_geodesy_float32_coordinates_accept_one_ulp_only():
    ref = np.array([14.42599964], dtype=np.float32).astype(float)
    one_ulp = np.nextafter(np.float32(ref[0]), np.float32(20.0)).astype(float)
    two_ulp = np.nextafter(np.float32(one_ulp), np.float32(20.0)).astype(float)
    plain = Report("lon")
    _numeric_diff(np.array([one_ulp]), ref, 1e-9, 1e-9, plain, "lon")
    assert not plain.ok
    relaxed = Report("lon")
    _numeric_diff(np.array([one_ulp]), ref, 1e-9, 1e-9, relaxed, "lon", ulp32=True)
    assert relaxed.ok
    strict = Report("lon")
    _numeric_diff(np.array([two_ulp]), ref, 1e-9, 1e-9, strict, "lon", ulp32=True)
    assert not strict.ok

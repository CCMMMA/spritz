"""Exactness and caching of the SpritzMet IDW neighbour plan."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from sprtz.models import spritzmet, spritzwrf


def _brute_force(src: np.ndarray, dst: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    d2 = ((src[None, :, :] - dst[:, None, :]) ** 2).sum(axis=2)
    idx = np.argsort(d2, axis=1, kind="stable")[:, :k]
    return idx, np.take_along_axis(d2, idx, axis=1)


@pytest.mark.parametrize("k", [1, 4, 8])
def test_tiled_plan_matches_brute_force(monkeypatch: pytest.MonkeyPatch, k: int) -> None:
    rng = np.random.default_rng(42)
    # Curvilinear, jittered source grid wider than the destination grid,
    # plus destinations outside the source hull to exercise the fallback.
    gx, gy = np.meshgrid(np.linspace(-50_000, 50_000, 120), np.linspace(-40_000, 40_000, 90))
    src = np.column_stack([(gx + rng.normal(0, 150, gx.shape)).ravel(), (gy + 0.01 * gx).ravel()])
    dx, dy = np.meshgrid(np.arange(-6000, 6000, 100.0), np.arange(-4000, 4000, 100.0))
    dst = np.vstack([np.column_stack([dx.ravel(), dy.ravel()]), [[90_000.0, 0.0], [0.0, -70_000.0]]])
    monkeypatch.setattr(spritzmet, "IDW_BRUTE_FORCE_MAX_PAIRS", 0)
    nearest, weights, exact = spritzmet._idw_neighbour_plan_from_points(src, dst, k=k)
    ref_idx, ref_d2 = _brute_force(src, dst, k)
    assert np.array_equal(nearest, ref_idx)
    ref_w = 1.0 / np.maximum(ref_d2, 1e-20)
    ref_w /= ref_w.sum(axis=1, keepdims=True)
    np.testing.assert_allclose(weights, ref_w, rtol=1e-14, atol=0)
    assert np.all(exact == -1)


def test_plan_marks_coincident_nodes_exact() -> None:
    src = np.asarray([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    dst = np.asarray([[1.0, 0.0], [0.4, 0.4]])
    nearest, weights, exact = spritzmet._idw_neighbour_plan_from_points(src, dst, k=2)
    assert exact.tolist() == [1, -1]
    assert np.allclose(weights.sum(axis=1), 1.0)
    # (d2, index) ordering: nearest first, ties broken by lower index.
    assert nearest[1].tolist() == [0, 1]


def test_projected_plan_is_cached_across_frames(monkeypatch: pytest.MonkeyPatch) -> None:
    lat = np.asarray([[40.0, 40.0], [40.01, 40.01]], dtype=float)
    lon = np.asarray([[14.0, 14.01], [14.0, 14.01]], dtype=float)
    calls = 0
    original = spritzmet._idw_neighbour_plan_from_points

    def counted(*args, **kwargs):
        nonlocal calls
        calls += 1
        return original(*args, **kwargs)

    monkeypatch.setattr(spritzmet, "_idw_neighbour_plan_from_points", counted)
    spritzmet.clear_idw_plan_cache()
    results = []
    for hour in range(3):
        wrf = spritzwrf.WRFWindField(
            lat, lon, np.full((2, 2), 1.0 + hour), np.full((2, 2), 2.0), Path(f"wrf_{hour}.nc")
        )
        results.append(
            spritzmet.downscale_wrf_to_local_grid(wrf, center_lat=40.005, center_lon=14.005, nx=3, ny=3)
        )
    assert calls == 1
    assert [float(r.wind_4d[0].mean()) for r in results] == pytest.approx([1.0, 2.0, 3.0])
    # A different target grid builds a new plan.
    spritzmet.downscale_wrf_to_local_grid(wrf, center_lat=40.005, center_lon=14.005, nx=4, ny=3)
    assert calls == 2

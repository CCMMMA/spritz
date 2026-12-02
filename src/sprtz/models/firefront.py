from __future__ import annotations

from dataclasses import replace
from datetime import datetime
import logging
import math
from pathlib import Path
from typing import Any

import numpy as np

from sprtz.config import FireConfig

FUEL_ID_NAMES = {
    0: "Non-burnable",
    1: "Broadleaves",
    2: "Shrubs",
    3: "Grasslands",
    4: "Fire-prone conifers",
    5: "Agro-forestry",
    6: "Non-fire-prone forest",
}
NOMINAL_ROS = np.array([0.000, 0.025, 0.042, 0.058, 0.075, 0.017, 0.008], dtype=np.float64)
NOMINAL_FUEL_LOAD = np.array([0.0, 4.0, 5.0, 3.0, 6.0, 2.0, 1.5], dtype=np.float64)
P_NOM = np.array(
    [
        [0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00],
        [0.00, 0.30, 0.35, 0.25, 0.40, 0.20, 0.15],
        [0.00, 0.40, 0.55, 0.45, 0.60, 0.35, 0.25],
        [0.00, 0.35, 0.45, 0.50, 0.50, 0.30, 0.20],
        [0.00, 0.55, 0.65, 0.55, 0.75, 0.45, 0.35],
        [0.00, 0.25, 0.30, 0.25, 0.35, 0.20, 0.15],
        [0.00, 0.15, 0.20, 0.15, 0.25, 0.12, 0.10],
    ],
    dtype=np.float64,
)
# Neighbour k lies at bearing k * 45 degrees clockwise from north.  Row index
# increases northward (the CF ``y`` coordinate written by ``firefront_io`` is
# ``row * dy``), column index increases eastward.  int64 offsets keep index
# arithmetic exact on grids larger than 127 cells.
NEIGHBOR_DR = np.array([1, 1, 0, -1, -1, -1, 0, 1], dtype=np.int64)
NEIGHBOR_DC = np.array([0, 1, 1, 1, 0, -1, -1, -1], dtype=np.int64)
NEIGHBOR_BEARING = np.array(
    [0, np.pi / 4, np.pi / 2, 3 * np.pi / 4, np.pi, 5 * np.pi / 4, 3 * np.pi / 2, 7 * np.pi / 4],
    dtype=np.float64,
)
IS_DIAGONAL = np.array([False, True, False, True, False, True, False, True])
C_WIND_WANG = 0.1783
C_WIND_CLASSIC = 0.045
C_SLOPE = 3.533
C_MOISTURE = -0.014
HEAT_OF_COMBUSTION_KJ_KG = 18_000.0
# Cell size used when no grid spacing is supplied to ``FireFront``.
FIRE_DEFAULT_DX_M = 100.0
# ``fire.rng_mode = "parallel"``: counter-based uniform stream (SplitMix64
# finaliser constants and golden-ratio / Weyl increments), identical to the
# C++ OpenMP/CUDA kernels so that both implementations agree bit for bit.
SPLITMIX_M1 = np.uint64(0xBF58476D1CE4E5B9)
SPLITMIX_M2 = np.uint64(0x94D049BB133111EB)
COUNTER_STEP_INCREMENT = np.uint64(0x9E3779B97F4A7C15)
COUNTER_REAL_MULTIPLIER = np.uint64(0xD1B54A32D192ED03)
UNIT_DOUBLE_SCALE = 1.0 / 9007199254740992.0


FireFrontConfig = FireConfig


def f_wind_wang(bearing_ij_rad: float, wind_dir_rad: float, wind_speed_ms: float) -> float:
    return float(np.exp(C_WIND_WANG * wind_speed_ms * np.cos(bearing_ij_rad - wind_dir_rad)))


def f_wind_classic(bearing_ij_rad: float, wind_dir_rad: float, wind_speed_ms: float) -> float:
    return float(1.0 + C_WIND_CLASSIC * wind_speed_ms * max(0.0, math.cos(bearing_ij_rad - wind_dir_rad)))


def f_slope(slope_deg: float) -> float:
    return float(max(0.1, 1.0 + C_SLOPE * math.tan(math.radians(slope_deg)) ** 2))


def f_moisture(fmc_fraction: float) -> float:
    return float(np.exp(C_MOISTURE * fmc_fraction * 100.0))


def ros(
    fuel_j: int,
    wind_speed: float,
    wind_dir_rad: float,
    bearing_ij_rad: float,
    slope_deg: float,
    fmc_frac: float,
    ros_model: str = "wang",
) -> float:
    ros_n = float(NOMINAL_ROS[int(fuel_j)])
    if ros_n < 1e-9:
        return 0.0
    fw = (
        f_wind_wang(bearing_ij_rad, wind_dir_rad, wind_speed)
        if ros_model == "wang"
        else f_wind_classic(bearing_ij_rad, wind_dir_rad, wind_speed)
    )
    return max(1e-5, ros_n * fw * f_slope(slope_deg) * f_moisture(fmc_frac))


def transition_time(ros_ms: float, dx: float, is_diagonal: bool) -> float:
    return dx * (math.sqrt(2.0) if is_diagonal else 1.0) / max(ros_ms, 1e-5)


def transition_probability(
    fuel_i: int,
    fuel_j: int,
    bearing: float,
    wind_dir_rad: float,
    wind_speed: float,
    slope_deg: float,
    fmc_frac: float,
    ros_model: str = "wang",
) -> float:
    base = float(P_NOM[int(fuel_i), int(fuel_j)])
    if base <= 0.0:
        return 0.0
    fw = f_wind_wang(bearing, wind_dir_rad, wind_speed) if ros_model == "wang" else f_wind_classic(bearing, wind_dir_rad, wind_speed)
    return min(1.0, base * fw * f_slope(slope_deg) * f_moisture(fmc_frac))


def byram_intensity(fuel_id_grid: np.ndarray, ros_grid: np.ndarray, fmc_grid: np.ndarray) -> np.ndarray:
    fuel = np.clip(np.asarray(fuel_id_grid, dtype=np.int16), 0, len(NOMINAL_FUEL_LOAD) - 1)
    available = NOMINAL_FUEL_LOAD[fuel] * (1.0 - np.asarray(fmc_grid, dtype=float))
    return (available * HEAT_OF_COMBUSTION_KJ_KG * np.asarray(ros_grid, dtype=float)).astype(np.float32)


def _wind_factor(ros_model: str, bearing: np.ndarray, wind_dir: np.ndarray, wind_speed: np.ndarray) -> np.ndarray:
    """Vectorised ``f_wind_wang`` / ``f_wind_classic`` with the scalar functions' arithmetic.

    ``f_wind_wang`` evaluates ``np.exp``/``np.cos`` (same ufunc loops as the
    scalar calls); ``f_wind_classic`` uses ``math.cos``, reproduced per element.
    """
    if ros_model == "wang":
        return np.exp(C_WIND_WANG * wind_speed * np.cos(bearing - wind_dir))
    cosines = np.array([math.cos(v) for v in (bearing - wind_dir).tolist()], dtype=np.float64)
    return 1.0 + C_WIND_CLASSIC * wind_speed * np.maximum(0.0, cosines)


def _mix64(z: np.ndarray) -> np.ndarray:
    """SplitMix64 finaliser on uint64 arrays (wrapping arithmetic)."""
    z = (z ^ (z >> np.uint64(30))) * SPLITMIX_M1
    z = (z ^ (z >> np.uint64(27))) * SPLITMIX_M2
    return z ^ (z >> np.uint64(31))


def counter_uniform(seed: int, step: int, real: np.ndarray, cell: np.ndarray, k: np.ndarray) -> np.ndarray:
    """Counter-based uniform draws in [0, 1) of ``fire.rng_mode = "parallel"``.

    Each draw depends only on (seed, step, realization, source cell,
    neighbour), so it is independent of evaluation order, thread count and
    device.  Matches ``counter_uniform`` in ``src/sprtzpp/src/spritzfire.cpp``.
    """
    with np.errstate(over="ignore"):
        base = np.uint64(np.uint64(seed & 0xFFFFFFFFFFFFFFFF) + COUNTER_STEP_INCREMENT * np.uint64(step + 1))
        h = _mix64(np.asarray(base, dtype=np.uint64))
        h = _mix64(h ^ (np.asarray(real, dtype=np.uint64) * COUNTER_REAL_MULTIPLIER))
        h = _mix64(h ^ (np.asarray(cell, dtype=np.uint64) * np.uint64(8) + np.asarray(k, dtype=np.uint64)))
    return (h >> np.uint64(11)).astype(np.float64) * UNIT_DOUBLE_SCALE


class FireFront:
    """PROPAGATOR-inspired stochastic cellular-automaton wildfire spread model."""

    def __init__(self, dem: np.ndarray, fuel: np.ndarray, config: FireFrontConfig | None = None, dx: float | None = None):
        self.dem = np.asarray(dem, dtype=np.float32)
        self.fuel = np.asarray(fuel, dtype=np.int8)
        self.cfg = config or FireFrontConfig()
        self._dx = float(dx) if dx is not None else FIRE_DEFAULT_DX_M
        if self._dx <= 0.0:
            raise ValueError("fire cell size dx must be positive")
        self.ny, self.nx = self.dem.shape
        if self.fuel.shape != (self.ny, self.nx):
            raise ValueError("dem and fuel must have same shape")
        self._rng = np.random.default_rng(self.cfg.seed)
        self._slope = self._precompute_slopes()
        self._slope_factor = self._slope_factor_table()
        self._fuel_index = np.clip(self.fuel.astype(np.int64), 0, len(NOMINAL_ROS) - 1)
        self._scheduled: list[tuple[float, int, int]] = []
        self._step_index = 0
        self._log = logging.getLogger(__name__)
        self._spotting = None
        # MPI realization splitting with ``fire.rng_mode = "parallel"``: the
        # first global realization index of this front and an optional
        # collective that max-reduces over ranks the ROS grid of each step
        # whose intensity is read (see ``set_realization_offset``,
        # ``ros_reduction_count`` and ``sprtz.models.firefront_mpi``).
        self.realization_offset = 0
        self.ros_reducer: Any = None
        self._gpu_backend = "numpy"
        self._reset_state()
        if self.cfg.gpu.backend in {"auto", "cupy", "numba_cuda"}:
            from sprtz.parallel import get_gpu_context

            gpu = get_gpu_context(
                "cupy" if self.cfg.gpu.backend == "cupy" else "auto",
                device_id=self.cfg.gpu.device_id,
            )
            self._gpu_backend = gpu.backend
        if self.cfg.spotting and self.cfg.spotting_config.model == "randomfront":
            from sprtz.models.firefront_spotting import RandomFrontSpotting

            self._spotting = RandomFrontSpotting(self.cfg.spotting_config, self.cfg_dx, self.fuel)
        # Parallel RNG mode: spotting draws come from one SeedSequence child
        # stream per realization (spawn key = realization index).
        self._spot_rngs = (
            [np.random.default_rng(np.random.SeedSequence(int(self.cfg.seed), spawn_key=(r,))) for r in range(self.cfg.realizations)]
            if self.rng_mode == "parallel"
            else None
        )

    def set_realization_offset(self, offset: int) -> None:
        """Treat local realization ``r`` as global realization ``offset + r``.

        Counter-based CA draws and the per-realization spotting streams of
        ``fire.rng_mode = "parallel"`` are keyed by the global index, so a
        front holding realizations ``[offset, offset + n)`` reproduces those
        realizations of a serial run bit for bit.
        """
        self.realization_offset = int(offset)
        if self._spot_rngs is not None:
            self._spot_rngs = [
                np.random.default_rng(np.random.SeedSequence(int(self.cfg.seed), spawn_key=(self.realization_offset + r,)))
                for r in range(self.cfg.realizations)
            ]

    @property
    def cfg_dx(self) -> float:
        return self._dx

    @property
    def rng_mode(self) -> str:
        return str(getattr(self.cfg, "rng_mode", "numpy"))

    def _reset_state(self) -> None:
        self.burning = np.zeros((self.cfg.realizations, self.ny, self.nx), dtype=bool)
        self.arrived = np.full((self.cfg.realizations, self.ny, self.nx), np.inf, dtype=np.float32)
        self._pending_arrival = np.full((self.cfg.realizations, self.ny, self.nx), np.inf, dtype=np.float32)
        self.snapshots: list[dict[str, Any]] = []
        # Byram intensity of the last step, evaluated lazily from the inputs of
        # the last commit (see ``_current_intensity``).
        self._intensity_inputs: tuple[np.ndarray, np.ndarray] | None = None
        self._intensity_cache: np.ndarray | None = np.zeros((self.ny, self.nx), dtype=np.float32)
        # Cached bounding box (r0, r1, c0, c1, inclusive) of cells burning in
        # any realization; None means "recompute from self.burning".
        self._bbox: tuple[int, int, int, int] | None = None
        self._bbox_valid = False

    def _precompute_slopes(self) -> np.ndarray:
        padded = np.pad(self.dem, 1, mode="edge")
        slope = np.zeros((self.ny, self.nx, 8), dtype=np.float32)
        for k, (dr, dc) in enumerate(zip(NEIGHBOR_DR, NEIGHBOR_DC)):
            neigh = padded[1 + dr : 1 + dr + self.ny, 1 + dc : 1 + dc + self.nx]
            dist = self.cfg_dx * (math.sqrt(2.0) if IS_DIAGONAL[k] else 1.0)
            slope[:, :, k] = np.degrees(np.arctan2(neigh - self.dem, dist)).astype(np.float32)
        return slope

    def _slope_factor_table(self) -> np.ndarray:
        """``f_slope`` for every (cell, neighbour), evaluated with the scalar
        ``math`` path once per distinct slope value so vectorised steps use
        exactly the same doubles as the reference loop."""
        flat = self._slope.reshape(-1).astype(np.float64)
        unique, inverse = np.unique(flat, return_inverse=True)
        values = np.array([f_slope(float(v)) for v in unique], dtype=np.float64)
        return values[inverse].reshape(self._slope.shape)

    def schedule_ignitions(self, points: list[tuple[int, int, float]]) -> None:
        """Ignite cells at their own times (seconds from the run start).

        Points are applied before the CA step at the first step time
        ``t >= time``; the arrival time records the scheduled time itself.
        """
        self._scheduled = sorted(((float(t), int(r), int(c)) for r, c, t in points), key=lambda item: item[0])

    def _apply_scheduled(self, t: float, t_start: float) -> None:
        while self._scheduled and t_start + self._scheduled[0][0] <= t + 1e-9:
            t_ign, r, c = self._scheduled.pop(0)
            if 0 <= r < self.ny and 0 <= c < self.nx and self.fuel[r, c] != 0:
                fresh = ~self.burning[:, r, c]
                self.burning[:, r, c] = True
                self.arrived[fresh, r, c] = np.float32(t_start + t_ign)
                self._grow_bbox(np.array([r]), np.array([c]))

    def set_ignitions(self, ignitions: Any, t0: float = 0.0) -> None:
        if isinstance(ignitions, np.ndarray) and ignitions.dtype == bool:
            rr, cc = np.where(ignitions)
        else:
            rr, cc = zip(*[(int(r), int(c)) for r, c in ignitions]) if ignitions else ([], [])
        for r, c in zip(rr, cc):
            if 0 <= r < self.ny and 0 <= c < self.nx and self.fuel[r, c] != 0:
                self.burning[:, r, c] = True
                self.arrived[:, r, c] = t0
        self._bbox_valid = False

    def run(self, wind_speed: np.ndarray, wind_dir: np.ndarray, moisture: np.ndarray | None = None, t_start: float = 0.0) -> dict[str, Any]:
        ws = self._as_time_array(wind_speed)
        wd = self._as_time_array(wind_dir)
        mst = self._as_time_array(moisture if moisture is not None else np.full((self.ny, self.nx), self.cfg.moisture_default))
        if not self.burning.any() and not self._scheduled:
            self.set_ignitions([(self.ny // 2, self.nx // 2)], t_start)
        dt_step = min(60.0, max(1.0, self.cfg.t_max_seconds / 200.0))
        next_out = t_start
        t = float(t_start)
        self._step_index = 0
        self._bbox_valid = False  # callers may have edited ``burning`` directly
        while t <= t_start + self.cfg.t_max_seconds + 1e-9:
            idx = min(int((t - t_start) / max(self.cfg.output_interval_seconds, 1.0)), ws.shape[0] - 1)
            self._apply_scheduled(t, float(t_start))
            if self.rng_mode == "parallel":
                self._ca_step_parallel(ws[idx], wd[idx], mst[min(idx, mst.shape[0] - 1)], t, dt_step, self._step_index)
            else:
                self._ca_step(ws[idx], wd[idx], mst[min(idx, mst.shape[0] - 1)], t, dt_step)
            if self._spotting is not None:
                n = self._spotting.step(
                    self.burning, self.arrived, self._current_intensity, ws[idx], wd[idx], t, self._spot_rngs or self._rng
                )
                if n:
                    self._log.debug("t=%.0f: RandomFront spotted %d new ignitions", t, n)
                    self._bbox_valid = False  # brands may land outside the box
            if t >= next_out - 1e-9:
                self._record_snapshot(t)
                next_out += self.cfg.output_interval_seconds
            t += dt_step
            self._step_index += 1
        return self._result()

    def step_count(self, t_start: float = 0.0) -> int:
        """Number of CA steps of ``run`` (the same time loop, without the physics)."""
        dt_step = min(60.0, max(1.0, self.cfg.t_max_seconds / 200.0))
        t, n = float(t_start), 0
        while t <= t_start + self.cfg.t_max_seconds + 1e-9:
            t += dt_step
            n += 1
        return n

    def ros_reduction_count(self, t_start: float = 0.0) -> int:
        """Number of ``ros_reducer`` calls of ``run``.

        The time loop of ``run`` is replayed: a step's intensity (hence its
        ROS reduction) is read by spotting and by snapshots, and the result
        reads it once more, which reduces only when the last step was unread.
        """
        dt_step = min(60.0, max(1.0, self.cfg.t_max_seconds / 200.0))
        spotting = self._spotting is not None
        t, next_out, n, last_read = float(t_start), float(t_start), 0, True
        while t <= t_start + self.cfg.t_max_seconds + 1e-9:
            read = spotting
            if t >= next_out - 1e-9:
                read = True
                next_out += self.cfg.output_interval_seconds
            n += int(read)
            last_read = read
            t += dt_step
        return n + (0 if last_read else 1)

    def _as_time_array(self, value: np.ndarray) -> np.ndarray:
        arr = np.asarray(value, dtype=np.float32)
        if arr.ndim == 2:
            arr = arr[np.newaxis, :, :]
        if arr.shape[-2:] != (self.ny, self.nx):
            raise ValueError("meteorology arrays must match fire grid")
        return arr

    def _ca_step(self, wind_speed: np.ndarray, wind_dir: np.ndarray, moisture: np.ndarray, t: float, dt: float) -> None:
        """Vectorised CA step that reproduces ``_ca_step_reference`` exactly.

        Step 1 enumerates every (realization, burning source, neighbour)
        candidate in the reference loop order (realization-major, row-major
        sources, neighbours 0..7).  Step 2 keeps the candidates that the
        reference loop would test with a random draw.  Step 3 draws all
        uniforms in one call: ``Generator.random(n)`` yields the same doubles
        as ``n`` sequential ``random()`` calls.  Step 4 applies the accepted
        transitions with commutative max/min reductions.  The only
        order-dependent case is a transition that commits within this very
        step (transition time <= dt) to a cell targeted again by a later
        candidate, which the reference loop would skip without a draw; when
        it occurs the generator state is restored and the reference loop runs.
        """
        limit = np.float32(t + dt)
        window = self._active_window(0)
        if window is None:
            self._commit(np.zeros((self.ny, self.nx), dtype=np.float32), moisture, limit)
            return
        # Only "front" sources (burning cells with at least one open neighbour:
        # unburnt, not committing this step, burnable) can draw. Interior
        # cells yield no candidate in the reference loop, so dropping them
        # keeps the candidate order and the random stream unchanged.
        r0, r1, c0, c1 = self._active_window(1)
        burning_w = self.burning[:, r0:r1, c0:c1]
        open_w = ~burning_w & ~(self._pending_arrival[:, r0:r1, c0:c1] <= limit) & (self._fuel_index[r0:r1, c0:c1] != 0)[None]
        h, w = r1 - r0, c1 - c0
        open_pad = np.zeros((open_w.shape[0], h + 2, w + 2), dtype=bool)  # out-of-grid neighbours are closed
        open_pad[:, 1:-1, 1:-1] = open_w
        has_open = np.zeros_like(burning_w)
        for dr, dc in zip(NEIGHBOR_DR.tolist(), NEIGHBOR_DC.tolist()):
            has_open |= open_pad[:, 1 + dr : 1 + dr + h, 1 + dc : 1 + dc + w]
        # nonzero keeps the realization-major, row-major order of the full scan.
        real_idx, rows, cols = np.nonzero(burning_w & has_open)
        rows = rows + r0
        cols = cols + c0
        if real_idx.size == 0:
            self._commit(np.zeros((self.ny, self.nx), dtype=np.float32), moisture, limit)
            return
        # Step 1: candidates in reference order, shape (n_src, 8) flattened.
        nr = rows[:, None] + NEIGHBOR_DR[None, :]
        nc = cols[:, None] + NEIGHBOR_DC[None, :]
        kk = np.broadcast_to(np.arange(8), nr.shape)
        rr = np.broadcast_to(real_idx[:, None], nr.shape)
        sr = np.broadcast_to(rows[:, None], nr.shape)
        sc = np.broadcast_to(cols[:, None], nr.shape)
        inside = (nr >= 0) & (nr < self.ny) & (nc >= 0) & (nc < self.nx)
        nr, nc, kk, rr, sr, sc = (a[inside] for a in (nr, nc, kk, rr, sr, sc))
        # Step 2: tests performed before the draw in the reference loop.
        valid = ~self.burning[rr, nr, nc]
        valid &= ~(self._pending_arrival[rr, nr, nc] <= limit)
        fuel_j = self._fuel_index[nr, nc]
        valid &= fuel_j != 0
        nr, nc, kk, rr, sr, sc, fuel_j = (a[valid] for a in (nr, nc, kk, rr, sr, sc, fuel_j))
        n = nr.size
        if n == 0:
            self._commit(np.zeros((self.ny, self.nx), dtype=np.float32), moisture, limit)
            return
        fuel_i = self._fuel_index[sr, sc]
        ws = wind_speed[nr, nc].astype(np.float64)
        wd = wind_dir[nr, nc].astype(np.float64)
        fmc = moisture[nr, nc].astype(np.float64)
        bearing = NEIGHBOR_BEARING[kk]
        fw = _wind_factor(self.cfg.ros_model, bearing, wd, ws)
        fs = self._slope_factor[sr, sc, kk]
        fm = np.exp(C_MOISTURE * fmc * 100.0)
        base = P_NOM[fuel_i, fuel_j]
        p = np.where(base <= 0.0, 0.0, np.minimum(1.0, base * fw * fs * fm))
        # Step 3: one bulk draw (state saved for the rare exact fallback).
        state = self._rng.bit_generator.state
        u = self._rng.random(n)
        accepted = ~(u >= p)
        if not accepted.any():
            self._commit(np.zeros((self.ny, self.nx), dtype=np.float32), moisture, limit)
            return
        a_idx = np.flatnonzero(accepted)
        rj = np.maximum(1e-5, NOMINAL_ROS[fuel_j[a_idx]] * fw[a_idx] * fs[a_idx] * fm[a_idx])
        dist = np.where(IS_DIAGONAL[kk[a_idx]], self.cfg_dx * math.sqrt(2.0), self.cfg_dx)
        cand = (t + dist / np.maximum(rj, 1e-5)).astype(np.float32)
        # Step 4a: order dependence check (see docstring).
        fast = cand <= limit
        if fast.any():
            key = rr * (self.ny * self.nx) + nr * self.nx + nc
            fast_keys = key[a_idx[fast]]
            first_fast = {}
            for pos, kval in zip(a_idx[fast].tolist(), fast_keys.tolist()):
                first_fast.setdefault(kval, pos)
            last_pos = {}
            for pos, kval in enumerate(key.tolist()):
                if kval in first_fast:
                    last_pos[kval] = pos
            if any(last_pos[kval] > pos for kval, pos in first_fast.items()):
                self._rng.bit_generator.state = state
                self._ca_step_reference(wind_speed, wind_dir, moisture, t, dt)
                return
        # Step 4b: commutative reductions of the accepted transitions.
        ros_grid = np.zeros((self.ny, self.nx), dtype=np.float32)
        np.maximum.at(ros_grid, (nr[a_idx], nc[a_idx]), rj.astype(np.float32))
        np.minimum.at(self._pending_arrival, (rr[a_idx], nr[a_idx], nc[a_idx]), cand)
        self._commit(ros_grid, moisture, limit)

    def _refresh_bbox(self) -> None:
        rows = np.flatnonzero(self.burning.any(axis=(0, 2)))
        if rows.size == 0:
            self._bbox = None
        else:
            cols = np.flatnonzero(self.burning.any(axis=(0, 1)))
            self._bbox = (int(rows[0]), int(rows[-1]), int(cols[0]), int(cols[-1]))
        self._bbox_valid = True

    def _grow_bbox(self, rows: np.ndarray, cols: np.ndarray) -> None:
        """Extend the cached box with newly burning cells (absolute indices)."""
        if not self._bbox_valid or rows.size == 0:
            return
        lo_r, hi_r, lo_c, hi_c = int(rows.min()), int(rows.max()), int(cols.min()), int(cols.max())
        if self._bbox is not None:
            r0, r1, c0, c1 = self._bbox
            lo_r, hi_r, lo_c, hi_c = min(lo_r, r0), max(hi_r, r1), min(lo_c, c0), max(hi_c, c1)
        self._bbox = (lo_r, hi_r, lo_c, hi_c)

    def _active_window(self, pad: int) -> tuple[int, int, int, int] | None:
        """Bounding box (r0, r1, c0, c1) of burning cells in any realization, padded.

        The box is cached: it only grows during a run (commits and scheduled
        ignitions extend it) and is recomputed from ``burning`` at the start of
        ``run`` and after spotting, which writes ``burning`` directly.
        """
        if not self._bbox_valid:
            self._refresh_bbox()
        if self._bbox is None:
            return None
        r0, r1, c0, c1 = self._bbox
        return (max(r0 - pad, 0), min(r1 + pad + 1, self.ny), max(c0 - pad, 0), min(c1 + pad + 1, self.nx))

    def _commit(self, ros_grid: np.ndarray, moisture: np.ndarray, limit: np.float32) -> None:
        # Pending arrivals are only ever set next to burning cells, so the
        # burning box padded by one cell holds every cell that can commit;
        # elementwise updates on that view equal the full-array update.
        window = self._active_window(1)
        if window is not None:
            r0, r1, c0, c1 = window
            burning = self.burning[:, r0:r1, c0:c1]
            pending = self._pending_arrival[:, r0:r1, c0:c1]
            arrived = self.arrived[:, r0:r1, c0:c1]
            commit = (pending <= limit) & ~burning
            burning |= commit
            np.minimum(arrived, pending, out=arrived, where=commit)
            hit = commit.any(axis=0)
            if hit.any():
                rows = np.flatnonzero(hit.any(axis=1)) + r0
                cols = np.flatnonzero(hit.any(axis=0)) + c0
                self._grow_bbox(rows[[0, -1]], cols[[0, -1]])
        # Defer the full-grid intensity: it is only read by snapshots, the
        # final result and spotting, not by every CA step.  ``ros_grid`` is
        # a fresh array per step and ``moisture`` a read-only meteorology
        # slice, so evaluating later gives the identical float32 field.
        self._intensity_inputs = (ros_grid, moisture)
        self._intensity_cache = None

    @property
    def _current_intensity(self) -> np.ndarray:
        """Byram fireline intensity (kW m-1) of the last CA step."""
        if self._intensity_cache is None:
            ros_grid, moisture = self._intensity_inputs  # type: ignore[misc]
            if self.ros_reducer is not None:
                # MPI realization split: the step ROS is the maximum over every
                # realization of every rank (max is order-free, hence exact).
                # Only the intensity reads it, so the collective runs once per
                # read step; every rank reads at the same steps, and
                # ``ros_reduction_count`` replays them for idle ranks.
                ros_grid = self.ros_reducer(ros_grid)
            self._intensity_cache = byram_intensity(self.fuel, ros_grid, moisture)
        return self._intensity_cache

    def _ca_step_parallel(
        self, wind_speed: np.ndarray, wind_dir: np.ndarray, moisture: np.ndarray, t: float, dt: float, step: int
    ) -> None:
        """Order-independent gather step of ``fire.rng_mode = "parallel"``.

        Every unburnt target cell gathers its burning neighbours from the
        pre-step state; each (realization, source, neighbour) pair draws its
        own counter-based uniform, so the result does not depend on loop
        order and matches the C++ OpenMP/CUDA kernels bit for bit.  Only the
        burning bounding box padded by one cell can receive fire, so the
        gather is restricted to that window.
        """
        limit = np.float32(t + dt)
        window = self._active_window(1)
        ros_grid = np.zeros((self.ny, self.nx), dtype=np.float32)
        if window is None:
            self._commit(ros_grid, moisture, limit)
            return
        r0, r1, c0, c1 = window
        h, w = r1 - r0, c1 - c0
        burning = self.burning[:, r0:r1, c0:c1]
        pend = self._pending_arrival[:, r0:r1, c0:c1]
        fuel_w = self._fuel_index[r0:r1, c0:c1]
        target_open = ~burning & ~(pend <= limit) & (fuel_w != 0)[None, :, :]
        ros_real = np.zeros(burning.shape, dtype=np.float32)
        new_pend = pend.copy()
        for k in range(8):
            # Target (r, c) receives from source (r - DR, c - DC) along bearing k.
            dr, dc = int(NEIGHBOR_DR[k]), int(NEIGHBOR_DC[k])
            src_burning = np.zeros_like(burning)
            src_burning[:, max(dr, 0) : h + min(dr, 0), max(dc, 0) : w + min(dc, 0)] = burning[
                :, max(-dr, 0) : h + min(-dr, 0), max(-dc, 0) : w + min(-dc, 0)
            ]
            real, tr, tc = np.nonzero(target_open & src_burning)
            if real.size == 0:
                continue
            gr, gc = tr + r0, tc + c0
            sr, sc = gr - dr, gc - dc
            fj = self._fuel_index[gr, gc]
            fi = self._fuel_index[sr, sc]
            ws = wind_speed[gr, gc].astype(np.float64)
            wd = wind_dir[gr, gc].astype(np.float64)
            fmc = moisture[gr, gc].astype(np.float64)
            fw = _wind_factor(self.cfg.ros_model, np.full(ws.shape, float(NEIGHBOR_BEARING[k])), wd, ws)
            fs = self._slope_factor[sr, sc, k]
            fm = np.exp(C_MOISTURE * fmc * 100.0)
            base = P_NOM[fi, fj]
            p = np.where(base <= 0.0, 0.0, np.minimum(1.0, base * fw * fs * fm))
            u = counter_uniform(int(self.cfg.seed), step, real + self.realization_offset, sr * self.nx + sc, np.full(real.shape, k))
            ok = ~(u >= p)
            if not ok.any():
                continue
            real, tr, tc = real[ok], tr[ok], tc[ok]
            rj = np.maximum(1e-5, NOMINAL_ROS[fj[ok]] * fw[ok] * fs[ok] * fm[ok])
            dist = self.cfg_dx * math.sqrt(2.0) if IS_DIAGONAL[k] else self.cfg_dx
            cand = (t + dist / np.maximum(rj, 1e-5)).astype(np.float32)
            # Each (realization, target) appears at most once per neighbour k.
            np.maximum.at(ros_real, (real, tr, tc), rj.astype(np.float32))
            np.minimum.at(new_pend, (real, tr, tc), cand)
        self._pending_arrival[:, r0:r1, c0:c1] = new_pend
        ros_grid[r0:r1, c0:c1] = ros_real.max(axis=0)
        self._commit(ros_grid, moisture, limit)

    def _ca_step_reference(self, wind_speed: np.ndarray, wind_dir: np.ndarray, moisture: np.ndarray, t: float, dt: float) -> None:
        """Scalar reference CA step (exact draw order of the NumPy stream)."""
        ros_grid = np.zeros((self.ny, self.nx), dtype=np.float32)
        for real in range(self.cfg.realizations):
            rows, cols = np.where(self.burning[real])
            for r, c in zip(rows, cols):
                fuel_i = int(self.fuel[r, c])
                for k in range(8):
                    nr = int(r + NEIGHBOR_DR[k])
                    nc = int(c + NEIGHBOR_DC[k])
                    if nr < 0 or nr >= self.ny or nc < 0 or nc >= self.nx or self.burning[real, nr, nc]:
                        continue
                    if self._pending_arrival[real, nr, nc] <= t + dt:
                        continue
                    fuel_j = int(self.fuel[nr, nc])
                    if fuel_j == 0:
                        continue
                    p = transition_probability(
                        fuel_i,
                        fuel_j,
                        float(NEIGHBOR_BEARING[k]),
                        float(wind_dir[nr, nc]),
                        float(wind_speed[nr, nc]),
                        float(self._slope[r, c, k]),
                        float(moisture[nr, nc]),
                        self.cfg.ros_model,
                    )
                    if self._rng.random() >= p:
                        continue
                    rj = ros(fuel_j, float(wind_speed[nr, nc]), float(wind_dir[nr, nc]), float(NEIGHBOR_BEARING[k]), float(self._slope[r, c, k]), float(moisture[nr, nc]), self.cfg.ros_model)
                    ros_grid[nr, nc] = max(ros_grid[nr, nc], rj)
                    self._pending_arrival[real, nr, nc] = min(
                        self._pending_arrival[real, nr, nc],
                        t + transition_time(rj, self.cfg_dx, bool(IS_DIAGONAL[k])),
                    )
        self._commit(ros_grid, moisture, np.float32(t + dt))

    def _record_snapshot(self, t: float) -> None:
        self.snapshots.append({"t": float(t), "fire_probability": self.fire_probability(), "intensity": self._current_intensity.copy()})

    def fire_probability(self) -> np.ndarray:
        # Zero outside the burning box; inside it the per-cell mean is the same
        # integer count / realizations as ``burning.mean(axis=0)``.
        out = np.zeros((self.ny, self.nx), dtype=np.float32)
        window = self._active_window(0)
        if window is not None:
            r0, r1, c0, c1 = window
            out[r0:r1, c0:c1] = self.burning[:, r0:r1, c0:c1].mean(axis=0).astype(np.float32)
        return out

    def mean_arrival_time(self) -> np.ndarray:
        arr = self.arrived.copy()
        arr[~np.isfinite(arr)] = np.nan
        valid = np.isfinite(arr)
        count = valid.sum(axis=0)
        total = np.nansum(arr, axis=0)
        out = np.divide(total, count, out=np.full((self.ny, self.nx), np.nan, dtype=np.float32), where=count > 0)
        return out.astype(np.float32)

    def _result(self) -> dict[str, Any]:
        return {
            "component": "firefront",
            "fire_probability": self.fire_probability(),
            "arrival_time": self.mean_arrival_time(),
            "intensity": self._current_intensity.copy(),
            "snapshots": self.snapshots,
        }

    def to_netcdf(self, path: str | Path, grid_info: dict[str, Any] | None = None) -> None:
        from sprtz.models.firefront_io import write_netcdf

        write_netcdf(path, self._result(), grid_info or {}, self.cfg, "simulation start")

    def to_geojson_perimeters(self, threshold: float = 0.5) -> dict[str, Any]:
        from sprtz.models.firefront_io import geojson_perimeters

        return geojson_perimeters(self.snapshots, threshold=threshold)

    def to_csv(self, path: str | Path) -> None:
        from sprtz.models.firefront_io import write_csv

        write_csv(path, self._result())


def _grid_transformer(config: Any, *, inverse: bool) -> Any | None:
    """Local azimuthal-equidistant <-> WGS84 transformer from ``metadata.center_lat/lon``."""
    metadata = config.raw.get("metadata", {}) if isinstance(getattr(config, "raw", None), dict) else {}
    if not isinstance(metadata, dict) or "center_lat" not in metadata or "center_lon" not in metadata:
        return None
    try:
        from pyproj import CRS, Transformer
    except Exception:
        return None
    local = CRS.from_proj4(
        f"+proj=aeqd +lat_0={float(metadata['center_lat']):.12f} +lon_0={float(metadata['center_lon']):.12f} "
        "+x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
    )
    if inverse:
        return Transformer.from_crs(local, CRS.from_epsg(4326), always_xy=True)
    return Transformer.from_crs(CRS.from_epsg(4326), local, always_xy=True)


def ignition_schedule(config: Any) -> tuple[list[tuple[int, int, float]], datetime | None]:
    """Resolve ``fire.ignitions`` to ``(row, col, seconds_from_start)`` cells.

    Step 1: points with ``row``/``col`` are used as grid indices (row 0 is the
    southern edge, ``y = y0 + row * dy``).  Step 2: points with ``lat``/``lon``
    (for example FIRMS detections) are projected with the local
    azimuthal-equidistant grid of ``metadata.center_lat/center_lon`` and
    snapped to the nearest cell.  Step 3: ISO-8601 ``time`` values are taken
    relative to the earliest ignition time, which becomes the run start;
    points without a time ignite at the start.  Points outside the grid are
    skipped with a warning.
    """
    from sprtz.io.netcdf_cf import parse_utc_datetime

    fire = config.fire
    if fire is None or not fire.ignitions:
        return [], None
    log = logging.getLogger(__name__)
    forward = None
    times = [parse_utc_datetime(p.time) if p.time else None for p in fire.ignitions]
    known = [t for t in times if t is not None]
    origin = min(known) if known else None
    cells: list[tuple[int, int, float]] = []
    for point, when in zip(fire.ignitions, times):
        if point.row is not None and point.col is not None:
            row, col = int(point.row), int(point.col)
        elif point.lat is not None and point.lon is not None:
            if forward is None:
                forward = _grid_transformer(config, inverse=False)
                if forward is None:
                    raise ValueError(
                        "fire.ignitions with lat/lon need metadata.center_lat/center_lon and pyproj to locate grid cells"
                    )
            x, y = forward.transform(float(point.lon), float(point.lat))
            col = int(round((float(x) - config.grid.x0) / config.grid.dx))
            row = int(round((float(y) - config.grid.y0) / config.grid.dy))
        else:
            log.warning("SpritzFire: ignition without row/col or lat/lon ignored")
            continue
        if not (0 <= row < config.grid.ny and 0 <= col < config.grid.nx):
            log.warning("SpritzFire: ignition at row=%d col=%d is outside the %dx%d grid; skipped", row, col, config.grid.nx, config.grid.ny)
            continue
        offset = (when - origin).total_seconds() if (when is not None and origin is not None) else 0.0
        cells.append((row, col, float(offset)))
    return cells, origin


def fire_time_origin(config: Any) -> str | None:
    """ISO-8601 UTC run start (earliest configured ignition time), if known."""
    _, origin = ignition_schedule(config)
    return None if origin is None else origin.isoformat(timespec="seconds").replace("+00:00", "Z")


def fire_grid_info(config: Any) -> dict[str, Any]:
    """Grid spacing and, when georeferenced, cell-centre latitude/longitude."""
    info: dict[str, Any] = {"dx": config.grid.dx, "dy": config.grid.dy, "x0": config.grid.x0, "y0": config.grid.y0}
    inverse = _grid_transformer(config, inverse=True)
    if inverse is not None:
        gx, gy = np.meshgrid(
            config.grid.x0 + np.arange(config.grid.nx, dtype=np.float64) * config.grid.dx,
            config.grid.y0 + np.arange(config.grid.ny, dtype=np.float64) * config.grid.dy,
        )
        lon, lat = inverse.transform(gx, gy)
        info["lat"] = np.asarray(lat, dtype=np.float32)
        info["lon"] = np.asarray(lon, dtype=np.float32)
    return info


def demo_firefront_from_config(config: Any, *, realizations: int | None = None) -> FireFront:
    """Flat-terrain, uniform-grassland SpritzFire domain of ``config.grid``.

    The configured ``fire.ignitions`` are scheduled (see ``ignition_schedule``);
    without ignitions the grid centre ignites at the start.  The CA uses square
    cells of size ``grid.dx``.
    """
    fire_cfg = config.fire or FireFrontConfig()
    if realizations is not None:
        fire_cfg = replace(fire_cfg, realizations=realizations)
    if abs(float(config.grid.dy) - float(config.grid.dx)) > 1e-9:
        logging.getLogger(__name__).warning(
            "SpritzFire assumes square cells; using dx=%g m for dy=%g m", config.grid.dx, config.grid.dy
        )
    dem = np.zeros((config.grid.ny, config.grid.nx), dtype=np.float32)
    fuel = np.full((config.grid.ny, config.grid.nx), 3, dtype=np.int8)
    front = FireFront(dem, fuel, fire_cfg, dx=float(config.grid.dx))
    cells, _ = ignition_schedule(replace(config, fire=fire_cfg))
    if cells:
        front.schedule_ignitions(cells)
    return front

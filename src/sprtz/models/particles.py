from __future__ import annotations

import logging
from dataclasses import asdict
from pathlib import Path
from typing import Any, Callable

import numpy as np

from sprtz.config import SuiteConfig
from sprtz.core.grid import Grid
from sprtz.core.physics import exponential_loss_factor, random_walk_std_from_k, stack_tip_downwash
from sprtz.exceptions import DataFormatError
from sprtz.io.calpuff import write_calpuff_concentration_dat
from sprtz.io.legacy_outputs import infer_format, write_legacy_table
from sprtz.io.netcdf_cf import DenseConcentrationWriter, write_cf_concentration
from sprtz.models.spritz import (
    _firefighters_emission_factor,
    _grid_receptors,
    _source_active,
    concentration_output_mode,
    field_z_levels,
    model_receptors,
    output_times,
    concentration_field_z_reference,
    precipitation_washout_rate,
    read_meteorology,
    sample_datetime,
    terrain_fields_for_grid,
    _terrain_row_fields_for_receptor,
    _source_ground_altitude_m,
    _source_release_height_agl_m,
    WindSampler,
    write_csv,
)
from sprtz.parallel import get_gpu_context, get_mpi_context

LOGGER = logging.getLogger(__name__)

# ``run.particle_rng_mode = "parallel"``: particles are cut into fixed blocks
# of this many particles (``run.particle_rng_block_size``) and block b draws
# from ``default_rng(SeedSequence(seed_i, spawn_key=(b,)))``.  The block size
# does not depend on threads or ranks, so sprtzpp can draw and advect blocks
# on OpenMP threads with results identical to this reference.
DEFAULT_PARTICLE_RNG_BLOCK = 4096
PARTICLE_RNG_MODES = ("numpy", "parallel")


def particle_block_streams(seed: int, count: int, block: int) -> list[tuple[int, int, np.random.Generator]]:
    """Return ``(start, stop, generator)`` for each fixed particle block of the parallel RNG mode."""
    if block <= 0:
        raise DataFormatError("run.particle_rng_block_size must be positive")
    return [
        (lo, min(count, lo + block), np.random.default_rng(np.random.SeedSequence(int(seed), spawn_key=(index,))))
        for index, lo in enumerate(range(0, count, block))
    ]


def _run_float(config: SuiteConfig, *names: str, default: float) -> float:
    for name in names:
        value = config.run.get(name, config.run.get(name.upper()))
        if value is not None:
            return float(value)
    return float(default)


def _run_text(config: SuiteConfig, *names: str, default: str) -> str:
    for name in names:
        value = config.run.get(name, config.run.get(name.upper()))
        if value is not None:
            return str(value).strip().lower()
    return default


def _particle_diffusivities(config: SuiteConfig, duration_s: float, legacy_sigma_h: float) -> tuple[float, float, float]:
    """Resolve constant particle eddy diffusivities in m2/s.

    Explicit ``particle_k*`` keys use the random-walk convention directly.  If
    old configurations only set ``particle_sigma_h``, treat it as a target
    one-dimensional spread over the particle sampling duration rather than as a
    per-step displacement.
    """
    legacy_k = legacy_sigma_h**2 / max(2.0 * duration_s, 1.0)
    kx = _run_float(config, "particle_kx_m2_s", "particle_k_m2_s", default=legacy_k)
    ky = _run_float(config, "particle_ky_m2_s", "particle_k_m2_s", default=legacy_k)
    kz = _run_float(config, "particle_kz_m2_s", default=1.0)
    return max(kx, 0.0), max(ky, 0.0), max(kz, 0.0)


def _apply_vertical_boundary(
    z: Any,
    weights: Any,
    *,
    ground_m: float | np.ndarray,
    top_m: float,
    ground_policy: str,
    top_policy: str,
    xp: Any = np,
) -> tuple[Any, Any]:
    """Apply deterministic vertical boundary handling to particle positions."""
    bounded = xp.asarray(z)
    mass = xp.asarray(weights)
    ground = xp.asarray(ground_m)
    if ground.ndim == 0:
        ground = xp.full_like(bounded, float(ground))
    else:
        ground = xp.broadcast_to(ground, bounded.shape)
    top = xp.maximum(float(top_m), ground + 1.0)
    below = bounded < ground
    if ground_policy == "absorb_deposit":
        mass = xp.where(below, 0.0, mass)
        bounded = xp.where(below, ground, bounded)
    else:
        bounded = xp.where(below, 2.0 * ground - bounded, bounded)
    above = bounded > top
    if top_policy == "open":
        mass = xp.where(above, 0.0, mass)
        bounded = xp.where(above, top, bounded)
    else:
        bounded = xp.where(above, 2.0 * top - bounded, bounded)
        bounded = xp.clip(bounded, ground, top)
    return bounded, mass


def _terrain_at_points(
    terrain_m: np.ndarray,
    grid: Grid,
    x: np.ndarray,
    y: np.ndarray,
) -> np.ndarray:
    """Sample DEM elevation at particle positions using bilinear interpolation."""
    terrain = np.asarray(terrain_m, dtype=float)
    x_values = np.asarray(x, dtype=float)
    y_values = np.asarray(y, dtype=float)
    if terrain.shape != (grid.ny, grid.nx) or grid.nx == 0 or grid.ny == 0:
        return np.zeros_like(x_values, dtype=float)
    if grid.nx == 1 and grid.ny == 1:
        return np.full_like(x_values, float(terrain[0, 0]), dtype=float)

    fx = (x_values - float(grid.x[0])) / float(grid.dx) if grid.nx > 1 else np.zeros_like(x_values)
    fy = (y_values - float(grid.y[0])) / float(grid.dy) if grid.ny > 1 else np.zeros_like(y_values)
    fx = np.nan_to_num(fx, nan=0.0, neginf=0.0, posinf=max(grid.nx - 1, 0))
    fy = np.nan_to_num(fy, nan=0.0, neginf=0.0, posinf=max(grid.ny - 1, 0))
    fx = np.clip(fx, 0.0, max(grid.nx - 1, 0))
    fy = np.clip(fy, 0.0, max(grid.ny - 1, 0))
    ix0 = np.floor(fx).astype(int)
    iy0 = np.floor(fy).astype(int)
    ix1 = np.clip(ix0 + 1, 0, grid.nx - 1)
    iy1 = np.clip(iy0 + 1, 0, grid.ny - 1)
    wx = fx - ix0
    wy = fy - iy0

    lower = terrain[iy0, ix0] * (1.0 - wx) + terrain[iy0, ix1] * wx
    upper = terrain[iy1, ix0] * (1.0 - wx) + terrain[iy1, ix1] * wx
    return lower * (1.0 - wy) + upper * wy


def _wind(meteo: dict[str, Any]) -> tuple[float, float]:
    try:
        u = float(np.nanmean(np.asarray(meteo.get("u", [[2.0]]), dtype=float)))
        v = float(np.nanmean(np.asarray(meteo.get("v", [[0.0]]), dtype=float)))
    except (TypeError, ValueError) as exc:
        raise DataFormatError("particle model meteorology u/v must be numeric") from exc
    return u, v


def _particle_effective_release_heights(
    src: Any,
    *,
    source_ground_asl: float | None = None,
    release_height_agl: float | None = None,
    wind_speed: float,
    downwind_distances: np.ndarray,
    ambient_temperature: float,
    downwash: bool,
) -> np.ndarray:
    """Return effective release heights for particle-age travel distances."""
    u = max(float(wind_speed), 0.1)
    diameter = max(float(src.stack_diameter), 0.1)
    delta_t = max(float(src.exit_temperature) - float(ambient_temperature), 0.0)
    buoyancy = 9.80665 * float(src.exit_velocity) * diameter**2 * delta_t / (
        4.0 * max(float(ambient_temperature), 1.0)
    )
    if src.heat_release > 0.0:
        buoyancy += 8.8e-6 * float(src.heat_release)
    x = np.maximum(np.asarray(downwind_distances, dtype=float), 1.0)
    if buoyancy > 0.0:
        buoyant_rise = 1.6 * (buoyancy ** (1.0 / 3.0)) * (x ** (2.0 / 3.0)) / u
    else:
        buoyant_rise = np.zeros_like(x)
    momentum = max(float(src.exit_velocity), 0.0) * diameter / u
    rise = np.maximum(buoyant_rise, 3.0 * momentum)
    penalty = (
        stack_tip_downwash(float(release_height_agl if release_height_agl is not None else src.stack_height), diameter, float(src.exit_velocity), u)
        if downwash
        else 0.0
    )
    ground = float(src.z if source_ground_asl is None else source_ground_asl)
    release = float(src.stack_height if release_height_agl is None else release_height_agl)
    return np.maximum(ground + release + rise - penalty, 0.0)


def simulate_particles(
    config: SuiteConfig,
    meteo: dict[str, Any],
    *,
    n_particles: int | None = None,
    seed: int | None = None,
    terrain_fields: dict[str, np.ndarray] | None = None,
    parallel: str = "serial",
    gpu_backend: str | None = None,
    progress_callback: Callable[[int, float], None] | None = None,
    dense_output: str | Path | None = None,
) -> list[dict[str, float | str]]:
    """Run a deterministic Lagrangian particle screening alternative to Spritz.

    The module accepts the same SuiteConfig and meteorology files as the Gaussian
    Spritz kernel and emits the same receptor concentration table.
    It is designed for interoperability, not regulatory equivalence.
    """
    config.validate()
    if n_particles is None:
        n_particles = int(config.run.get("particles", config.run.get("PARTICLES", 2000)))
    if n_particles <= 0:
        raise DataFormatError("n_particles must be positive")
    base_seed = (
        seed
        if seed is not None
        else int(config.run.get("particle_random_seed", config.run.get("seed", config.run.get("SEED", 42))))
    )
    duration = float(config.run.get("particle_duration_s", config.run.get("PARTICLE_DURATION_S", 3600.0)))
    advection_steps = max(1, int(config.run.get("particle_advection_steps", config.run.get("PARTICLE_ADVECTION_STEPS", 8))))
    sigma_h = float(config.run.get("particle_sigma_h", 250.0))
    sigma_z = float(config.run.get("particle_sigma_z", 80.0))
    diffusion_model = _run_text(config, "particle_diffusion_model", default="constant")
    if diffusion_model != "constant":
        raise DataFormatError("run.particle_diffusion_model currently supports constant")
    kx, ky, kz = _particle_diffusivities(config, duration, sigma_h)
    vertical_boundary = _run_text(config, "particle_vertical_boundary", default="reflect")
    top_boundary = _run_text(config, "particle_top_boundary", default="reflect")
    if vertical_boundary not in {"reflect", "absorb_deposit"}:
        raise DataFormatError("run.particle_vertical_boundary must be reflect or absorb_deposit")
    if top_boundary not in {"reflect", "open"}:
        raise DataFormatError("run.particle_top_boundary must be reflect or open")
    top_m = _run_float(config, "particle_top_m", "model_top_m", default=1000.0)
    rng_mode = _run_text(config, "particle_rng_mode", default="numpy")
    if rng_mode not in PARTICLE_RNG_MODES:
        raise DataFormatError("run.particle_rng_mode must be numpy or parallel")
    parallel_rng = rng_mode == "parallel"
    rng_block = int(config.run.get("particle_rng_block_size", DEFAULT_PARTICLE_RNG_BLOCK))
    if rng_block <= 0:
        raise DataFormatError("run.particle_rng_block_size must be positive")
    receptor_radius = float(config.run.get("particle_receptor_radius", 400.0))
    washout_rate = precipitation_washout_rate(config, meteo)
    ambient_temperature = float(np.nanmean(np.asarray(meteo.get("temperature", [[293.15]]), dtype=float)))
    receptors = model_receptors(config)
    output_mode = concentration_output_mode(config)
    field_levels = field_z_levels(config)
    field_receptors = _grid_receptors(config, field_levels) if output_mode in {"grid", "both"} else ()
    field_ids = {rec.id for rec in field_receptors}
    sampled_terrain = terrain_fields or {}
    point_receptors = tuple(rec for rec in receptors if rec.id not in field_ids)
    ctx = get_mpi_context(parallel)
    # Shared output belongs exclusively to rank 0.  Keep this guard here as
    # well as in run() so direct simulate_particles() callers cannot make a
    # worker rank create or modify the NetCDF dataset.
    # Dense gridded fields are accumulated on every rank (each rank owns a
    # subset of sources); rank partials are summed on rank 0, which alone
    # opens the writer.  Without this, MPI runs would expand every grid cell
    # into a receptor row and change the product layout.
    dense_fields = dense_output is not None
    if dense_output is not None and not ctx.is_root:
        dense_output = None
    if dense_fields:
        receptors = point_receptors
    grid = Grid(**asdict(config.grid))
    terrain_m = np.asarray(sampled_terrain.get("terrain_m", np.zeros((grid.ny, grid.nx), dtype=float)), dtype=float)
    wind_sampler = WindSampler(meteo, grid_dx=config.grid.dx, grid_dy=config.grid.dy)
    x_edges = np.concatenate(
        (
            [grid.x[0] - 0.5 * grid.dx],
            0.5 * (grid.x[:-1] + grid.x[1:]),
            [grid.x[-1] + 0.5 * grid.dx],
        )
    )
    y_edges = np.concatenate(
        (
            [grid.y[0] - 0.5 * grid.dy],
            0.5 * (grid.y[:-1] + grid.y[1:]),
            [grid.y[-1] + 0.5 * grid.dy],
        )
    )
    total_emission = sum(src.emission_rate for src in config.sources) or 1.0

    gpu = get_gpu_context(gpu_backend or str(config.run.get("gpu_backend", "numpy")), rank=ctx.rank)
    xp = gpu.xp
    # MPI work split.  NumPy streams: each rank owns whole sources and the
    # rank partials are summed on rank 0.  Parallel streams: every block of
    # particles draws from its own spawned stream, so each rank advects a
    # contiguous range of the blocks of every source; the particle states are
    # then gathered in block order and rank 0 tallies them exactly as a
    # serial run (bit-identical for any number of ranks).
    block_split = parallel_rng and ctx.size > 1
    local_sources = (
        list(enumerate(config.sources)) if block_split else [(i, config.sources[i]) for i in ctx.partition(len(config.sources))]
    )
    times = output_times(config)
    rows: list[dict[str, float | str]] = []
    dense_writer: DenseConcentrationWriter | None = None
    if dense_output is not None:
        from sprtz.models.spritz import _field_lat_lon

        latitude, longitude = _field_lat_lon(config)
        point_templates: list[dict[str, float | str]] = []
        for rec in point_receptors:
            row: dict[str, float | str] = {
                "receptor": rec.id,
                "output_kind": "receptor",
                "x": rec.x,
                "y": rec.y,
                "z": rec.z,
                **_terrain_row_fields_for_receptor(sampled_terrain, rec.id),
            }
            if rec.latitude is not None and rec.longitude is not None:
                row["latitude"] = float(rec.latitude)
                row["longitude"] = float(rec.longitude)
            point_templates.append(row)
        datetimes = {
            float(time_value): dt.isoformat()
            for time_value in times
            if (dt := sample_datetime(config, time_value)) is not None
        }
        dense_writer = DenseConcentrationWriter(
            dense_output,
            times=times,
            x=grid.x,
            y=grid.y,
            z=field_levels,
            point_receptors=point_templates,
            z_reference=concentration_field_z_reference(config, meteo),
            latitude=latitude,
            longitude=longitude,
            surface_altitude=terrain_m if "terrain_m" in sampled_terrain else None,
            land_cover=sampled_terrain.get("land_cover"),
            datetimes=datetimes or None,
            global_attributes=particle_rng_attributes(config),
        )
    for time_index, time_value in enumerate(times, start=1):
        sample_dt = sample_datetime(config, time_value)
        firefighter_factor = _firefighters_emission_factor(config, sample_dt)
        receptor_values = {rec.id: {"concentration": 0.0, "dry_flux": 0.0, "wet_flux": 0.0} for rec in receptors}
        local_values = {rec.id: {"concentration": 0.0, "dry_flux": 0.0, "wet_flux": 0.0} for rec in receptors}
        field_concentration = np.zeros((len(field_levels), grid.ny, grid.nx), dtype=float) if dense_fields else None
        field_dry_flux = np.zeros_like(field_concentration) if field_concentration is not None else None
        field_wet_flux = np.zeros_like(field_concentration) if field_concentration is not None else None
        sample_window = min(duration, max(float(time_value), 0.0))
        if sample_window <= 0.0:
            sample_window = min(duration, float(config.run.get("output_interval_s", duration)))
        for source_index, src in local_sources:
            if not _source_active(config, src, sample_dt):
                continue
            source_ground_asl = _source_ground_altitude_m(src, sampled_terrain, grid)
            release_height_agl = _source_release_height_agl_m(src)
            seed_i = base_seed + source_index * 1000003 + int(round(float(time_value) * 10.0))
            rng = np.random.default_rng(seed_i)
            count = max(1, int(round(n_particles * src.emission_rate / total_emission)))
            streams = particle_block_streams(seed_i, count, rng_block) if parallel_rng else []
            # Particles [first, first + n_local) of this source live on this
            # rank: all of them, or the rank's contiguous range of blocks.
            first, n_local = 0, count
            if block_split:
                owned = ctx.partition(len(streams))
                streams = [streams[b] for b in owned]
                first = streams[0][0] if streams else 0
                n_local = (streams[-1][1] - first) if streams else 0
            if parallel_rng:
                # Parallel RNG mode: each fixed block draws travel, initial z
                # and the optional x/y spread from its own spawned stream.
                grng = None
                travel_h = np.empty(n_local, dtype=float)
                pz_h = np.empty(n_local, dtype=float)
                px_h = np.full(n_local, src.x, dtype=float)
                py_h = np.full(n_local, src.y, dtype=float)
                for b_lo, b_hi, block_rng in streams:
                    lo, hi, n = b_lo - first, b_hi - first, b_hi - b_lo
                    travel_h[lo:hi] = block_rng.uniform(0.0, sample_window, n)
                    pz_h[lo:hi] = source_ground_asl + release_height_agl + block_rng.normal(0.0, sigma_z, n)
                    if src.width > 0 or src.length > 0:
                        px_h[lo:hi] += block_rng.uniform(-0.5 * src.length, 0.5 * src.length, n)
                        py_h[lo:hi] += block_rng.uniform(-0.5 * src.width, 0.5 * src.width, n)
                travel, px, py, pz = (xp.asarray(a) for a in (travel_h, px_h, py_h, pz_h))
            elif gpu.backend == "cupy":
                grng = xp.random.default_rng(seed_i)
                travel = grng.uniform(0.0, sample_window, count)
                px = xp.full(count, src.x)
                py = xp.full(count, src.y)
                pz = source_ground_asl + release_height_agl + grng.normal(0.0, sigma_z, count)
            elif gpu.backend == "mlx":
                grng = None
                travel = xp.asarray(rng.uniform(0.0, sample_window, count))
                px = xp.full((count,), src.x)
                py = xp.full((count,), src.y)
                pz = source_ground_asl + release_height_agl + xp.asarray(rng.normal(0.0, sigma_z, count))
            else:
                grng = None
                travel = rng.uniform(0.0, sample_window, count)
                px = np.full(count, src.x, dtype=float)
                py = np.full(count, src.y, dtype=float)
                pz = source_ground_asl + release_height_agl + rng.normal(0.0, sigma_z, count)
            if (src.width > 0 or src.length > 0) and not parallel_rng:
                if gpu.backend == "cupy":
                    px += grng.uniform(-0.5 * src.length, 0.5 * src.length, count)
                    py += grng.uniform(-0.5 * src.width, 0.5 * src.width, count)
                elif gpu.backend == "mlx":
                    px += xp.asarray(rng.uniform(-0.5 * src.length, 0.5 * src.length, count))
                    py += xp.asarray(rng.uniform(-0.5 * src.width, 0.5 * src.width, count))
                else:
                    px += rng.uniform(-0.5 * src.length, 0.5 * src.length, count)
                    py += rng.uniform(-0.5 * src.width, 0.5 * src.width, count)
            if src.source_type.lower() == "flare":
                pz += max(src.heat_release, 0.0) ** (1.0 / 3.0) * 0.01
            release_time = xp.maximum(float(time_value) - travel, 0.0)
            step_dt = travel / float(advection_steps)
            travel_host = gpu.asnumpy(travel)
            plume_u, plume_v, plume_speed = wind_sampler.vector(
                src.x,
                src.y,
                max(source_ground_asl + release_height_agl, 0.0),
                max(float(time_value), 0.0),
            )
            del plume_u, plume_v
            plume_distances = np.maximum(plume_speed * np.maximum(travel_host, 1.0), 1.0)
            plume_heights = _particle_effective_release_heights(
                src,
                source_ground_asl=source_ground_asl,
                release_height_agl=release_height_agl,
                wind_speed=plume_speed,
                downwind_distances=plume_distances,
                ambient_temperature=ambient_temperature,
                downwash=bool(config.run.get("stack_tip_downwash", True)),
            )
            pz += xp.asarray(plume_heights) - (source_ground_asl + release_height_agl)
            boundary_weights = xp.ones(n_local)
            for step in range(advection_steps):
                current_time = release_time + (step + 0.5) * step_dt
                u_step, v_step = wind_sampler.sample(
                    gpu.asnumpy(px),
                    gpu.asnumpy(py),
                    gpu.asnumpy(pz),
                    gpu.asnumpy(current_time),
                )
                if parallel_rng:
                    # Per block and step: dx, dy, dz from the block's stream.
                    step_dt_host = gpu.asnumpy(step_dt)
                    draws = np.empty((3, n_local), dtype=float)
                    for b_lo, b_hi, block_rng in streams:
                        lo, hi = b_lo - first, b_hi - first
                        scale_dt = step_dt_host[lo:hi]
                        draws[0, lo:hi] = block_rng.normal(0.0, np.sqrt(2.0 * kx * scale_dt), hi - lo)
                        draws[1, lo:hi] = block_rng.normal(0.0, np.sqrt(2.0 * ky * scale_dt), hi - lo)
                        draws[2, lo:hi] = block_rng.normal(0.0, np.sqrt(2.0 * kz * scale_dt), hi - lo)
                    dx_random, dy_random, dz_random = (xp.asarray(draws[i]) for i in range(3))
                elif gpu.backend == "cupy":
                    dx_random = grng.normal(0.0, xp.sqrt(2.0 * kx * step_dt), count)
                    dy_random = grng.normal(0.0, xp.sqrt(2.0 * ky * step_dt), count)
                    dz_random = grng.normal(0.0, xp.sqrt(2.0 * kz * step_dt), count)
                else:
                    step_dt_host = gpu.asnumpy(step_dt)
                    dx_random = xp.asarray(rng.normal(0.0, np.sqrt(2.0 * kx * step_dt_host), count))
                    dy_random = xp.asarray(rng.normal(0.0, np.sqrt(2.0 * ky * step_dt_host), count))
                    dz_random = xp.asarray(rng.normal(0.0, np.sqrt(2.0 * kz * step_dt_host), count))
                px = px + xp.asarray(u_step) * step_dt + dx_random
                py = py + xp.asarray(v_step) * step_dt + dy_random
                pz = pz + dz_random
                if src.settling_velocity > 0.0:
                    pz = pz - float(src.settling_velocity) * step_dt
                pz, _boundary_mass = _apply_vertical_boundary(
                    pz,
                    xp.ones(n_local),
                    ground_m=0.0,
                    top_m=top_m,
                    ground_policy=vertical_boundary,
                    top_policy=top_boundary,
                    xp=xp,
                )
                boundary_weights *= _boundary_mass
            loss_rate = max(src.decay_rate, 0.0) + max(src.wet_scavenging, 0.0) + washout_rate
            loss_rate += max(src.deposition_velocity + src.settling_velocity, 0.0) / max(
                sigma_z * 10.0, 1.0
            )
            weights = xp.exp(-loss_rate * travel) * boundary_weights
            pz, weights = _apply_vertical_boundary(
                pz,
                weights,
                ground_m=0.0,
                top_m=top_m,
                ground_policy=vertical_boundary,
                top_policy=top_boundary,
                xp=xp,
            )
            px_np = gpu.asnumpy(px)
            py_np = gpu.asnumpy(py)
            pz_np = gpu.asnumpy(pz)
            weights_np = gpu.asnumpy(weights)
            if block_split:
                # Rank-order (= block-order) concatenation restores the serial
                # particle arrays; rank 0 alone tallies them.
                parts = ctx.allgather(np.stack([px_np, py_np, pz_np, weights_np]) if n_local else np.empty((4, 0)))
                px_np, py_np, pz_np, weights_np = np.concatenate(parts, axis=1)
                if not ctx.is_root:
                    continue
            particle_mass = src.emission_rate * sample_window / count
            point_volume = max(np.pi * receptor_radius**2 * max(sigma_z, 1.0), 1.0)
            for rec in point_receptors:
                dist2 = (px_np - rec.x) ** 2 + (py_np - rec.y) ** 2 + ((pz_np - rec.z) * 0.2) ** 2
                hits = dist2 <= receptor_radius**2
                value = float(np.sum(weights_np[hits])) * particle_mass / point_volume * firefighter_factor
                local_values[rec.id]["concentration"] += value
                local_values[rec.id]["dry_flux"] += value * max(src.deposition_velocity, 0.0)
                local_values[rec.id]["wet_flux"] += value * (max(src.wet_scavenging, 0.0) + washout_rate)
            if field_receptors:
                cell_volume = max(grid.dx * grid.dy * max(sigma_z, 1.0), 1.0)
                for level_index, level in enumerate(field_levels):
                    vertical_weight = np.exp(-0.5 * ((pz_np - level) / max(sigma_z, 1.0)) ** 2)
                    mass_grid, _, _ = np.histogram2d(
                        py_np,
                        px_np,
                        bins=(y_edges, x_edges),
                        weights=weights_np * vertical_weight,
                    )
                    conc_grid = mass_grid * particle_mass / cell_volume * firefighter_factor
                    conc_grid = np.where(float(level) >= terrain_m, conc_grid, 0.0)
                    if field_concentration is not None and field_dry_flux is not None and field_wet_flux is not None:
                        field_concentration[level_index] += conc_grid
                        field_dry_flux[level_index] += conc_grid * max(src.deposition_velocity, 0.0)
                        field_wet_flux[level_index] += conc_grid * (max(src.wet_scavenging, 0.0) + washout_rate)
                    else:
                        for iy in range(grid.ny):
                            for ix in range(grid.nx):
                                rec_id = f"G{iy}_{ix}" if len(field_levels) == 1 else f"G{level_index}_{iy}_{ix}"
                                value = float(conc_grid[iy, ix])
                                local_values[rec_id]["concentration"] += value
                                local_values[rec_id]["dry_flux"] += value * max(src.deposition_velocity, 0.0)
                                local_values[rec_id]["wet_flux"] += value * (max(src.wet_scavenging, 0.0) + washout_rate)
        gathered = ctx.allgather(local_values)
        if ctx.size > 1 and not block_split and field_concentration is not None and field_dry_flux is not None and field_wet_flux is not None:
            # Sum rank partials on rank 0 in rank order (0.0 + rank0 + rank1 + ...),
            # the same reduction order used for receptor values.
            partials = ctx.gather((field_concentration, field_dry_flux, field_wet_flux))
            if partials is not None:
                field_concentration = np.zeros_like(field_concentration)
                field_dry_flux = np.zeros_like(field_concentration)
                field_wet_flux = np.zeros_like(field_concentration)
                for part_c, part_d, part_w in partials:
                    field_concentration += part_c
                    field_dry_flux += part_d
                    field_wet_flux += part_w
        for partial in gathered:
            for rec_id, values in partial.items():
                receptor_values[rec_id]["concentration"] += float(values["concentration"])
                receptor_values[rec_id]["dry_flux"] += float(values["dry_flux"])
                receptor_values[rec_id]["wet_flux"] += float(values["wet_flux"])
        for rec in receptors:
            total = 0.0
            dry_flux = 0.0
            wet_flux = 0.0
            total += receptor_values[rec.id]["concentration"]
            dry_flux += receptor_values[rec.id]["dry_flux"]
            wet_flux += receptor_values[rec.id]["wet_flux"]
            row: dict[str, float | str] = {
                "time": time_value,
                **({} if sample_dt is None else {"datetime": sample_dt.isoformat()}),
                "receptor": rec.id,
                "output_kind": "field" if rec.id in field_ids else "receptor",
                "x": rec.x,
                "y": rec.y,
                "z": rec.z,
                **_terrain_row_fields_for_receptor(sampled_terrain, rec.id),
                "concentration": total,
                "dry_flux": dry_flux,
                "wet_flux": wet_flux,
            }
            if rec.latitude is not None and rec.longitude is not None:
                row["latitude"] = float(rec.latitude)
                row["longitude"] = float(rec.longitude)
            rows.append(row)
        if dense_writer is not None and field_concentration is not None and field_dry_flux is not None and field_wet_flux is not None:
            dense_writer.write_time(
                time_value,
                concentration=field_concentration,
                dry_flux=field_dry_flux,
                wet_flux=field_wet_flux,
                receptor_rows=rows[-len(receptors):] if receptors else [],
            )
        if ctx.is_root:
            if progress_callback is not None:
                progress_callback(time_index, time_value)
            else:
                LOGGER.info(
                    "Spritz particles: concentration output interval reached index=%d output_time_s=%.0f",
                    time_index,
                    time_value,
                )
    if dense_writer is not None:
        dense_writer.close()
    return rows


def particle_rng_attributes(config: SuiteConfig) -> dict[str, str] | None:
    """NetCDF global attributes recording the opt-in parallel particle RNG mode (None for numpy)."""
    if _run_text(config, "particle_rng_mode", default="numpy") != "parallel":
        return None
    block = int(config.run.get("particle_rng_block_size", DEFAULT_PARTICLE_RNG_BLOCK))
    return {"particle_rng_mode": "parallel", "particle_rng_block_size": str(block)}


def write_particle_output(
    path: str | Path,
    rows: list[dict[str, float | str]],
    output_format: str = "auto",
    global_attributes: dict[str, str] | None = None,
) -> None:
    fmt = infer_format(path, output_format)
    if fmt == "netcdf":
        write_cf_concentration(path, rows, global_attributes)
    elif fmt == "calpuff":
        write_calpuff_concentration_dat(path, rows)
    elif fmt == "legacy":
        write_legacy_table(path, "Spritz particle concentration and deposition table", rows)
    else:
        write_csv(path, rows)


def run(
    config: SuiteConfig,
    meteo_path: str | Path,
    output: str | Path,
    output_format: str = "auto",
    seed: int | None = None,
    *,
    terrain_input: str | Path | None = None,
    parallel: str = "serial",
    gpu_backend: str | None = None,
    progress_callback: Callable[[int, float], None] | None = None,
) -> list[dict[str, float | str]]:
    ctx = get_mpi_context(parallel)
    terrain_fields = terrain_fields_for_grid(terrain_input, config)
    fmt = infer_format(output, output_format)
    dense_output = (
        output
        if fmt == "netcdf" and concentration_output_mode(config) in {"grid", "both"}
        else None
    )
    rows = simulate_particles(
        config,
        read_meteorology(meteo_path),
        seed=seed,
        terrain_fields=terrain_fields,
        parallel=parallel,
        gpu_backend=gpu_backend,
        progress_callback=progress_callback,
        dense_output=dense_output,
    )
    if ctx.is_root and dense_output is None:
        write_particle_output(output, rows, output_format, particle_rng_attributes(config))
    ctx.barrier()
    return rows

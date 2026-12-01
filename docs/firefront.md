# SpritzFire

## Scientific Scope

This document introduces SpritzFire as a clean-room cellular fire-front component coupled to Sprtz meteorology and dispersion products. It frames the model as a deterministic research and screening workflow rather than a certified operational fire simulator.

SpritzFire is a clean-room stochastic cellular-automaton wildfire spread module for Sprtz. It uses PROPAGATOR-inspired fuel classes, Moore-neighborhood spread, named wind/slope/moisture modifiers, ensemble realizations, and JSON/NetCDF output.

## Configuration

Add a `fire` block with ignitions, realizations, moisture fallback, runtime, seed, and optional spotting, FIRMS, buoyancy, GPU, or MPI settings. Use `sprtzfire --config examples/wildfire_minimal.json --output-dir output_fire`.

`examples/wildfire_scenario.json` is the reference scenario of use cases 06f-09:
a 161 x 161 grid at 100 m around 40.821 N, 14.426 E, 32 realizations over 6 h
and a smoke source coupled through `--backend fire+puff`.
`examples/wildfire_scenario_parallel.json` is the same scenario with
`rng_mode = "parallel"` and RandomFront spotting.

| Key | Default | Meaning |
| --- | --- | --- |
| `fire.ignitions` | `[]` | List of ignition points. Each has `row`/`col` (grid indices) **or** `lat`/`lon` (degrees, projected with the local azimuthal-equidistant transform centred on `metadata.center_lat/center_lon`), and an optional ISO-8601 UTC `time`. |
| `fire.realizations` | 32 | Ensemble size. |
| `fire.t_max_seconds` | 14400 | Simulated duration after the first ignition. |
| `fire.output_interval_seconds` | 900 | Snapshot interval. |
| `fire.seed` | 42 | Seed of the NumPy `SeedSequence`. |
| `fire.ros_model` | `"wang"` | Wind factor (`wang` or `classic`). |
| `fire.rng_mode` | `"numpy"` | `numpy`: one sequential PCG64 stream, bit-identical across Python, C++, OpenMP and MPI ranks. `parallel`: counter-based hash, order-free and therefore thread/GPU friendly (see below). |

Ignition timing. The earliest ignition time is the simulation start. Every
other ignition is applied when the simulation clock reaches its offset from
that start (for example 5400 s for an ignition 1 h 30 min later), so several
fires can start at different places and times. Ignitions without `time` start
at `t = 0`. The cell size is the configured `grid.dx` (`grid.dy` should match;
a warning is logged otherwise).

Grid orientation. Row index `j` increases northward (`y = y0 + j dy`), the
same convention as the CF `y` coordinate, SpritzMet and the dispersion grids.
Spread toward bearing 0 (north) therefore increases the row index, and the
wind direction used by the CA is the direction the wind blows **to**.

## Outputs

`firefront.nc` or JSON fallback stores fire probability, mean arrival time, intensity, and snapshots. `fire_perimeter.geojson` stores thresholded perimeter envelopes.
The NetCDF `time` coordinate is CF compliant: `seconds since <first ignition> UTC`
when ignition times are configured, otherwise
`seconds since 1970-01-01 00:00:00 UTC` with a `comment` stating that the
offsets are relative to the simulation start (no datetime is inferred).
Projected `x`/`y` coordinates use the configured `grid.x0/y0/dx/dy`, and
`lat`/`lon` are added when the grid has a geographic centre.

| Use case 06f: final fire probability | Mean arrival time |
| --- | --- |
| ![Fire probability](assets/uc06plus/uc06f_fire_probability_final.png) | ![Arrival time](assets/uc06plus/uc06f_fire_arrival_time.png) |

![Fire probability animation](assets/animations/uc06f_fire_probability.gif)

## Advanced Features

RandomFront spotting, FIRMS ignition ingestion, semi-coupled buoyancy correction, and GPU detection are optional. CPU serial execution remains the baseline.

## Parallel Execution

SpritzFire uses realization splitting for MPI. Optional CUDA is selected per rank with `--gpu-backend auto` or `--gpu-backend cupy`; NumPy CPU execution remains the default.

Both implementations restrict each CA step to the bounding box of burning
cells and evaluate all candidate transitions of a step with array operations
(Python) or OpenMP threads (C++), while the random draws keep the exact
sequential order of the reference loop. Results are bit-identical to the
reference loop, to the C++ implementation and across thread counts. See
`docs/firefront_numerical.md` for the algorithm and
`docs/wildfire_performance.md` for measured speed-ups on four hosts.

```mermaid
flowchart LR
  cfg[config.json<br/>fire.ignitions, rng_mode] --> sched[ignition schedule<br/>row/col or lat/lon, UTC times]
  sched --> ca[CA step<br/>active window, vectorised candidates]
  met[SpritzMet wind<br/>U10M/V10M] --> ca
  ca -->|output interval| snap[snapshots<br/>probability, intensity]
  ca --> spot[RandomFront spotting<br/>optional]
  spot --> ca
  snap --> nc[firefront.nc CF<br/>fire_perimeter.geojson]
  nc --> puff[fire+puff smoke<br/>concentration.nc]
```

## References

- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 1: Physical and quasi-physical models. International Journal of Wildland Fire, 18(4), 349-368.
- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 2: Empirical and quasi-empirical models. International Journal of Wildland Fire, 18(4), 369-386.
- Mandel, J., Beezley, J. D., and Kochanski, A. K. (2011). Coupled atmosphere-wildland fire modeling with WRF-Fire. Geoscientific Model Development, 4, 591-610. https://doi.org/10.5194/gmd-4-591-2011
- Courant, R., Friedrichs, K., and Lewy, H. (1928). Uber die partiellen Differenzengleichungen der mathematischen Physik. Mathematische Annalen, 100, 32-74.
- LeVeque, R. J. (1997). Wave propagation algorithms for multidimensional hyperbolic systems. Journal of Computational Physics, 131(2), 327-353.

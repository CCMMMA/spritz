# SpritzFire Numerical Methods

## Scientific Scope

This document records the numerical assumptions behind SpritzFire. It is intended to make empirical coefficients, conservation choices, monotonicity expectations, and stability limits visible to reviewers.

## Cellular Automaton

Spread uses a Moore neighborhood. Transition probability is the nominal 7-class fuel probability multiplied by named wind, slope, and fine-fuel-moisture factors, then clamped to `[0, 1]`.

### Exact vectorised step

The reference algorithm visits every burning cell of every realization in
row-major order, then each of its 8 neighbours, and draws one uniform number
per unburned, burnable neighbour. A transition is proposed when the draw is
below the transition probability; it commits at `t + transit_time`. Both
implementations reproduce this exactly while avoiding the per-cell loop:

1. **Active window and front sources.** Only the bounding box of burning
   cells (padded by one cell) is scanned; cells outside it cannot change
   during the step. The box is cached and grows with each commit. Inside it,
   only *front* sources are expanded: burning cells with at least one open
   neighbour (unburnt, not committing in this step, burnable). Interior cells
   produce no draw in the reference loop, so skipping them changes neither the
   candidate order nor the random stream; on a 801 x 801, 128-realization,
   12 h run this alone makes the Python step about four times faster.
2. **Candidate gathering.** All (burning cell, neighbour) pairs inside the
   window are built at once, in the reference order. Transition probability
   and rate of spread are evaluated per pair from tabulated fuel factors, a
   per-unique-slope factor table and the wind factor (`wang` or `classic`).
3. **Bulk draws.** `rng.random(n)` for the `n` candidates yields the same
   numbers as `n` sequential calls of the PCG64 stream, so draws are taken in
   one call (Python) or precomputed in parallel and consumed in order (C++).
4. **Order-dependent fallback.** If a proposed transition would commit within
   the same step (`transit_time <= dt`) to a cell that is also targeted later
   in the sweep, the sequential result could depend on order. The step then
   restores the generator state and replays the reference loop, so results stay
   bit-identical in every case. With realistic wind this fallback is rare.

Commits, the fire-probability snapshots and the mean arrival time are
likewise evaluated on the window only (zero or NaN outside it, as in the
full-grid formulas), and in C++ they run on OpenMP threads with integer
counts and the per-cell realization order of float sums preserved.

The 140 x 133 regression tests in `tests/test_firefront_vectorized.py` compare
the vectorised and reference steps for both wind models and for strong-wind
cases that trigger the fallback.

### Random-number modes

- `numpy` (default): one PCG64 stream per run, consumed in the reference
  order. Python, C++ serial, C++ OpenMP and MPI realization splitting (with
  `seed + rank`) are bit-identical between the two implementations.
- `parallel` (opt-in): each draw is a SplitMix64 hash of
  `(seed, step, realization, cell, neighbour)` mapped to `[0, 1)` with 53-bit
  resolution. Draws do not depend on evaluation order, so Python evaluates the
  whole window in one array expression and C++ spreads it over OpenMP threads
  or CUDA. The mode is bit-identical between Python and C++ and statistically
  equivalent to `numpy`; it is recorded in the NetCDF `rng_mode` attribute.

### Orientation

The row index increases northward. The neighbour offsets are
`dr = (1, 1, 0, -1, -1, -1, 0, 1)`, `dc = (0, 1, 1, 1, 0, -1, -1, -1)` for
bearings 0, 45, ... 315 degrees, and RandomFront spotting lands brands at
`dr = round(d cos(az) / dx)`, `dc = round(d sin(az) / dx)`.

## Rate Of Spread

Nominal ROS is adjusted by the same modifiers. Transition time is cell distance divided by ROS, with diagonal moves using `sqrt(2) * dx`.

## Byram Intensity

Byram fireline intensity is computed from available fuel load, heat of combustion, moisture, and ROS.

Both implementations keep the ROS grid and moisture plane of the last step
and evaluate the full-grid intensity only when it is read: by a snapshot,
the final result or RandomFront spotting. The field is identical to an eager
evaluation after every step. Skipping the per-step evaluation removes the
memory-bandwidth bottleneck that made several MPI ranks per node slower than
one process.

## RandomFront Spotting

Firebrand landing distance follows a lognormal distribution. The location parameter derives from intensity, wind speed at ABL top, ABL height, firebrand radius, and settling velocity. The 99.5th percentile defines the characteristic maximum spotting distance.

## Buoyancy Correction

Semi-coupled buoyancy uses Byram convective number. Wind-driven fires below `N_c=2` are unchanged; plume-dominated fires above `N_c=10` receive full core updraft reduction and perimeter inflow enhancement.

## References

- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 1: Physical and quasi-physical models. International Journal of Wildland Fire, 18(4), 349-368.
- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 2: Empirical and quasi-empirical models. International Journal of Wildland Fire, 18(4), 369-386.
- Mandel, J., Beezley, J. D., and Kochanski, A. K. (2011). Coupled atmosphere-wildland fire modeling with WRF-Fire. Geoscientific Model Development, 4, 591-610. https://doi.org/10.5194/gmd-4-591-2011
- Courant, R., Friedrichs, K., and Lewy, H. (1928). Uber die partiellen Differenzengleichungen der mathematischen Physik. Mathematische Annalen, 100, 32-74.
- LeVeque, R. J. (1997). Wave propagation algorithms for multidimensional hyperbolic systems. Journal of Computational Physics, 131(2), 327-353.
- Weil, J. C., Sykes, R. I., and Venkatram, A. (1992). Evaluating air-quality models: review and outlook. Journal of Applied Meteorology, 31(10), 1121-1145.

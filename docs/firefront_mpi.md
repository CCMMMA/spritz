# SpritzFire MPI

## Scientific Scope

This document describes optional MPI decomposition for SpritzFire. It emphasizes deterministic domain or realization partitioning, rank-local work, and rank-0 responsibility for shared outputs.

SpritzFire MPI splits stochastic realizations across ranks and rank 0 reduces ensemble probability and arrival time. With the default random streams (`fire.rng_mode = "numpy"`) each rank runs independent realizations with a rank-offset seed. With the order-independent streams (`fire.rng_mode = "parallel"`) every draw is keyed by the global realization index, and the split reproduces the serial ensemble bit for bit.

```bash
mpiexec -n 4 sprtzfire --config examples/wildfire_mpi.json --output-dir output_fire_mpi --parallel mpi
```

MPI remains optional and requires `mpi4py`.

### Equivalence with serial runs: `numpy` streams

Rank `r` runs `ceil(R / size)` realizations drawn from an independent stream
seeded with `fire.seed + r`. The serial NumPy mode draws all realizations from
one sequential stream, so an MPI ensemble is statistically, not bitwise,
equivalent to a serial ensemble of the same size. Everything that does not
depend on the random stream follows the serial path exactly:

- the wind comes from `run.default_fire_wind_speed` and
  `run.default_fire_wind_dir_rad`, as in serial runs;
- the fireline intensity is taken from rank 0;
- snapshot times come from the deterministic time stepping, and the
  probability of each snapshot is the realization-weighted mean of the rank
  probabilities, `sum_r n_r p_r / R`, so the GeoJSON perimeters are filled;
- `--interchange json` writes `firefront.json`, and the `fire+puff` backend
  runs the Gaussian smoke stage after the fire stage;
- rank 0 alone writes `firefront.nc|json`, `firefront.csv` and
  `fire_perimeter.geojson`.

### Exact split: `parallel` streams

With `fire.rng_mode = "parallel"` the counter-based draws depend on (seed,
step, realization, cell) only, so the work can be split without changing a
single value:

1. Rank `r` holds the balanced block of global realizations
   `[r R / size, (r + 1) R / size)` (the first `R mod size` ranks get one more)
   and keeps `fire.seed`; `FireFront.set_realization_offset(start)` keys every
   draw, including the spotting streams, by the global realization.
2. The fireline intensity, read by spotting and by snapshots, uses the rate
   of spread grid maximised over all realizations. When the intensity of a
   step is first read, the ranks max-reduce that step's grid
   (`FireFront.ros_reducer`: `MPI_Allreduce` with `MPI_MAX`). Steps whose
   intensity is never read (no spotting, no snapshot) skip the collective;
   without spotting this is one reduction per snapshot instead of one per
   CA step. The reduction covers only the band of rows that holds non-zero
   values on any rank, whose bounds are max-reduced first. A maximum does not
   depend on the order of its operands, so the result is exact.
3. Ranks without realizations (more ranks than realizations) still join every
   reduction, `FireFront.ros_reduction_count()` times, with an empty grid;
   the count replays the time loop of `run` (spotting steps, snapshots and
   the final result when the last step was not read).
4. Snapshots travel as integer burning counts (probability × local
   realizations), which rank 0 sums and divides by `R`; arrival times are
   combined in global realization order as in the serial loops.

The products (`firefront.nc`, CSV, GeoJSON) are identical to a serial run
for any number of ranks, in Python (`firefront_mpi.run_mpi`) and in sprtzpp
alike, and the run logs `seed=... (global realization streams)`.

Earlier versions used a fixed 4 m/s wind, wrote zero intensity and an empty
perimeter file, always wrote NetCDF, and skipped the puff stage of `fire+puff`
under MPI.

Use `--gpu-backend auto` or `--gpu-backend cupy` to select one optional CUDA backend per rank. Realization splitting is retained because it minimizes communication and composes cleanly with one GPU per MPI process.

## C++ implementation

`sprtzpp spritzfire --parallel mpi` (or `sprtzpp run ... --backend firefront`
under `mpiexec`) uses the same decompositions as `firefront_mpi.py` (ceil-sized
chunks with `seed + rank` streams in `numpy` mode, balanced global blocks with
the ROS max-reduction in `parallel` mode) and the same rank-0 reduction, and
produces identical products. Inside each rank, OpenMP threads sweep CA cells.
Before rank 0 writes `firefront.nc`, it deals the `fire_probability` and
`intensity` snapshot maps to all ranks, which compress them (byte shuffle +
deflate, the variables' own pipeline); rank 0 stores the encoded chunks with
HDF5 direct chunk writes. Strong scaling on two cluster nodes is reported in
[mpi_scaling.md](mpi_scaling.md).

## References

- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 1: Physical and quasi-physical models. International Journal of Wildland Fire, 18(4), 349-368.
- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 2: Empirical and quasi-empirical models. International Journal of Wildland Fire, 18(4), 369-386.
- Mandel, J., Beezley, J. D., and Kochanski, A. K. (2011). Coupled atmosphere-wildland fire modeling with WRF-Fire. Geoscientific Model Development, 4, 591-610. https://doi.org/10.5194/gmd-4-591-2011
- Courant, R., Friedrichs, K., and Lewy, H. (1928). Uber die partiellen Differenzengleichungen der mathematischen Physik. Mathematische Annalen, 100, 32-74.
- LeVeque, R. J. (1997). Wave propagation algorithms for multidimensional hyperbolic systems. Journal of Computational Physics, 131(2), 327-353.
- Message Passing Interface Forum. (1994). MPI: A message-passing interface standard. International Journal of Supercomputer Applications, 8(3-4), 159-416.

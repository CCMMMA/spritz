# SpritzFire MPI

## Scientific Scope

This document describes optional MPI decomposition for SpritzFire. It emphasizes deterministic domain or realization partitioning, rank-local work, and rank-0 responsibility for shared outputs.

SpritzFire MPI splits stochastic realizations across ranks. Each rank runs independent realizations with a rank-offset seed and rank 0 reduces ensemble probability and arrival time.

```bash
mpiexec -n 4 sprtzfire --config examples/wildfire_mpi.json --output-dir output_fire_mpi --parallel mpi
```

MPI remains optional and requires `mpi4py`.

### Equivalence with serial runs

Rank `r` runs `ceil(R / size)` realizations drawn from an independent stream
seeded with `fire.seed + r`. The serial NumPy mode draws all realizations from
one sequential stream, so an MPI ensemble is statistically, not bitwise,
equivalent to a serial ensemble of the same size. Everything that does not
depend on the random stream follows the serial path exactly:

- the wind comes from `run.default_fire_wind_speed` and
  `run.default_fire_wind_dir_rad`, as in serial runs;
- the fireline intensity is deterministic and taken from rank 0;
- snapshot times come from the deterministic time stepping, and the
  probability of each snapshot is the realization-weighted mean of the rank
  probabilities, `sum_r n_r p_r / R`, so the GeoJSON perimeters are filled;
- `--interchange json` writes `firefront.json`, and the `fire+puff` backend
  runs the Gaussian smoke stage after the fire stage;
- rank 0 alone writes `firefront.nc|json`, `firefront.csv` and
  `fire_perimeter.geojson`.

Earlier versions used a fixed 4 m/s wind, wrote zero intensity and an empty
perimeter file, always wrote NetCDF, and skipped the puff stage of `fire+puff`
under MPI.

Use `--gpu-backend auto` or `--gpu-backend cupy` to select one optional CUDA backend per rank. Realization splitting is retained because it minimizes communication and composes cleanly with one GPU per MPI process.

## C++ implementation

`sprtzpp spritzfire --parallel mpi` (or `sprtzpp run ... --backend firefront`
under `mpiexec`) uses the same ceil-sized realization chunks, `seed + rank`
streams and rank-0 reduction as `firefront_mpi.py`, and produces identical
products. Inside each rank, OpenMP threads sweep CA cells.

## References

- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 1: Physical and quasi-physical models. International Journal of Wildland Fire, 18(4), 349-368.
- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 2: Empirical and quasi-empirical models. International Journal of Wildland Fire, 18(4), 369-386.
- Mandel, J., Beezley, J. D., and Kochanski, A. K. (2011). Coupled atmosphere-wildland fire modeling with WRF-Fire. Geoscientific Model Development, 4, 591-610. https://doi.org/10.5194/gmd-4-591-2011
- Courant, R., Friedrichs, K., and Lewy, H. (1928). Uber die partiellen Differenzengleichungen der mathematischen Physik. Mathematische Annalen, 100, 32-74.
- LeVeque, R. J. (1997). Wave propagation algorithms for multidimensional hyperbolic systems. Journal of Computational Physics, 131(2), 327-353.
- Message Passing Interface Forum. (1994). MPI: A message-passing interface standard. International Journal of Supercomputer Applications, 8(3-4), 159-416.

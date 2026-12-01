# SpritzFire GPU Acceleration Guide

## Scientific Scope

This document describes optional GPU execution for SpritzFire. It treats acceleration as an implementation detail that must preserve serial numerical semantics, reproducibility, and graceful fallback on CPU-only systems.

## Backends

Backend detection tries CuPy, then Numba CUDA, then NumPy. `_detect_gpu_backend()` never raises.

## Installation

Install the CuPy package matching your CUDA version, such as `cupy-cuda11x` or `cupy-cuda12x`. CPU execution needs no GPU package.

## MPI

GPU and MPI can be combined by assigning one GPU-capable process per rank:

```bash
mpiexec -n 4 sprtzfire --config examples/wildfire_mpi.json --output-dir output_fire --parallel mpi --gpu-backend auto
```

SpritzFire's best MPI decomposition is realization splitting. Each rank owns independent stochastic realizations; a CUDA backend is selected per rank and should keep CA state on device between output intervals in accelerated implementations.

## C++ implementation

`sprtzpp spritzfire --gpu-backend cuda` runs the CA sweep in a CUDA kernel when
`fire.rng_mode = "parallel"` is set. That mode uses a counter-based random
hash, recorded in the NetCDF `rng_mode` attribute, which is statistically but
not bitwise equivalent to the NumPy stream. The same mode is implemented in
Python (`sprtzfire`, `sprtz run --backend firefront`), and the Python, C++ CPU
and CUDA products of `examples/wildfire_scenario_parallel.json` are
bit-identical (CUDA is compiled with `-fmad=false`). With the default `numpy` mode the
C++ binary keeps the bit-compatible CPU stream and logs that the GPU sweep was
skipped.

The CUDA step keeps its device buffers between CA steps, uploads the static
fuel and slope fields once per run, and sweeps and transfers only the rows of
the burning bounding box (padded by one cell); the maximum rate of spread over
realizations is reduced on the device. Only the pending-arrival rows and one
rate-of-spread plane return to the host, where the commit runs. On an RTX 4080
SUPER this cut the 401 x 401, 64-realization, 6 h case from 7.9 s to 1.2 s
with bit-identical output. Measured GPU and CPU timings on the three Linux
hosts are in `docs/wildfire_performance.md`; for these grid sizes the CA work
per step is small and a multi-core CPU is as fast as the GPU, which pays off
only for much larger ensembles or grids.
See `docs/sprtzpp.md` for the full benchmark.

## References

- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 1: Physical and quasi-physical models. International Journal of Wildland Fire, 18(4), 349-368.
- Sullivan, A. L. (2009). Wildland surface fire spread modelling, 1990-2007. 2: Empirical and quasi-empirical models. International Journal of Wildland Fire, 18(4), 369-386.
- Mandel, J., Beezley, J. D., and Kochanski, A. K. (2011). Coupled atmosphere-wildland fire modeling with WRF-Fire. Geoscientific Model Development, 4, 591-610. https://doi.org/10.5194/gmd-4-591-2011
- Courant, R., Friedrichs, K., and Lewy, H. (1928). Uber die partiellen Differenzengleichungen der mathematischen Physik. Mathematische Annalen, 100, 32-74.
- LeVeque, R. J. (1997). Wave propagation algorithms for multidimensional hyperbolic systems. Journal of Computational Physics, 131(2), 327-353.
- Message Passing Interface Forum. (1994). MPI: A message-passing interface standard. International Journal of Supercomputer Applications, 8(3-4), 159-416.

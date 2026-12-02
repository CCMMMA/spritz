# HPC And SLURM

The optional SpritzMet projection scales linearly with grid cells and
iterations. Use serial execution for validation-quality projected winds until
a halo-coupled MPI solver is available. See
[`spritzmet_physics.md`](spritzmet_physics.md).

## Scientific Scope

This document describes batch and SLURM execution of Sprtz workflows. It emphasizes reproducibility, optional parallelism, deterministic serial fallback, and audit-friendly logs for scientific computing environments.

This guide shows how to submit Spritz modules on an HPC system with SLURM. The commands assume the package is installed in `.venv` and optional MPI dependencies are available.

Sprtz's academic execution model is hierarchical: MPI ranks distribute global work, rank-local CPU workers subdivide each rank's work, and NumPy/CuPy arrays execute dense kernels. Use scheduler `cpus-per-task` for `--threads-per-rank`, and avoid BLAS/OpenMP oversubscription by setting those thread counts deliberately.

## Environment

```bash
module load python/3.11 openmpi/4.1
source .venv/bin/activate
```

For NetCDF-CF collective IO or GPU jobs, load site-specific modules:

```bash
module load hdf5-parallel netcdf4-parallel cuda
```

## SpritzMet

Use spatial MPI decomposition and optional CUDA:

```bash
#!/bin/bash
#SBATCH --job-name=spritzmet
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --time=00:20:00
#SBATCH --mem-per-cpu=2G

module load python/3.11 openmpi/4.1
source .venv/bin/activate
mpiexec -n $SLURM_NTASKS spritzmet --config examples/minimal.json --output output_hpc/meteo.nc --format netcdf --parallel mpi --gpu-backend auto
```

## Gaussian Or Particle Dispersion

Gaussian uses receptor decomposition. Particles use source decomposition.

```bash
#!/bin/bash
#SBATCH --job-name=spritz_dispersion
#SBATCH --ntasks=8
#SBATCH --time=00:20:00

module load python/3.11 openmpi/4.1
source .venv/bin/activate
mpiexec -n $SLURM_NTASKS spritz --config examples/minimal.json --meteo output_hpc/meteo.nc --output output_hpc/concentration.nc --format netcdf --backend gaussian --parallel mpi --gpu-backend auto
mpiexec -n $SLURM_NTASKS spritz --config examples/minimal.json --meteo output_hpc/meteo.nc --output output_hpc/particles.nc --format netcdf --backend particles --parallel mpi --gpu-backend auto
```

## SpritzFire

SpritzFire uses realization splitting. One GPU per rank is recommended on GPU nodes.

```bash
#!/bin/bash
#SBATCH --job-name=spritzfire
#SBATCH --ntasks=4
#SBATCH --gres=gpu:4
#SBATCH --time=00:30:00

module load python/3.11 openmpi/4.1 cuda
source .venv/bin/activate
mpiexec -n $SLURM_NTASKS sprtzfire --config examples/wildfire_mpi.json --output-dir output_fire_hpc --parallel mpi --gpu-backend auto --interchange netcdf
```

## Backward Attribution

```bash
#!/bin/bash
#SBATCH --job-name=sprtz_backward
#SBATCH --ntasks=4
#SBATCH --time=00:10:00

module load python/3.11 openmpi/4.1
source .venv/bin/activate
spritzmet --config examples/backward_plume.json --output output_backward/meteo.json --format json
mpiexec -n $SLURM_NTASKS sprtz-backward --config examples/backward_plume.json --meteo output_backward/meteo.json --model gaussian --output output_backward/source_likelihood.json
```

## Practical Notes

- Use `--parallel mpi` when SLURM allocated multiple ranks.
- Use `--thread-backend auto --threads-per-rank $SLURM_CPUS_PER_TASK` for hybrid CPU jobs.
- With conda-forge Open MPI on a single node, export `OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader OMPI_MCA_mtl=^ofi` to avoid slow UCX device probing in `MPI_Init` (see `docs/performance.md`).
- Keep a CUDA toolkit's `lib64/stubs` directory off `LD_LIBRARY_PATH` when running jobs. The stub `libnvidia-ml.so`/`libcuda.so` are for linking only; on GPU-less nodes Open MPI, UCX and hwloc load them in every rank, print NVML warnings, run `lsof` and probe CUDA, which raised the 32-rank `MPI_Init` time from 1.9 s to 7.8 s (see `docs/mpi_scaling.md`).
- Use `--gpu-backend cupy` only when CUDA/CuPy is guaranteed; otherwise use `auto`.
- Keep output directories per job to avoid concurrent writes.
- Run `sprtz doctor --require-mpi` on the target node before production jobs.
- Prefer NetCDF-CF for chained HPC workflows.

## C++ Implementation (sprtzpp)

Build `sprtzpp` once per partition (CPU with MPI/OpenMP, GPU with
`-DSPRTZPP_ENABLE_CUDA=ON`) and launch it like the Python commands:

```bash
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=8
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
srun build/sprtzpp/sprtzpp run examples/minimal.json --output-dir out_cpp --parallel mpi
```

`tools/sprtzpp_usecase_parity.sh` runs all use cases with both implementations
inside an allocation and records timings and parity (`docs/sprtzpp.md`).

`tools/sprtzpp_mpi_scaling.py` measures MPI strong scaling (one OpenMP thread
per rank by default) of SpritzMet, Spritz particles, Spritz Gaussian and
SpritzFire inside an allocation, checks every N-rank product against the
1-rank one and, with `--gpu --cpu-reference`, every GPU product against the
CPU one. A two-node example (32 cores and 4 GPUs per node):

```bash
sbatch -p <gpu-partition> -N 2 --ntasks-per-node=32 --exclusive --gres=gpu:4 --wrap \
  "python tools/sprtzpp_mpi_scaling.py --sprtzpp build/sprtzpp/sprtzpp --ranks 1,2,4,8,16,32,64 --repeat 3"
```

GCC 8 toolchains with an HPC Open MPI module and conda NetCDF-C/HDF5 are
covered in `docs/sprtzpp.md` (Build and Install); measured results are in
`docs/mpi_scaling.md`.

## References

- Message Passing Interface Forum. (1994). MPI: A message-passing interface standard. International Journal of Supercomputer Applications, 8(3-4), 159-416.
- Gropp, W., Lusk, E., Doss, N., and Skjellum, A. (1996). A high-performance, portable implementation of the MPI message passing interface standard. Parallel Computing, 22(6), 789-828.
- Dagum, L., and Menon, R. (1998). OpenMP: an industry-standard API for shared-memory programming. IEEE Computational Science and Engineering, 5(1), 46-55.
- Nickolls, J., Buck, I., Garland, M., and Skadron, K. (2008). Scalable parallel programming with CUDA. Queue, 6(2), 40-53.
- Owens, J. D., Houston, M., Luebke, D., Green, S., Stone, J. E., and Phillips, J. C. (2008). GPU computing. Proceedings of the IEEE, 96(5), 879-899. https://doi.org/10.1109/JPROC.2008.917757
- Li, J., Liao, W.-k., Choudhary, A., Ross, R., Thakur, R., Gropp, W., Latham, R., Siegel, A., Gallagher, B., and Zingale, M. (2003). Parallel netCDF: A high-performance scientific I/O interface. Proceedings of the ACM/IEEE Supercomputing Conference.
- Wilson, G., Aruliah, D. A., Brown, C. T., Hong, N. P. C., Davis, M., Guy, R. T., Haddock, S. H. D., Huff, K. D., Mitchell, I. M., Plumbley, M. D., Waugh, B., White, E. P., and Wilson, P. (2014). Best practices for scientific computing. PLOS Biology, 12(1), e1001745. https://doi.org/10.1371/journal.pbio.1001745
- Sandve, G. K., Nekrutenko, A., Taylor, J., and Hovig, E. (2013). Ten simple rules for reproducible computational research. PLOS Computational Biology, 9(10), e1003285. https://doi.org/10.1371/journal.pcbi.1003285

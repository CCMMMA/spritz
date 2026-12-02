# Spritz Documentation Corpus

## Scientific Scope

This directory is the top-level documentation corpus for Spritz. It organizes clean-room atmospheric dispersion, meteorological downscaling, terrain preprocessing, wildfire front modeling, NetCDF-CF interchange, visualization, validation, and high-performance execution guidance as a reproducible scientific software record. The documents are descriptive and methodological; they do not assert regulatory equivalence without external validation.

## Reading Guide

Start with `architecture.md` for system boundaries, `numerical_model.md` for dispersion assumptions, `spritzwrf_spritzmet.md` for meteorological downscaling, `terrain.md` for geospatial preprocessing, and `validation.md` for verification expectations. `sprtzpp.md` documents the C++17 implementation (MPI/OpenMP/CUDA), its compatibility contract with the Python suite and the use-case benchmarks. `performance.md` reports measured performance and parallel scaling of both implementations, with images, schemas, and animations. `openmp_scaling.md` measures and explains the OpenMP strong scaling of the four C++ models on one node, before and after optimisation. `mpi_scaling.md` measures and explains the MPI strong scaling of the same models on up to 64 ranks over two cluster nodes, with and without GPUs. `wildfire_performance.md` covers use cases 06-11 (wildfire spread, smoke, FIRMS, GPU and backward attribution) with their products, fixes, and SpritzFire scaling. Operational users should then read `user_manual.md`, `getting_started.md`, and the use-case documentation.

## References

- Wilson, G., Aruliah, D. A., Brown, C. T., Hong, N. P. C., Davis, M., Guy, R. T., Haddock, S. H. D., Huff, K. D., Mitchell, I. M., Plumbley, M. D., Waugh, B., White, E. P., and Wilson, P. (2014). Best practices for scientific computing. PLOS Biology, 12(1), e1001745. https://doi.org/10.1371/journal.pbio.1001745
- Sandve, G. K., Nekrutenko, A., Taylor, J., and Hovig, E. (2013). Ten simple rules for reproducible computational research. PLOS Computational Biology, 9(10), e1003285. https://doi.org/10.1371/journal.pcbi.1003285
- Weil, J. C., Sykes, R. I., and Venkatram, A. (1992). Evaluating air-quality models: review and outlook. Journal of Applied Meteorology, 31(10), 1121-1145.

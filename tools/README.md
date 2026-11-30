# Tools

Miscellaneous developer and maintenance scripts live here when they are not part
of the installable `sprtz` package, documented examples, or public CLI.

| Tool | Purpose |
| --- | --- |
| `plotter.py` | Plot NetCDF-CF products of either implementation (see `docs/plotter.md`). |
| `sprtzpp_compare.py` | Compare Python and C++ (`sprtzpp`) products: dimensions, variables, dtypes, attributes and values (`--rtol`, `--atol`, `--json-report`). |
| `sprtzpp_terrain_inputs.py` | Write the DEM and land-cover rasters of a use-case grid to a NetCDF file read by `sprtzpp spritzmet-wrf --terrain-inputs`. |
| `sprtzpp_usecase_parity.sh` | Run use cases with Python and C++ (serial, OpenMP, MPI, CUDA), compare products and record `timings.csv` and `parity.csv`. |
| `sprtzpp_report.py` | `summary`: Markdown tables and timing chart from parity results; `diffmap`: Python/C++/difference maps of a NetCDF variable. |

None of these tools access the network. See `docs/sprtzpp.md`.

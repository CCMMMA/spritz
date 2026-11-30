
### Default product (zlib level 4, checkpoint every 6 frames)


**Apple M4 Max** (16 logical CPUs, macOS-26.6.2-arm64-arm-64bit-Mach-O)

| variant | ranks × workers | seconds | speed-up | parity |
|---|---|---:|---:|---|
| python serial | 1 × 1 | 6.66 | 1.00 | reference |
| python processes | 1 × 12 | 5.64 | 1.18 | ok |
| python threads | 1 × 12 | 6.18 | 1.08 | ok |
| python mpi-frames | 4 × 1 | 5.75 | 1.16 | ok |
| python mpi-rows | 4 × 1 | 6.29 | 1.06 | ok |
| cpp serial | 1 × 1 | 4.76 | 1.40 | ok |
| cpp openmp | 1 × 12 | 4.04 | 1.65 | ok |
| cpp mpi-frames | 4 × 1 | 4.13 | 1.61 | ok |
| cpp mpi-rows | 4 × 1 | 4.64 | 1.44 | ok |
| cpp hybrid | 4 × 3 | 4.00 | 1.66 | ok |

**rainbow (Ryzen 9 9900X)** (24 logical CPUs, Linux-6.17.0-29-generic-x86_64-with-glibc2.39)

| variant | ranks × workers | seconds | speed-up | parity |
|---|---|---:|---:|---|
| python serial | 1 × 1 | 5.82 | 1.00 | reference |
| python processes | 1 × 16 | 6.07 | 0.96 | ok |
| python threads | 1 × 16 | 5.30 | 1.10 | ok |
| python mpi-frames | 4 × 1 | 7.43 | 0.78 | ok |
| python mpi-rows | 4 × 1 | 7.58 | 0.77 | ok |
| cpp serial | 1 × 1 | 5.10 | 1.14 | ok |
| cpp openmp | 1 × 16 | 4.13 | 1.41 | ok |
| cpp mpi-frames | 4 × 1 | 6.36 | 0.92 | ok |
| cpp mpi-rows | 4 × 1 | 7.21 | 0.81 | ok |
| cpp hybrid | 4 × 4 | 6.27 | 0.93 | ok |

**sunbow (Ryzen 9 9900X)** (12 logical CPUs, Linux-7.0.0-43-generic-x86_64-with-glibc2.39)

| variant | ranks × workers | seconds | speed-up | parity |
|---|---|---:|---:|---|
| python serial | 1 × 1 | 5.84 | 1.00 | reference |
| python processes | 1 × 12 | 5.71 | 1.02 | ok |
| python threads | 1 × 12 | 5.32 | 1.10 | ok |
| python mpi-frames | 4 × 1 | 7.61 | 0.77 | ok |
| python mpi-rows | 4 × 1 | 7.56 | 0.77 | ok |
| cpp serial | 1 × 1 | 5.10 | 1.14 | ok |
| cpp openmp | 1 × 12 | 4.12 | 1.42 | ok |
| cpp mpi-frames | 4 × 1 | 6.54 | 0.89 | ok |
| cpp mpi-rows | 4 × 1 | 7.19 | 0.81 | ok |
| cpp hybrid | 4 × 3 | 6.23 | 0.94 | ok |

**E4 wn01 (2× Xeon Gold 5218)** (32 logical CPUs, Linux-4.18.0-553.104.1.el8_10.x86_64-x86_64-with-glibc2.28)

| variant | ranks × workers | seconds | speed-up | parity |
|---|---|---:|---:|---|
| python serial | 1 × 1 | 14.09 | 1.00 | reference |
| python processes | 1 × 16 | 10.56 | 1.33 | ok |
| python threads | 1 × 16 | 11.97 | 1.18 | ok |
| python mpi-frames | 4 × 1 | 11.19 | 1.26 | ok |
| python mpi-rows | 4 × 1 | 13.08 | 1.08 | ok |
| cpp serial | 1 × 1 | 9.82 | 1.44 | ok |
| cpp openmp | 1 × 16 | 7.97 | 1.77 | ok |
| cpp mpi-frames | 4 × 1 | 8.82 | 1.60 | ok |
| cpp mpi-rows | 4 × 1 | 10.41 | 1.35 | ok |
| cpp hybrid | 4 × 4 | 8.60 | 1.64 | ok |

### Compute-bound (400 mass-consistency iterations, deflate 0)


**Apple M4 Max** (16 logical CPUs, macOS-26.6.2-arm64-arm-64bit-Mach-O)

| variant | ranks × workers | seconds | speed-up | parity |
|---|---|---:|---:|---|
| python serial | 1 × 1 | 9.99 | 1.00 | reference |
| python processes | 1 × 12 | 2.49 | 4.00 | ok |
| python threads | 1 × 12 | 4.37 | 2.29 | ok |
| python mpi-frames | 4 × 1 | 3.76 | 2.66 | ok |
| python mpi-rows | 4 × 1 | 9.78 | 1.02 | ok |
| cpp serial | 1 × 1 | 4.37 | 2.28 | ok |
| cpp openmp | 1 × 12 | 0.81 | 12.26 | ok |
| cpp mpi-frames | 4 × 1 | 1.41 | 7.09 | ok |
| cpp mpi-rows | 4 × 1 | 4.25 | 2.35 | ok |
| cpp hybrid | 4 × 3 | 0.82 | 12.25 | ok |

**rainbow (Ryzen 9 9900X)** (24 logical CPUs, Linux-6.17.0-29-generic-x86_64-with-glibc2.39)

| variant | ranks × workers | seconds | speed-up | parity |
|---|---|---:|---:|---|
| python serial | 1 × 1 | 8.07 | 1.00 | reference |
| python processes | 1 × 16 | 3.54 | 2.28 | ok |
| python threads | 1 × 16 | 3.82 | 2.11 | ok |
| python mpi-frames | 4 × 1 | 5.75 | 1.40 | ok |
| python mpi-rows | 4 × 1 | 9.95 | 0.81 | ok |
| cpp serial | 1 × 1 | 7.35 | 1.10 | ok |
| cpp openmp | 1 × 16 | 1.72 | 4.68 | ok |
| cpp mpi-frames | 4 × 1 | 4.64 | 1.74 | ok |
| cpp mpi-rows | 4 × 1 | 9.48 | 0.85 | ok |
| cpp hybrid | 4 × 4 | 3.78 | 2.13 | ok |

**sunbow (Ryzen 9 9900X)** (12 logical CPUs, Linux-7.0.0-43-generic-x86_64-with-glibc2.39)

| variant | ranks × workers | seconds | speed-up | parity |
|---|---|---:|---:|---|
| python serial | 1 × 1 | 8.09 | 1.00 | reference |
| python processes | 1 × 12 | 3.19 | 2.54 | ok |
| python threads | 1 × 12 | 3.50 | 2.31 | ok |
| python mpi-frames | 4 × 1 | 5.93 | 1.37 | ok |
| python mpi-rows | 4 × 1 | 9.90 | 0.82 | ok |
| cpp serial | 1 × 1 | 7.30 | 1.11 | ok |
| cpp openmp | 1 × 12 | 1.61 | 5.02 | ok |
| cpp mpi-frames | 4 × 1 | 4.78 | 1.69 | ok |
| cpp mpi-rows | 4 × 1 | 9.45 | 0.86 | ok |
| cpp hybrid | 4 × 3 | 3.62 | 2.24 | ok |

**E4 wn01 (2× Xeon Gold 5218)** (32 logical CPUs, Linux-4.18.0-553.104.1.el8_10.x86_64-x86_64-with-glibc2.28)

| variant | ranks × workers | seconds | speed-up | parity |
|---|---|---:|---:|---|
| python serial | 1 × 1 | 27.36 | 1.00 | reference |
| python processes | 1 × 16 | 6.22 | 4.40 | ok |
| python threads | 1 × 16 | 10.67 | 2.56 | ok |
| python mpi-frames | 4 × 1 | 10.80 | 2.53 | ok |
| python mpi-rows | 4 × 1 | 27.75 | 0.99 | ok |
| cpp serial | 1 × 1 | 11.87 | 2.30 | ok |
| cpp openmp | 1 × 16 | 3.13 | 8.74 | ok |
| cpp mpi-frames | 4 × 1 | 4.68 | 5.85 | ok |
| cpp mpi-rows | 4 × 1 | 12.47 | 2.19 | ok |
| cpp hybrid | 4 × 4 | 3.24 | 8.44 | ok |

# Parallel Matrix Multiplication

CS450/550 Parallel Programming, Fall 2026, Northern Arizona University.

Shared-memory dense matrix multiplication in C with OpenMP. Ten kernels are
implemented so their performance can be compared on identical inputs through
an identical harness.

## Algorithms

| Key | Description |
| --- | --- |
| `naive-ijk` .. `naive-kji` | All six loop orderings of the textbook O(n^3) product |
| `tiled` | Cache-blocked, `collapse(2)` over the tile grid, i-k-j within a tile |
| `simd` | Same blocking, inner loop written with AVX2 FMA intrinsics |
| `strassen` | Recursive, 7 sub-products issued as OpenMP tasks |
| `openblas` | `cblas_sgemm` reference, for comparison |

## Building

```
make
```

Requires gcc with OpenMP, and a CPU supporting AVX2 and FMA.

### OpenBLAS is optional

The makefile probes for `cblas.h` and builds the `openblas` kernel only when it
is available. Without it the other nine kernels still build and run, and asking
for `openblas` prints a message saying how to enable it. To install:

```
sudo apt install libopenblas-dev
```

Force the behaviour either way with `make USE_OPENBLAS=1` or
`make USE_OPENBLAS=0`.

### Other build options

```
make DEBUG=true                            # -O0 -g
make OPTIMIZATION_LEVEL=3                  # override -O2
make CFLAGS_EXTRA=-DTILED_TILE_SIZE=32     # tile size for the blocked kernel
make CFLAGS_EXTRA=-DSTRASSEN_CUTOFF=128    # Strassen base-case threshold
make ARCH_FLAGS=                           # drop AVX2 (the simd kernel then fails to build)
```

## Running

```
./build/mat_mult_prog <algorithm> <size> <threads> [reps] [--verify]
```

Output is one CSV row:

```
algorithm,size,threads,reps,mean_s,best_s,gflops,max_abs_diff,rel_diff
```

Examples:

```
./build/mat_mult_prog naive-ikj 1024 8 5
./build/mat_mult_prog strassen 512 16 3 --verify
```

### Notes on measurement

Timing uses `omp_get_wtime()`, not `clock()`. `clock()` returns CPU time summed
across threads, so a correctly parallelized kernel appears to slow down as
threads are added.

Each run performs one untimed warm-up followed by `reps` timed repetitions, and
the product matrix is zeroed between them because the kernels accumulate with
`+=`. Input matrices use a fixed random seed, so a run can be reproduced
exactly.

`--verify` compares the result against a sequential `naive-ijk` reference and
reports the largest absolute and relative difference. This is a tolerance
check, not a test for equality: floating point addition is not associative, so
blocked, vectorized and recursive kernels legitimately differ in the low bits.
Expect roughly 1e-7 for most kernels and 1e-6 for Strassen.

## Reproducing the benchmark results

```
./scripts/benchmark.sh
```

Writes `results.csv` and `verification.csv`. Override the sweep with
environment variables:

```
SIZES="256 512 1024" THREADS="1 2 4 8" REPS=5 ./scripts/benchmark.sh
```

Run on an otherwise idle machine. Do **not** set `OMP_PROC_BIND`: OpenBLAS
spawns its own pthreads, which inherit the calling thread's CPU affinity mask,
so binding the OpenMP master pins the whole OpenBLAS thread pool onto one core
and its numbers come out roughly single-threaded.

## Packaging for submission

```
./scripts/package.sh <nau-username>
```

Runs `make clean`, then builds `CS550_project_<nau-username>.tar.gz`
containing a single top-level directory of that name with the source only, no
binaries or compiled output.

## Documentation

| Document | Covers |
| --- | --- |
| [docs/naive.md](docs/naive.md) | The six loop orderings, access classification, why `k`-outer parallelizes differently |
| [docs/tiled.md](docs/tiled.md) | Cache blocking, `collapse(2)`, tile sizing |
| [docs/simd.md](docs/simd.md) | AVX2 intrinsics, why vectorizing along `j` |
| [docs/strassen.md](docs/strassen.md) | The seven sub-products, recursion cutoff, task parallelism |
| [docs/benchmarking.md](docs/benchmarking.md) | Measurement methodology, verification, cache profiling |

## Layout

```
include/      headers, one per module
src/          implementation
  algorithms/ the kernels
scripts/      benchmark sweep and submission packaging
docs/         algorithm notes
```

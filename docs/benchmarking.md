# Benchmarking and Verification

How performance is measured in this project, and two mistakes that produced
convincing but wrong numbers before they were caught.

## Running a sweep

```sh
./scripts/benchmark.sh
SIZES="256 512 1024" THREADS="1 2 4 8" REPS=5 ./scripts/benchmark.sh
```

Writes `results.csv` and `verification.csv`. Columns:

```
algorithm,size,threads,reps,mean_s,best_s,gflops,max_abs_diff,rel_diff
```

A single run is the same program:

```sh
./build/mat_mult_prog <algorithm> <size> <threads> [reps] [--verify]
```

## Timing

Elapsed time comes from `omp_get_wtime()`.

**Do not use `clock()`.** It returns processor time summed over every thread,
not elapsed wall-clock time. A correctly parallelized kernel measured with
`clock()` reports roughly `threads` times its true duration, so it appears to
get *slower* as threads are added. This is the failure mode that is hardest to
catch, because the wrong answer is plausible: it reads as a parallelization
bug rather than an instrument bug. Every measurement taken before this was
fixed had to be thrown away.

## Repetitions

Each configuration runs one untimed warm-up followed by `reps` timed
iterations, and the best is reported. The warm-up pays for first-touch page
faults and thread-team creation, neither of which belongs in a steady-state
measurement.

The product matrix is zeroed between repetitions. The kernels accumulate with
`+=`, so without this, repetition 2 sums on top of repetition 1 and produces
both wrong results and wrong timings.

Input matrices are filled from a fixed seed, so any run can be reproduced
exactly.

## Do not set OMP_PROC_BIND

Binding OpenMP threads to cores reduces variance for the kernels in this
project, but it silently breaks the OpenBLAS comparison.

OpenBLAS spawns its own pthreads, which inherit the CPU affinity mask of the
thread that called into the library. With `OMP_PROC_BIND=true` the OpenMP
master is pinned to one core, so the entire OpenBLAS thread pool lands on that
same core. The symptom is a perfectly flat scaling curve: on the hardware in
the report, 46 GFLOP/s at one thread and 45 at sixteen.

`benchmark.sh` therefore sets `OPENBLAS_NUM_THREADS` per run and the
documentation says not to bind. With that corrected, OpenBLAS reaches
102 GFLOP/s.

The related trap: `openblas_set_num_threads()` is called from inside the
kernel, but it does not reliably resize a thread pool that already exists. The
environment variable is what actually takes effect.

## Verification

```sh
./build/mat_mult_prog strassen 512 8 1 --verify
```

The result is compared against a sequential `naive-ijk` reference on the same
input. Two numbers are reported: the largest absolute difference, and that
difference relative to the largest element of the reference.

**This is a tolerance check, not a test for equality.** Floating point addition
is not associative, so any kernel that changes the order of accumulation will
differ from the reference in the low bits, and every blocked, vectorized and
recursive kernel here does. Asserting bitwise equality would report failures
for correct code.

Expected magnitudes with single-precision elements:

| Kernel | Relative difference |
|---|---|
| `naive-ijk`, `naive-jik` | exactly 0 (same accumulation order) |
| other orderings, `tiled`, `simd`, `openblas` | around 1e-7 |
| `strassen` | around 1e-6 |

Strassen's larger error is expected. Its error bound is norm-wise rather than
element-wise, which is the documented trade for the reduced operation count.

A result that changes with thread count is a different matter, and would
indicate a race. None of the kernels here do.

## Cache profiling

`perf` generally does not work under WSL2, since hardware performance counters
are not virtualized into the guest. Cachegrind simulates instead and works
anywhere:

```sh
valgrind --tool=cachegrind --cache-sim=yes \
  --D1=49152,12,64 --LL=1310720,20,64 \
  ./build/mat_mult_prog naive-ikj 512 1 1
```

Two details matter. Set the problem size large enough that the working set
exceeds cache, or every ordering reports the same compulsory misses and the
run tells you nothing. And set `--LL` to the **L2** size rather than the L3:
Cachegrind models only two levels, so pointing the second at a last-level
cache big enough to hold the whole problem hides the effect. Modelling the
L1-to-L2 boundary is what exposes the differences loop ordering causes.

Note also that Cachegrind does not model the hardware prefetcher. It counts
whether a line is resident, not whether the processor had already started
fetching it, so two access patterns can report similar miss counts and still
run at noticeably different speeds.

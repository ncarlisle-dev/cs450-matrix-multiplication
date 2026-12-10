# Strassen's Algorithm

Implementation: [`src/algorithms/strassen.c`](../src/algorithms/strassen.c),
interface: [`include/algorithms/strassen.h`](../include/algorithms/strassen.h).

## Usage

```sh
make
./build/mat_mult_prog strassen <size> <num_threads>
# or
make run ALGO=strassen MAT_SIZE=1024 NUM_THREADS=4
```

Tuning knobs (compile-time):

| Macro                 | Default | Meaning                                                    |
|-----------------------|---------|------------------------------------------------------------|
| `STRASSEN_CUTOFF`     | 64      | Block size at or below which the naive kernel is used      |
| `STRASSEN_TASK_DEPTH` | 2       | Recursion depth up to which sub-products are OpenMP tasks  |

To change them, pass `CFLAGS_EXTRA` on the command line:

```sh
make clean && make CFLAGS_EXTRA=-DSTRASSEN_CUTOFF=128
```

Use `CFLAGS_EXTRA`, not `CFLAGS`. Setting `CFLAGS` directly replaces the
makefile's own flags, including `-Iinclude` and `-fopenmp`. Run `make clean`
first, because the makefile does not track flag changes.

## The algorithm

Split each n×n matrix into four n/2 × n/2 quadrants:

```
| C11 C12 |   | A11 A12 |   | B11 B12 |
| C21 C22 | = | A21 A22 | × | B21 B22 |
```

Block multiplication done the usual way needs **8** half-size products. Strassen
(1969) needs only **7**, at the cost of extra additions:

```
M1 = (A11 + A22)(B11 + B22)
M2 = (A21 + A22) B11
M3 = A11 (B12 − B22)
M4 = A22 (B21 − B11)
M5 = (A11 + A12) B22
M6 = (A21 − A11)(B11 + B12)
M7 = (A12 − A22)(B21 + B22)

C11 = M1 + M4 − M5 + M7
C12 = M3 + M5
C21 = M2 + M4
C22 = M1 − M2 + M3 + M6
```

Each Mi is computed recursively. This gives the recurrence
T(n) = 7·T(n/2) + Θ(n²), so **T(n) = Θ(n^log₂7) ≈ Θ(n^2.807)**, compared with Θ(n³)
for the naive algorithm.

## Implementation notes

### Contiguous buffers and zero-copy quadrants
`mat_t` stores a matrix as an array of row pointers. That layout makes
sub-matrix views awkward, so `mat_mult_strassen` first copies both inputs into
flat row-major buffers. All internal routines then take a `(pointer, stride)`
pair, where the stride is the number of elements between the starts of two
consecutive rows. A quadrant is just an offset pointer
(`A12 = A + half`, `A21 = A + half * a_stride`) and splitting copies nothing.

### Arbitrary sizes (padding)
The recursion needs an even size at every level above the cutoff. Instead of
padding to the next power of two, the size is padded to the smallest
`ceil(n / 2^k) · 2^k` such that `ceil(n / 2^k) ≤ STRASSEN_CUTOFF`. For example,
n = 1000 pads to 1008, not 1024. Padding is with zeros, which doesn't change the
top-left n×n block of the product. That block is copied back into `product`.

### Base case
Below the cutoff, Strassen's extra additions and temporary allocations cost more
than the multiplication they save. The base case is the cache-friendly **ikj**
naive kernel, which streams along rows of B and C. In practice the useful
cutoff is somewhere around 32–128. Benchmark it on your machine.

### Temporaries
Each recursive call allocates one `7·half²` buffer for M1..M7. Each product
allocates its own `half²` scratch buffers for any operand that is a sum or difference
(for example, `A11 + A22`). Operands that are a plain quadrant (such as `B11` in
M2) are passed directly with no copy. Each product owns its temporaries, so
products can run concurrently. Peak extra memory is O(n²).

### Parallelism (OpenMP)
When `num_threads > 1`, the top-level call runs inside
`#pragma omp parallel` + `#pragma omp single`. Each of the seven products is
spawned with `#pragma omp task if(depth < STRASSEN_TASK_DEPTH)`, followed by
`#pragma omp taskwait` before the combine step. With the default depth of 2,
this creates up to 7 + 49 tasks. Deeper calls run inline to avoid task
overhead. Every product is computed with the same sequence of floating-point
operations, whichever thread runs it. So the result is bit-identical for any
thread count.

With `num_threads == 1`, no parallel region is created and the task pragmas
execute inline.

> Note: `main.c` times with `clock()`, which measures *CPU time* summed over all
> threads, not wall-clock time. To see a multithreaded speedup, switch the timer
> to `omp_get_wtime()`.

### Semantics vs. the naive algorithms
The naive kernels *accumulate* into `product` (`+=`) and rely on it being zeroed
by `mat_create`. `mat_mult_strassen` *overwrites* `product`. The two behave the
same for a freshly created product matrix.

## Numerical accuracy
Strassen is less numerically stable than the naive algorithm. The extra
additions and subtractions amplify rounding error, and the error grows with
recursion depth. With 32-bit `float` elements, expect small relative
differences from the naive result (larger for big n or a small cutoff). Compare
results with a tolerance, not with exact equality.

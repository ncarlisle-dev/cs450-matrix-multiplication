# Cache-Blocked Multiplication

Implementation: [`src/algorithms/tiled.c`](../src/algorithms/tiled.c),
interface: [`include/algorithms/tiled.h`](../include/algorithms/tiled.h).

## Usage

```sh
./build/mat_mult_prog tiled <size> <num_threads> [reps] [--verify]
make CFLAGS_EXTRA=-DTILED_TILE_SIZE=32    # change the tile size
```

| Macro              | Default | Meaning                          |
|--------------------|---------|----------------------------------|
| `TILED_TILE_SIZE`  | 64      | Edge length of a square tile     |

## The idea

An unblocked multiply streams whole rows and columns, so by the time a value
is needed again it has usually been evicted. Blocking restructures the loops so
that the innermost work operates on a tile small enough to stay resident, which
converts capacity misses into reuse.

The loop nest becomes six deep: three loops over tiles, three within a tile.

```
for ii in steps of TILE          # tile row of C
  for jj in steps of TILE        # tile column of C
    for kk in steps of TILE      # tile of the shared dimension
      for i, k, j within the tile
        C[i][j] += A[i][k] * B[k][j]
```

Within a tile the loops run in `i`-`k`-`j` order, which is the best of the six
orderings (see [naive.md](naive.md)).

## Parallelization

```c
#pragma omp parallel for collapse(2) schedule(static) num_threads(num_threads)
for (ii = 0; ii < size; ii += tile)
  for (jj = 0; jj < size; jj += tile)
```

Two things are going on.

`collapse(2)` fuses the `ii` and `jj` loops into a single iteration space, so
the scheduler sees `(n/tile)^2` units of work rather than `n/tile`. At
n = 1024 with a tile of 64 that is 256 units instead of 16, which matters once
the thread count approaches the smaller number.

The `kk` loop stays *inside* the parallel region. Each `(ii, jj)` pair owns a
distinct tile of `C`, so no two threads ever write the same element and the
kernel needs no synchronization. Moving `kk` outward would break that, since
different `kk` values accumulate into the same tile.

Tile edges are clamped with `_min`, so sizes that are not multiples of the tile
work without padding.

## What to expect

Blocking helps, but not dramatically, and not uniformly. Measurements in the
report show roughly 6 to 17 percent over the best unblocked ordering
sequentially, with the margin narrowing as `n` grows. A sweep of tile sizes
from 32 to 256 at n = 1024 moved throughput by under 10 percent with no
monotonic trend, which is within run-to-run variance on that machine.

The reason the gain is modest is that `i`-`k`-`j` already streams well. Tiling
pays most when the baseline has poor locality, and the baseline here does not.

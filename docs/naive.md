# The Six Loop Orderings

Implementation: [`src/algorithms/naive.c`](../src/algorithms/naive.c),
interface: [`include/algorithms/naive.h`](../include/algorithms/naive.h).

## Usage

```sh
./build/mat_mult_prog naive-ikj <size> <num_threads> [reps] [--verify]
```

Keys: `naive-ijk`, `naive-ikj`, `naive-jik`, `naive-jki`, `naive-kij`,
`naive-kji`.

## Why six

All six permutations compute the identical result with the identical number of
floating point operations. They exist in this project because the order in
which the loops are nested changes how the three matrices are walked through
memory, and that turns out to matter more than almost anything else we measured.

## Access classification

C stores 2-D arrays in row-major order, so the last subscript varies fastest.
For

```
C[i][j] += A[i][k] * B[k][j]
```

only the **innermost** loop index affects locality, and each access falls into
one of three categories:

| Innermost index appears | Classification | Cost |
|---|---|---|
| not at all | constant | held in a register |
| in the last subscript | sequential | one miss per 16 floats |
| in the first subscript | strided | up to one miss per element |

Applying that rule to all six:

| Order | Inner | `C[i][j]` | `A[i][k]` | `B[k][j]` |
|---|---|---|---|---|
| i-k-j | `j` | sequential | constant | sequential |
| k-i-j | `j` | sequential | constant | sequential |
| i-j-k | `k` | constant | sequential | strided |
| j-i-k | `k` | constant | sequential | strided |
| j-k-i | `i` | strided | strided | constant |
| k-j-i | `i` | strided | strided | constant |

The two orderings with `j` innermost have no strided access at all and are the
fastest. The two with `i` innermost stride two of the three matrices and are
the slowest. On the hardware in the report this spread is a factor of 6.3 in
throughput, from a change that alters no arithmetic.

## Parallelization is not uniform

Every value of `k` contributes to the same element `C[i][j]`, so `k` is the
**accumulation dimension**. Distributing a `k` loop across threads would have
several threads perform a read-modify-write on one address concurrently, which
is a race.

Four of the orderings have `i` or `j` outermost and parallelize their outer
loop directly, since each thread then owns a disjoint set of rows or columns of
`C`:

```c
#pragma omp parallel for schedule(static) num_threads(num_threads)
for (i = 0; i < size; i++)
    ...
```

The two with `k` outermost cannot. They open one parallel region outside the
`k` loop and distribute the second loop inside it, so the thread team is
created once instead of once per value of `k`:

```c
#pragma omp parallel num_threads(num_threads)
{
    for (k = 0; k < size; k++)
    {
        #pragma omp for schedule(static)
        for (i = 0; i < size; i++)
            ...
    }
}
```

The implicit barrier at the end of each `omp for` separates successive values
of `k`. This is correct, but it costs a barrier per iteration of the serial
loop, and `naive-kji` scales badly as a direct result: its speedup peaks around
six threads and then falls.

## A note on loop counters

Each counter is declared in its own `for` statement, which makes it private to
every thread automatically. Only the counter of the loop attached to the pragma
would be private by default; any counter declared outside the region must be
listed explicitly in `private()`. Declaring them in place is doing real work
here, not just following style.

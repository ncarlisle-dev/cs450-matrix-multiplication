# Vectorized Multiplication

Implementation: [`src/algorithms/simd.c`](../src/algorithms/simd.c),
interface: [`include/algorithms/simd.h`](../include/algorithms/simd.h).

## Usage

```sh
./build/mat_mult_prog simd <size> <num_threads> [reps] [--verify]
make CFLAGS_EXTRA=-DSIMD_TILE_SIZE=128
```

| Macro            | Default | Meaning                      |
|------------------|---------|------------------------------|
| `SIMD_TILE_SIZE` | 64      | Edge length of a square tile |

**Requires AVX2 and FMA.** The makefile sets `-mavx2 -mfma` through
`ARCH_FLAGS`; stock x86-64 compilation does not enable those instruction sets
and this file will not build without them. On a machine without AVX2, build
with `make ARCH_FLAGS=` and expect this kernel to fail to compile.

## The idea

This kernel keeps the blocking structure of [tiled.md](tiled.md) and replaces
the innermost scalar loop with explicit vector intrinsics. An AVX2 register is
256 bits wide, so it holds 8 floats or 4 doubles, and a fused multiply-add
performs the multiply and the accumulate as a single instruction.

For each `(i, k)` pair inside a tile:

```c
a_vec = _mm256_set1_ps(A[i][k]);          /* broadcast the scalar      */
b_vec = _mm256_loadu_ps(&B[k][j]);        /* 8 consecutive B elements  */
c_vec = _mm256_loadu_ps(&C[i][j]);        /* 8 consecutive C elements  */
c_vec = _mm256_fmadd_ps(a_vec, b_vec, c_vec);
_mm256_storeu_ps(&C[i][j], c_vec);
```

A scalar tail handles tile widths that are not multiples of the vector width.

The helper picks the right intrinsic family from `sizeof(mat_element_t)`.
Because that is a compile-time constant, the branch is resolved during
compilation and the unused half is removed, so switching the element type
between `float` and `double` needs no edit here.

## Why the broadcast

Vectorizing along `j` is what makes the loads contiguous. `B[k][j..j+7]` and
`C[i][j..j+7]` are both unit-stride, so a single load instruction fetches each.
`A[i][k]` does not vary with `j`, so it is broadcast into all eight lanes once
and reused across the whole vector operation. Any ordering that vectorized
along `i` or `k` instead would need gather instructions and would lose most of
the benefit.

## What to expect

This is the largest single win among the hand-written kernels. On the hardware
in the report it reaches roughly 4x the best scalar kernel and about two thirds
of OpenBLAS at sixteen threads, from around a hundred lines of C.

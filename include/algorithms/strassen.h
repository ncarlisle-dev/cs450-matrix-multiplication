#pragma once
#include <matrix.h>

/**
 * Below this sub-matrix size, the recursion stops and a plain O(n^3)
 * multiplication (ikj loop order) is used instead. Strassen trades one
 * multiplication for many additions and temporary buffers, so on small blocks
 * it is slower than the naive kernel. Override at compile time with
 * `-DSTRASSEN_CUTOFF=<n>`.
 */
#ifndef STRASSEN_CUTOFF
#define STRASSEN_CUTOFF 64
#endif

/**
 * Recursion depth up to which the seven sub-products are spawned as OpenMP
 * tasks when `num_threads > 1`. Depth 2 gives 7 + 49 tasks, enough to keep a
 * typical core count busy without flooding the runtime with tiny tasks.
 */
#ifndef STRASSEN_TASK_DEPTH
#define STRASSEN_TASK_DEPTH 2
#endif

/**
 * Computes `product = mat1 * mat2` with Strassen's algorithm.
 *
 * Works for any square size n: the inputs are copied into zero-padded,
 * contiguous buffers whose size halves cleanly down to the cutoff, and the
 * result is copied back. `product` is overwritten, not accumulated into.
 *
 * With `num_threads > 1`, the seven recursive products at the top
 * `STRASSEN_TASK_DEPTH` levels run in parallel as OpenMP tasks.
 *
 * See docs/strassen.md for the algorithm and design notes.
 */
void mat_mult_strassen(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
);

#pragma once
#include <matrix.h>
#include <algorithms/algorithms.h>

typedef struct
{
    mat_size_t     mat_size;
    mma_t          mult_algo;
    unsigned short num_threads;
    unsigned short reps;      /* timed repetitions, default 1 */
    int            verify;    /* non-zero when --verify was passed */
} cmdline_args_t;

/**
 * Usage: mat_mult_prog <algorithm> <size> <threads> [reps] [--verify]
 *
 * Returns NULL on success, or a message describing the problem.
 */
const char* cmdline_get_args(
    const int argc,
    const char* const argv[],
    cmdline_args_t* const args
);

/** Printable name of an algorithm, for CSV output. */
const char* cmdline_algo_name(const mma_t algo);

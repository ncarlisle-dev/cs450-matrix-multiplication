#include <stdlib.h>
#include <stdio.h>
#include <omp.h>

#include <matrix.h>
#include <algorithms/algorithms.h>
#include <cmdline.h>

/*
 * Timing uses omp_get_wtime(), not clock().
 *
 * clock() reports CPU time summed over every thread, so a correctly
 * parallelized kernel appears to take roughly `threads` times longer than it
 * really does and looks slower than the sequential version. Any speedup
 * measured with clock() is meaningless.
 */

/* Fixed seed so a run can be reproduced exactly. */
#define RNG_SEED 20261210u

/* A matrix multiply performs 2*n^3 floating point operations. */
static double gflops_for(const mat_size_t size, const double seconds)
{
    const double n = (double)size;
    if (seconds <= 0.0)
        return 0.0;
    return (2.0 * n * n * n) / (seconds * 1.0e9);
}

int main(int argc, char* argv[])
{
    cmdline_args_t args;
    const char* const msg = cmdline_get_args(
        argc,
        (const char* const * const)argv,
        &args
    );

    if (msg != NULL)
    {
        fprintf(stderr, "%s\n", msg);
        return 1;
    }

    srand(RNG_SEED);

    mat_t* mat1    = mat_create(args.mat_size);
    mat_t* mat2    = mat_create(args.mat_size);
    mat_t* product = mat_create(args.mat_size);

    mat_randomize(mat1);
    mat_randomize(mat2);

    /*
     * Correctness check against a sequential naive-ijk reference.
     *
     * This is a TOLERANCE check, not an equality check. Floating point
     * addition is not associative, so any kernel that changes the order of
     * accumulation (blocked, vectorized, or Strassen) legitimately differs in
     * the low bits. The difference is reported rather than judged.
     */
    mat_element_t max_abs_diff = (mat_element_t)0;
    mat_element_t rel_diff     = (mat_element_t)0;

    if (args.verify)
    {
        mat_t* reference = mat_create(args.mat_size);

        mat_zero(reference);
        mat_mult(mat1, mat2, reference, MMA_NAIVE_IJK, 1);

        mat_zero(product);
        mat_mult(mat1, mat2, product, args.mult_algo, args.num_threads);

        max_abs_diff = mat_max_abs_diff(reference, product);

        const mat_element_t scale = mat_max_abs(reference);
        if (scale > (mat_element_t)0)
            rel_diff = max_abs_diff / scale;

        mat_delete(&reference);
    }

    /* Untimed warm-up: pays for first-touch page faults and thread creation. */
    mat_zero(product);
    mat_mult(mat1, mat2, product, args.mult_algo, args.num_threads);

    double total_seconds = 0.0;
    double best_seconds  = 0.0;

    for (unsigned short rep = 0; rep < args.reps; rep++)
    {
        /* The kernels accumulate with +=, so clear the product each time. */
        mat_zero(product);

        const double start_time = omp_get_wtime();
        mat_mult(mat1, mat2, product, args.mult_algo, args.num_threads);
        const double elapsed = omp_get_wtime() - start_time;

        total_seconds += elapsed;

        if (rep == 0 || elapsed < best_seconds)
            best_seconds = elapsed;
    }

    const double mean_seconds = total_seconds / (double)args.reps;

    /* CSV row; header is written by scripts/benchmark.sh */
    printf(
        "%s,%u,%u,%u,%.6f,%.6f,%.3f,%.6g,%.6g\n",
        cmdline_algo_name(args.mult_algo),
        (unsigned)args.mat_size,
        (unsigned)args.num_threads,
        (unsigned)args.reps,
        mean_seconds,
        best_seconds,
        gflops_for(args.mat_size, best_seconds),
        (double)max_abs_diff,
        (double)rel_diff
    );

    mat_delete(&mat1);
    mat_delete(&mat2);
    mat_delete(&product);

    return 0;
}

#include <algorithms/algorithms.h>
#include <algorithms/naive.h>
#include <algorithms/strassen.h>
#include <algorithms/simd.h>
#include <algorithms/tiled.h>
#ifndef USE_OPENBLAS
#define USE_OPENBLAS 0
#endif

#if USE_OPENBLAS
#include <cblas.h>
#endif
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#if !USE_OPENBLAS

/*
 * Built without libopenblas. The entry stays in the table so the algorithm
 * enum and the lookup tables keep the same shape; asking for it reports why.
 */
static void mat_mult_openblas(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    (void)mat1; (void)mat2; (void)product; (void)num_threads;
    fprintf(stderr,
        "openblas: not built in. Install libopenblas-dev and rebuild "
        "with 'make USE_OPENBLAS=1'.\n");
    abort();
}

#else

static void mat_mult_openblas(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const int n = mat1->size;
    const size_t row_bytes = (size_t)n * sizeof(mat_element_t);
    const size_t total_bytes = (size_t)n * row_bytes;

    mat_element_t* a = (mat_element_t*)malloc(total_bytes);
    mat_element_t* b = (mat_element_t*)malloc(total_bytes);
    mat_element_t* c = (mat_element_t*)malloc(total_bytes);

    for (int i = 0; i < n; i++)
    {
        memcpy(a + (size_t)i * n, mat1->data[i], row_bytes);
        memcpy(b + (size_t)i * n, mat2->data[i], row_bytes);
    }

    openblas_set_num_threads(num_threads);

    cblas_sgemm(
        CblasRowMajor, CblasNoTrans, CblasNoTrans,
        n, n, n,
        1.0f,
        a, n,
        b, n,
        0.0f,
        c, n
    );

    for (int i = 0; i < n; i++)
        memcpy(product->data[i], c + (size_t)i * n, row_bytes);

    free(a);
    free(b);
    free(c);
}

#endif /* USE_OPENBLAS */

static const mma_callback_t _MMA_CALLBACK_MAP[NUM_MMAS] = {
    [MMA_NAIVE_IJK] = mat_mult_naive_ijk,
    [MMA_NAIVE_IKJ] = mat_mult_naive_ikj,
    [MMA_NAIVE_JIK] = mat_mult_naive_jik,
    [MMA_NAIVE_JKI] = mat_mult_naive_jki,
    [MMA_NAIVE_KIJ] = mat_mult_naive_kij,
    [MMA_NAIVE_KJI] = mat_mult_naive_kji,
    [MMA_STRASSEN]  = mat_mult_strassen,
    [MMA_SIMD]      = mat_mult_simd,
    [MMA_OPENBLAS] = mat_mult_openblas,
    [MMA_TILED]    = mat_mult_tiled,
};

void mat_mult(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const mma_t algorithm,
    const unsigned short num_threads
)
{
    assert(algorithm != MMA_INVALID && algorithm != NUM_MMAS);
    assert(mat1->size == mat2->size);
    assert(mat1->size == product->size);

    _MMA_CALLBACK_MAP[algorithm](mat1, mat2, product, num_threads);
}

#include <algorithms/naive.h>

/*
 * All six loop orderings of the textbook O(n^3) product, parallelized with
 * OpenMP.
 *
 * Which loop may be parallelized is not a free choice. In
 *
 *     C[i][j] += A[i][k] * B[k][j]
 *
 * every value of k contributes to the SAME element C[i][j], so k is the
 * accumulation dimension. Splitting a k loop across threads makes several
 * threads read-modify-write one element concurrently, which is a race.
 *
 *   - i-outer and j-outer orderings parallelize the outer loop. Each thread
 *     then owns a distinct set of rows (or columns) of C and no two threads
 *     ever touch the same element.
 *
 *   - k-outer orderings (kij, kji) cannot. They open one parallel region
 *     outside the k loop and distribute the SECOND loop instead, so the team
 *     is created once rather than once per value of k.
 *
 * Loop counters are declared in their for-statements, which makes them
 * private to each thread automatically. Only the counter of the loop attached
 * to the pragma would be private by default, so declaring the inner ones in
 * place is doing real work here, not just style.
 */

void mat_mult_naive_ijk(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const mat_size_t size = mat1->size;

    #pragma omp parallel for schedule(static) num_threads(num_threads)
    for (mat_size_t i = 0; i < size; i++)
        for (mat_size_t j = 0; j < size; j++)
            for (mat_size_t k = 0; k < size; k++)
                (product->data)[i][j] += (
                    (mat1->data)[i][k] * (mat2->data)[k][j]
                );
}

void mat_mult_naive_ikj(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const mat_size_t size = mat1->size;

    #pragma omp parallel for schedule(static) num_threads(num_threads)
    for (mat_size_t i = 0; i < size; i++)
        for (mat_size_t k = 0; k < size; k++)
            for (mat_size_t j = 0; j < size; j++)
                (product->data)[i][j] += (
                    (mat1->data)[i][k] * (mat2->data)[k][j]
                );
}

void mat_mult_naive_jik(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const mat_size_t size = mat1->size;

    #pragma omp parallel for schedule(static) num_threads(num_threads)
    for (mat_size_t j = 0; j < size; j++)
        for (mat_size_t i = 0; i < size; i++)
            for (mat_size_t k = 0; k < size; k++)
                (product->data)[i][j] += (
                    (mat1->data)[i][k] * (mat2->data)[k][j]
                );
}

void mat_mult_naive_jki(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const mat_size_t size = mat1->size;

    #pragma omp parallel for schedule(static) num_threads(num_threads)
    for (mat_size_t j = 0; j < size; j++)
        for (mat_size_t k = 0; k < size; k++)
            for (mat_size_t i = 0; i < size; i++)
                (product->data)[i][j] += (
                    (mat1->data)[i][k] * (mat2->data)[k][j]
                );
}

/*
 * k is outermost here, so it stays serial. The parallel region is opened once
 * outside it and the i loop is distributed, which costs one team creation
 * instead of `size` of them. The implicit barrier at the end of each `omp for`
 * separates successive values of k.
 */
void mat_mult_naive_kij(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const mat_size_t size = mat1->size;

    #pragma omp parallel num_threads(num_threads)
    {
        for (mat_size_t k = 0; k < size; k++)
        {
            #pragma omp for schedule(static)
            for (mat_size_t i = 0; i < size; i++)
                for (mat_size_t j = 0; j < size; j++)
                    (product->data)[i][j] += (
                        (mat1->data)[i][k] * (mat2->data)[k][j]
                    );
        }
    }
}

void mat_mult_naive_kji(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const mat_size_t size = mat1->size;

    #pragma omp parallel num_threads(num_threads)
    {
        for (mat_size_t k = 0; k < size; k++)
        {
            #pragma omp for schedule(static)
            for (mat_size_t j = 0; j < size; j++)
                for (mat_size_t i = 0; i < size; i++)
                    (product->data)[i][j] += (
                        (mat1->data)[i][k] * (mat2->data)[k][j]
                    );
        }
    }
}

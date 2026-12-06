#include <algorithms/tiled.h>

static inline unsigned int _min(const unsigned int a, const unsigned int b)
{
    return a < b ? a : b;
}

void mat_mult_tiled(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const unsigned int size = mat1->size;
    const unsigned int tile = TILED_TILE_SIZE;

    mat_element_t* const* const A = mat1->data;
    mat_element_t* const* const B = mat2->data;
    mat_element_t* const* const C = product->data;

    /* each (ii, jj) tile of C belongs to one thread */
    #pragma omp parallel for collapse(2) schedule(static) num_threads(num_threads)
    for (unsigned int ii = 0; ii < size; ii += tile)
    {
        for (unsigned int jj = 0; jj < size; jj += tile)
        {
            const unsigned int i_end = _min(ii + tile, size);
            const unsigned int j_end = _min(jj + tile, size);

            for (unsigned int kk = 0; kk < size; kk += tile)
            {
                const unsigned int k_end = _min(kk + tile, size);

                for (unsigned int i = ii; i < i_end; i++)
                {
                    mat_element_t* const restrict c_row = C[i];

                    for (unsigned int k = kk; k < k_end; k++)
                    {
                        const mat_element_t                 a     = A[i][k];
                        const mat_element_t* const restrict b_row = B[k];

                        for (unsigned int j = jj; j < j_end; j++)
                            c_row[j] += a * b_row[j];
                    }
                }
            }
        }
    }
}

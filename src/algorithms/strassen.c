#include <algorithms/strassen.h>

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>

/*
 * All internal routines work on flat, row-major buffers described by a
 * (pointer, stride) pair, where the stride is the number of elements between
 * the starts of two consecutive rows. A quadrant of a matrix is just an offset
 * pointer that keeps its parent's stride, so splitting copies nothing.
 *
 * Names in the recursive step follow the textbook formulation (see
 * docs/strassen.md): quadrants are A11..A22, B11..B22, C11..C22, and the seven
 * sub-products are M1..M7.
 */

/* Strassen splits each multiplication into this many half-size products. */
#define NUM_PRODUCTS 7

static mat_element_t* _alloc_elements(const size_t count)
{
    mat_element_t* buffer = (mat_element_t*)malloc(count * sizeof(mat_element_t));
    if (buffer == NULL)
    {
        fprintf(stderr, "strassen: out of memory\n");
        abort();
    }
    return buffer;
}

/* C = A + B, all size x size. */
static void _add_blocks(
    const size_t size,
    const mat_element_t* A, const size_t a_stride,
    const mat_element_t* B, const size_t b_stride,
    mat_element_t* C, const size_t c_stride
)
{
    for (size_t row = 0; row < size; row++)
        for (size_t col = 0; col < size; col++)
            C[row * c_stride + col] =
                A[row * a_stride + col] + B[row * b_stride + col];
}

/* C = A - B, all size x size. */
static void _subtract_blocks(
    const size_t size,
    const mat_element_t* A, const size_t a_stride,
    const mat_element_t* B, const size_t b_stride,
    mat_element_t* C, const size_t c_stride
)
{
    for (size_t row = 0; row < size; row++)
        for (size_t col = 0; col < size; col++)
            C[row * c_stride + col] =
                A[row * a_stride + col] - B[row * b_stride + col];
}

/* C = A * B with the cache-friendly ikj loop order. Used as the base case. */
static void _mult_base_case(
    const size_t size,
    const mat_element_t* A, const size_t a_stride,
    const mat_element_t* B, const size_t b_stride,
    mat_element_t* C, const size_t c_stride
)
{
    for (size_t i = 0; i < size; i++)
    {
        mat_element_t* c_row = C + i * c_stride;
        memset(c_row, 0, size * sizeof(mat_element_t));

        for (size_t k = 0; k < size; k++)
        {
            const mat_element_t a_ik = A[i * a_stride + k];
            const mat_element_t* b_row = B + k * b_stride;
            for (size_t j = 0; j < size; j++)
                c_row[j] += a_ik * b_row[j];
        }
    }
}

static void _strassen_recursive(
    size_t size,
    const mat_element_t* A, size_t a_stride,
    const mat_element_t* B, size_t b_stride,
    mat_element_t* C, size_t c_stride,
    int depth
);

/* How an operand's two quadrants are combined. */
typedef enum
{
    _OPERAND_SINGLE,    /* just `first`          */
    _OPERAND_SUM,       /* first + second        */
    _OPERAND_DIFFERENCE /* first - second        */
} _operand_kind_t;

/*
 * One side of one of the seven products: either a single quadrant, or the
 * sum/difference of two quadrants of the same matrix.
 */
typedef struct
{
    _operand_kind_t      kind;
    const mat_element_t* first;
    const mat_element_t* second; /* unused when kind == _OPERAND_SINGLE */
    size_t               stride;
} _operand_t;

/*
 * Returns a block holding the operand's value. A single quadrant is returned
 * as-is (no copy); a sum/difference is computed into `scratch`. The returned
 * block's stride is written to `out_stride`.
 */
static const mat_element_t* _materialize_operand(
    const size_t half,
    const _operand_t* operand,
    mat_element_t* scratch,
    size_t* out_stride
)
{
    switch (operand->kind)
    {
    case _OPERAND_SUM:
        _add_blocks(half, operand->first, operand->stride,
                    operand->second, operand->stride, scratch, half);
        break;
    case _OPERAND_DIFFERENCE:
        _subtract_blocks(half, operand->first, operand->stride,
                         operand->second, operand->stride, scratch, half);
        break;
    case _OPERAND_SINGLE:
    default:
        *out_stride = operand->stride;
        return operand->first;
    }

    *out_stride = half;
    return scratch;
}

/* result = left * right, materializing either side first if needed. */
static void _compute_product(
    const size_t half,
    const _operand_t left,
    const _operand_t right,
    mat_element_t* result,
    const int depth
)
{
    const int left_needs_scratch  = (left.kind  != _OPERAND_SINGLE);
    const int right_needs_scratch = (right.kind != _OPERAND_SINGLE);

    mat_element_t* left_scratch  = left_needs_scratch  ? _alloc_elements(half * half) : NULL;
    mat_element_t* right_scratch = right_needs_scratch ? _alloc_elements(half * half) : NULL;

    size_t left_stride, right_stride;
    const mat_element_t* left_block  = _materialize_operand(half, &left,  left_scratch,  &left_stride);
    const mat_element_t* right_block = _materialize_operand(half, &right, right_scratch, &right_stride);

    _strassen_recursive(
        half,
        left_block,  left_stride,
        right_block, right_stride,
        result, half,
        depth + 1
    );

    free(left_scratch);
    free(right_scratch);
}

/*
 * C = A * B for size x size blocks. `size` must be <= STRASSEN_CUTOFF or even
 * at every level of the recursion; mat_mult_strassen pads the input to
 * guarantee this.
 */
static void _strassen_recursive(
    const size_t size,
    const mat_element_t* A, const size_t a_stride,
    const mat_element_t* B, const size_t b_stride,
    mat_element_t* C, const size_t c_stride,
    const int depth
)
{
    if (size <= STRASSEN_CUTOFF)
    {
        _mult_base_case(size, A, a_stride, B, b_stride, C, c_stride);
        return;
    }

    assert(size % 2 == 0);
    const size_t half = size / 2;

    /* quadrants (views into the parent, no copies) */
    const mat_element_t *A11 = A, *A12 = A + half;
    const mat_element_t *A21 = A + half * a_stride, *A22 = A21 + half;
    const mat_element_t *B11 = B, *B12 = B + half;
    const mat_element_t *B21 = B + half * b_stride, *B22 = B21 + half;
    mat_element_t       *C11 = C, *C12 = C + half;
    mat_element_t       *C21 = C + half * c_stride, *C22 = C21 + half;

#define A_QUAD(x)     ((_operand_t){ _OPERAND_SINGLE,     (x), NULL, a_stride })
#define A_SUM(x, y)   ((_operand_t){ _OPERAND_SUM,        (x), (y),  a_stride })
#define A_DIFF(x, y)  ((_operand_t){ _OPERAND_DIFFERENCE, (x), (y),  a_stride })
#define B_QUAD(x)     ((_operand_t){ _OPERAND_SINGLE,     (x), NULL, b_stride })
#define B_SUM(x, y)   ((_operand_t){ _OPERAND_SUM,        (x), (y),  b_stride })
#define B_DIFF(x, y)  ((_operand_t){ _OPERAND_DIFFERENCE, (x), (y),  b_stride })

    /* Mi = left_operands[i] * right_operands[i] */
    const _operand_t left_operands[NUM_PRODUCTS] = {
        A_SUM(A11, A22),   /* M1 = (A11 + A22)(B11 + B22) */
        A_SUM(A21, A22),   /* M2 = (A21 + A22) B11        */
        A_QUAD(A11),       /* M3 = A11 (B12 - B22)        */
        A_QUAD(A22),       /* M4 = A22 (B21 - B11)        */
        A_SUM(A11, A12),   /* M5 = (A11 + A12) B22        */
        A_DIFF(A21, A11),  /* M6 = (A21 - A11)(B11 + B12) */
        A_DIFF(A12, A22),  /* M7 = (A12 - A22)(B21 + B22) */
    };
    const _operand_t right_operands[NUM_PRODUCTS] = {
        B_SUM(B11, B22),
        B_QUAD(B11),
        B_DIFF(B12, B22),
        B_DIFF(B21, B11),
        B_QUAD(B22),
        B_SUM(B11, B12),
        B_SUM(B21, B22),
    };

#undef A_QUAD
#undef A_SUM
#undef A_DIFF
#undef B_QUAD
#undef B_SUM
#undef B_DIFF

    /* M1..M7 stored back to back, each half x half */
    const size_t block_elements = half * half;
    mat_element_t* products = _alloc_elements(NUM_PRODUCTS * block_elements);

    for (int product_index = 0; product_index < NUM_PRODUCTS; product_index++)
    {
        /* Outside a parallel region (num_threads == 1) this runs inline. */
        #pragma omp task if(depth < STRASSEN_TASK_DEPTH) \
            firstprivate(product_index) shared(left_operands, right_operands, products)
        _compute_product(
            half,
            left_operands[product_index],
            right_operands[product_index],
            products + (size_t)product_index * block_elements,
            depth
        );
    }
    #pragma omp taskwait

    const mat_element_t *M1 = products + 0 * block_elements;
    const mat_element_t *M2 = products + 1 * block_elements;
    const mat_element_t *M3 = products + 2 * block_elements;
    const mat_element_t *M4 = products + 3 * block_elements;
    const mat_element_t *M5 = products + 4 * block_elements;
    const mat_element_t *M6 = products + 5 * block_elements;
    const mat_element_t *M7 = products + 6 * block_elements;

    /* combine:
     *   C11 = M1 + M4 - M5 + M7
     *   C12 = M3 + M5
     *   C21 = M2 + M4
     *   C22 = M1 - M2 + M3 + M6
     */
    for (size_t row = 0; row < half; row++)
    {
        for (size_t col = 0; col < half; col++)
        {
            const size_t m_index = row * half + col;      /* index into M1..M7 */
            const size_t c_index = row * c_stride + col;  /* index into C quadrants */

            C11[c_index] = M1[m_index] + M4[m_index] - M5[m_index] + M7[m_index];
            C12[c_index] = M3[m_index] + M5[m_index];
            C21[c_index] = M2[m_index] + M4[m_index];
            C22[c_index] = M1[m_index] - M2[m_index] + M3[m_index] + M6[m_index];
        }
    }

    free(products);
}

/*
 * Smallest size >= `size` that can be halved repeatedly until it is at most
 * STRASSEN_CUTOFF: ceil(size / 2^k) * 2^k for the smallest such k. This pads
 * far less than rounding up to the next power of two (e.g. 1000 -> 1008, not
 * 1024).
 */
static size_t _get_padded_size(const size_t size)
{
    size_t num_halvings = 0;
    size_t base_size    = size;

    while (base_size > STRASSEN_CUTOFF)
    {
        base_size = (base_size + 1) / 2;
        num_halvings++;
    }

    return base_size << num_halvings;
}

void mat_mult_strassen(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const size_t size        = mat1->size;
    const size_t padded_size = _get_padded_size(size);
    const size_t row_bytes   = size * sizeof(mat_element_t);

    /* copy into zero-padded contiguous buffers */
    mat_element_t* padded_a = (mat_element_t*)calloc(padded_size * padded_size, sizeof(mat_element_t));
    mat_element_t* padded_b = (mat_element_t*)calloc(padded_size * padded_size, sizeof(mat_element_t));
    mat_element_t* padded_c = _alloc_elements(padded_size * padded_size);
    if (padded_a == NULL || padded_b == NULL)
    {
        fprintf(stderr, "strassen: out of memory\n");
        abort();
    }

    for (size_t row = 0; row < size; row++)
    {
        memcpy(padded_a + row * padded_size, mat1->data[row], row_bytes);
        memcpy(padded_b + row * padded_size, mat2->data[row], row_bytes);
    }

    if (num_threads > 1)
    {
        #pragma omp parallel num_threads(num_threads)
        #pragma omp single
        _strassen_recursive(
            padded_size,
            padded_a, padded_size,
            padded_b, padded_size,
            padded_c, padded_size,
            0
        );
    }
    else
    {
        _strassen_recursive(
            padded_size,
            padded_a, padded_size,
            padded_b, padded_size,
            padded_c, padded_size,
            0
        );
    }

    for (size_t row = 0; row < size; row++)
        memcpy(product->data[row], padded_c + row * padded_size, row_bytes);

    free(padded_a);
    free(padded_b);
    free(padded_c);
}

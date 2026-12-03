#include <algorithms/strassen.h>

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>

/*
 * All internal routines work on flat, row-major float buffers addressed as
 * (pointer, leading dimension). A quadrant of a matrix is just an offset
 * pointer with the parent's leading dimension, so splitting costs nothing.
 */

typedef mat_element_t elem_t;

static elem_t* _alloc(const size_t count)
{
    elem_t* buf = (elem_t*)malloc(count * sizeof(elem_t));
    if (buf == NULL)
    {
        fprintf(stderr, "strassen: out of memory\n");
        abort();
    }
    return buf;
}

/* C = A + B, all n x n. */
static void _add(
    const size_t n,
    const elem_t* A, const size_t lda,
    const elem_t* B, const size_t ldb,
    elem_t* C, const size_t ldc
)
{
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            C[i * ldc + j] = A[i * lda + j] + B[i * ldb + j];
}

/* C = A - B, all n x n. */
static void _sub(
    const size_t n,
    const elem_t* A, const size_t lda,
    const elem_t* B, const size_t ldb,
    elem_t* C, const size_t ldc
)
{
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            C[i * ldc + j] = A[i * lda + j] - B[i * ldb + j];
}

/* C = A * B with the cache-friendly ikj loop order. Used as the base case. */
static void _naive(
    const size_t n,
    const elem_t* A, const size_t lda,
    const elem_t* B, const size_t ldb,
    elem_t* C, const size_t ldc
)
{
    for (size_t i = 0; i < n; i++)
    {
        elem_t* c_row = C + i * ldc;
        memset(c_row, 0, n * sizeof(elem_t));

        for (size_t k = 0; k < n; k++)
        {
            const elem_t a = A[i * lda + k];
            const elem_t* b_row = B + k * ldb;
            for (size_t j = 0; j < n; j++)
                c_row[j] += a * b_row[j];
        }
    }
}

static void _strassen(
    size_t n,
    const elem_t* A, size_t lda,
    const elem_t* B, size_t ldb,
    elem_t* C, size_t ldc,
    int depth
);

/*
 * Operand of one of the seven products: either a single quadrant X, or the
 * sum/difference X op Y of two quadrants.
 */
typedef struct
{
    const elem_t* x;
    const elem_t* y;  /* NULL when the operand is just x */
    int           sign; /* +1: x + y, -1: x - y */
    size_t        ld;
} _operand_t;

/*
 * Materializes an operand into `tmp` if it is a sum/difference; otherwise
 * returns the quadrant directly so no copy is made.
 */
static const elem_t* _resolve(
    const size_t h,
    const _operand_t* op,
    elem_t* tmp,
    size_t* ld_out
)
{
    if (op->y == NULL)
    {
        *ld_out = op->ld;
        return op->x;
    }

    if (op->sign > 0)
        _add(h, op->x, op->ld, op->y, op->ld, tmp, h);
    else
        _sub(h, op->x, op->ld, op->y, op->ld, tmp, h);

    *ld_out = h;
    return tmp;
}

/* M = left * right, where each side may need materializing first. */
static void _product(
    const size_t h,
    const _operand_t left,
    const _operand_t right,
    elem_t* M,
    const int depth
)
{
    elem_t* tl = left.y  ? _alloc(h * h) : NULL;
    elem_t* tr = right.y ? _alloc(h * h) : NULL;

    size_t ldl, ldr;
    const elem_t* L = _resolve(h, &left,  tl, &ldl);
    const elem_t* R = _resolve(h, &right, tr, &ldr);

    _strassen(h, L, ldl, R, ldr, M, h, depth + 1);

    free(tl);
    free(tr);
}

/*
 * C = A * B for n x n blocks. n must be <= STRASSEN_CUTOFF or even at every
 * level of the recursion; mat_mult_strassen pads the input to guarantee this.
 */
static void _strassen(
    const size_t n,
    const elem_t* A, const size_t lda,
    const elem_t* B, const size_t ldb,
    elem_t* C, const size_t ldc,
    const int depth
)
{
    if (n <= STRASSEN_CUTOFF)
    {
        _naive(n, A, lda, B, ldb, C, ldc);
        return;
    }

    assert(n % 2 == 0);
    const size_t h = n / 2;

    /* quadrants (views, no copies) */
    const elem_t *A11 = A, *A12 = A + h, *A21 = A + h * lda, *A22 = A21 + h;
    const elem_t *B11 = B, *B12 = B + h, *B21 = B + h * ldb, *B22 = B21 + h;
    elem_t       *C11 = C, *C12 = C + h, *C21 = C + h * ldc, *C22 = C21 + h;

#define QA(x)       ((_operand_t){ (x), NULL, 0, lda })
#define QB(x)       ((_operand_t){ (x), NULL, 0, ldb })
#define SUMA(x, y)  ((_operand_t){ (x), (y), +1, lda })
#define DIFA(x, y)  ((_operand_t){ (x), (y), -1, lda })
#define SUMB(x, y)  ((_operand_t){ (x), (y), +1, ldb })
#define DIFB(x, y)  ((_operand_t){ (x), (y), -1, ldb })

    const _operand_t left[7] = {
        SUMA(A11, A22),  /* M1 = (A11 + A22)(B11 + B22) */
        SUMA(A21, A22),  /* M2 = (A21 + A22) B11        */
        QA(A11),         /* M3 = A11 (B12 - B22)        */
        QA(A22),         /* M4 = A22 (B21 - B11)        */
        SUMA(A11, A12),  /* M5 = (A11 + A12) B22        */
        DIFA(A21, A11),  /* M6 = (A21 - A11)(B11 + B12) */
        DIFA(A12, A22),  /* M7 = (A12 - A22)(B21 + B22) */
    };
    const _operand_t right[7] = {
        SUMB(B11, B22),
        QB(B11),
        DIFB(B12, B22),
        DIFB(B21, B11),
        QB(B22),
        SUMB(B11, B12),
        SUMB(B21, B22),
    };

#undef QA
#undef QB
#undef SUMA
#undef DIFA
#undef SUMB
#undef DIFB

    /* M1..M7 stored back to back, each h x h */
    elem_t* M = _alloc(7 * h * h);

    for (int p = 0; p < 7; p++)
    {
        /* Outside a parallel region (num_threads == 1) this runs inline. */
        #pragma omp task if(depth < STRASSEN_TASK_DEPTH) \
            firstprivate(p) shared(left, right, M)
        _product(h, left[p], right[p], M + (size_t)p * h * h, depth);
    }
    #pragma omp taskwait

    const elem_t *M1 = M,             *M2 = M + 1 * h * h,
                 *M3 = M + 2 * h * h, *M4 = M + 3 * h * h,
                 *M5 = M + 4 * h * h, *M6 = M + 5 * h * h,
                 *M7 = M + 6 * h * h;

    /* combine:
     *   C11 = M1 + M4 - M5 + M7
     *   C12 = M3 + M5
     *   C21 = M2 + M4
     *   C22 = M1 - M2 + M3 + M6
     */
    for (size_t i = 0; i < h; i++)
    {
        for (size_t j = 0; j < h; j++)
        {
            const size_t k = i * h + j;
            C11[i * ldc + j] = M1[k] + M4[k] - M5[k] + M7[k];
            C12[i * ldc + j] = M3[k] + M5[k];
            C21[i * ldc + j] = M2[k] + M4[k];
            C22[i * ldc + j] = M1[k] - M2[k] + M3[k] + M6[k];
        }
    }

    free(M);
}

/*
 * Smallest size >= n that can be halved repeatedly until it is at most
 * STRASSEN_CUTOFF: ceil(n / 2^k) * 2^k for the smallest such k. This pads far
 * less than rounding up to the next power of two (e.g. 1000 -> 1008, not 1024).
 */
static size_t _padded_size(const size_t n)
{
    size_t levels = 0;
    size_t block  = n;

    while (block > STRASSEN_CUTOFF)
    {
        block = (block + 1) / 2;
        levels++;
    }

    return block << levels;
}

void mat_mult_strassen(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
)
{
    const size_t n = mat1->size;
    const size_t p = _padded_size(n);

    /* copy into zero-padded contiguous buffers */
    elem_t* A = (elem_t*)calloc(p * p, sizeof(elem_t));
    elem_t* B = (elem_t*)calloc(p * p, sizeof(elem_t));
    elem_t* C = _alloc(p * p);
    if (A == NULL || B == NULL)
    {
        fprintf(stderr, "strassen: out of memory\n");
        abort();
    }

    for (size_t i = 0; i < n; i++)
    {
        memcpy(A + i * p, mat1->data[i], n * sizeof(elem_t));
        memcpy(B + i * p, mat2->data[i], n * sizeof(elem_t));
    }

    if (num_threads > 1)
    {
        #pragma omp parallel num_threads(num_threads)
        #pragma omp single
        _strassen(p, A, p, B, p, C, p, 0);
    }
    else
    {
        _strassen(p, A, p, B, p, C, p, 0);
    }

    for (size_t i = 0; i < n; i++)
        memcpy(product->data[i], C + i * p, n * sizeof(elem_t));

    free(A);
    free(B);
    free(C);
}

#pragma once

typedef unsigned short mat_size_t;
typedef float mat_element_t;

typedef struct
{
    mat_size_t size;
    mat_element_t** data;
} mat_t;

mat_t* mat_create(const mat_size_t size);
void mat_delete(mat_t** const mat);
void mat_print(const mat_t* const mat);
void mat_randomize(const mat_t* const mat);

/**
 * Sets every element to zero.
 *
 * The kernels accumulate with `+=`, so the product matrix must be cleared
 * before each run. Without this, repetition 2 sums on top of repetition 1.
 */
void mat_zero(const mat_t* const mat);

/** Largest absolute difference between two matrices of equal size. */
mat_element_t mat_max_abs_diff(
    const mat_t* const mat1,
    const mat_t* const mat2
);

/** Largest absolute value in a matrix, for scaling a difference. */
mat_element_t mat_max_abs(const mat_t* const mat);

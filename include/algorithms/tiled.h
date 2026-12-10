#pragma once
#include <matrix.h>

/* Override at compile time, e.g. -DTILED_TILE_SIZE=32 */
#ifndef TILED_TILE_SIZE
#define TILED_TILE_SIZE 64
#endif

void mat_mult_tiled(
    const mat_t* const mat1,
    const mat_t* const mat2,
    const mat_t* const product,
    const unsigned short num_threads
);

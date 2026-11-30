#include <limits.h>
#include "external.c"

static size_t tile_for(float x, float y, int tiles_per_axis, int width)
{
    return (size_t)((int)y / width) * tiles_per_axis + (int)x / width;
}

static float grid_coordinate(double x, int m)
{
    float a = (float)x;
    return a < (float)m ? a : 0.0f;
}

/* Packed tile input and periodic guard cells for the UCLA kernel. */
static int dep_external(const problem_t *P, double *rho)
{
    if (P->dim != 2) return NOT_IMPL;
    const int width = 32, m = P->m, stride = m + 1;
    const int axis = (m + width - 1) / width, tiles = axis * axis;
    if (P->np > INT_MAX / 2) return 1;
    int *counts = calloc((size_t)tiles, sizeof *counts);
    if (!counts) return 1;
    int capacity = 0;
    for (long p = 0; p < P->np; p++) {
        float x = grid_coordinate(P->x[p], m), y = grid_coordinate(P->y[p], m);
        int count = ++counts[tile_for(x, y, axis, width)];
        if (count > capacity) capacity = count;
    }
    if (capacity > INT_MAX / (2 * tiles)) { free(counts); return 1; }
    float *packed = malloc(2 * (size_t)tiles * capacity * sizeof *packed);
    float *grid = calloc((size_t)stride * stride, sizeof *grid);
    if (!packed || !grid) { free(counts); free(packed); free(grid); return 1; }
    memset(counts, 0, (size_t)tiles * sizeof *counts);
    for (long p = 0; p < P->np; p++) {
        float x = grid_coordinate(P->x[p], m), y = grid_coordinate(P->y[p], m);
        size_t tile = tile_for(x, y, axis, width);
        size_t i = 2 * (tile * capacity + counts[tile]++);
        packed[i] = x;
        packed[i + 1] = y;
    }

    cgppost2l(packed, grid, counts, 1.0f, capacity, 2, width, width,
              stride, stride, axis, tiles);

    #pragma omp parallel for default(none) shared(m, stride, rho, grid)
    for (int x = 0; x < m; x++) {
        for (int y = 0; y < m; y++) {
            double sum = grid[(size_t)y * stride + x];
            if (x == 0) sum += grid[(size_t)y * stride + m];
            if (y == 0) sum += grid[(size_t)m * stride + x];
            if (x == 0 && y == 0) sum += grid[(size_t)m * stride + m];
            rho[(size_t)x * m + y] += sum;
        }
    }
    free(counts);
    free(packed);
    free(grid);
    return 0;
}

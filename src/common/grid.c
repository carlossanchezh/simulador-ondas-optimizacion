#include "grid.h"

// Inicializa las dimensiones y el espaciado de la malla
int grid_init(Grid *grid, int nx, int ny, int nz, double dx, double dy, double dz) {

    // Comprueba que los parámetros sean válidos
    if (grid == NULL || nx <= 0 || ny <= 0 || nz <= 0 || dx <= 0.0 || dy <= 0.0 || dz <= 0.0) {
        return 0;
    }

    grid->nx = nx;
    grid->ny = ny;
    grid->nz = nz;

    grid->dx = dx;
    grid->dy = dy;
    grid->dz = dz;

    return 1;
}

// Calcula el número total de puntos de la malla
size_t grid_size(const Grid *grid) {

    if (grid == NULL) {
        return 0;
    }

    return (size_t) grid->nx * grid->ny * grid->nz;
}

// Convierte coordenadas 3D en un índice
size_t grid_index(const Grid *grid, int x, int y, int z) {

    if (grid == NULL) {
        return 0;
    }

    return (size_t) x + (size_t) y * grid->nx + (size_t) z * grid->nx * grid->ny;
}
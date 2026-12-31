#include "simulation.h"

#include <stdlib.h>
#include <string.h>

// Tamaño de los bloques
#ifndef BLOCK_X
#define BLOCK_X 256
#endif

#ifndef BLOCK_Y
#define BLOCK_Y 32
#endif

#ifndef BLOCK_Z
#define BLOCK_Z 32
#endif

// Alineacion de los campos de presion igual al tamaño de una linea cache
#define CACHE_LINE 64

// Sustituye un campo de presion por una copia alineada a linea de cache
static int align_field(double **field, size_t size) {
    // Calcular el tamaño necesario como multiplo de la alineacion
    size_t bytes = size * sizeof(double);
    size_t aligned_bytes = (bytes + CACHE_LINE - 1) / CACHE_LINE * CACHE_LINE;

    double *aligned = aligned_alloc(CACHE_LINE, aligned_bytes);
    if (aligned == NULL) {
        return 0;
    }
    memcpy(aligned, *field, bytes);
    free(*field);
    *field = aligned;

    return 1;
}

// Calcula la presion de un punto en el siguiente instante temporal
static void update_point(const Grid *grid, const double *restrict velocity, const double *restrict previous, const double *restrict current, double *restrict next, size_t index, double dt2){
    // Distancia en memoria entre puntos vecinos en Y y en Z
    size_t sy = (size_t) grid->nx;
    size_t sz = (size_t) grid->nx * grid->ny;

    // Cuadrado de los espaciamientos
    double dx2 = grid->dx * grid->dx;
    double dy2 = grid->dy * grid->dy;
    double dz2 = grid->dz * grid->dz;

    // Calcular las derivadas segundas mediante diferencias finitas de cuarto orden
    double d2p_dx2 = (-current[index + 2] + 16.0 * current[index + 1] - 30.0 * current[index] + 16.0 * current[index - 1] - current[index - 2]) / (12.0 * dx2);
    double d2p_dy2 = (-current[index + 2 * sy] + 16.0 * current[index + sy] - 30.0 * current[index] + 16.0 * current[index - sy] - current[index - 2 * sy]) / (12.0 * dy2);
    double d2p_dz2 = (-current[index + 2 * sz] + 16.0 * current[index + sz] - 30.0 * current[index] + 16.0 * current[index - sz] - current[index - 2 * sz]) / (12.0 * dz2);

    // calcular el laplaciano de la presion
    double laplacian = d2p_dx2 + d2p_dy2 + d2p_dz2;

    // Calcular la presion en el siguiente instante temporal
    next[index] = 2.0 * current[index] - previous[index] + velocity[index] * velocity[index] * dt2 * laplacian;
}

// Actualiza los puntos consecutivos de una fila mediante Loop Unrolling
static void update_row(const Grid *grid, const double *restrict velocity, const double *restrict previous, const double *restrict current, double *restrict next, size_t first, size_t last, double dt2) {
    size_t index = first;

    // Procesar cuatro puntos en cada iteracion
    for (; index + 4 <= last; index += 4) {
        update_point(grid, velocity, previous, current, next, index, dt2);
        update_point(grid, velocity, previous, current, next, index + 1, dt2);
        update_point(grid, velocity, previous, current, next, index + 2, dt2);
        update_point(grid, velocity, previous, current, next, index + 3, dt2);
    }

    // Procesar los puntos restantes
    for (; index < last; index++) {
        update_point(grid, velocity, previous, current, next, index, dt2);
    }
}

// Ejecuta la simulación de propagación de ondas durante nt pasos temporales
int simulate(const Grid *grid, const Model *model, const Source *source, Wave *wave, int nt, double dt) {
    // Comprobar los datos necesarios para ejecutar la simulacion
    if (grid == NULL || model == NULL || source == NULL || wave == NULL || model->velocity == NULL || wave->previous == NULL || wave->current == NULL || wave->next == NULL || nt <= 0 || dt <= 0.0) {
        return 0;
    }

    // Alinear los campos de presion a 64 bytes
    size_t size = grid_size(grid);

    if (!align_field(&wave->previous, size) || !align_field(&wave->current, size) || !align_field(&wave->next, size)) {
        return 0;
    }

    // Cuadrado del paso temporal
    double dt2 = dt * dt;

    // Obtener el índice de la posición de la fuente en la malla
    size_t source_index = grid_index(grid, source->x, source->y, source->z);

    // Recorrer los pasos temporales de la simulacion
    for (int n = 0; n < nt; n++) {
        // Calcular el instante temporal actual
        double time = n * dt;

        // Calcular el valor de la fuente en el instante actual
        double source_value = source_ricker(source, time);

        // Recorrer los bloques espaciales mediante Tiling en Z
        for (int zb = 2; zb < grid->nz - 2; zb += BLOCK_Z) {
            int z_end = zb + BLOCK_Z;
            if (z_end > grid->nz - 2) {
                z_end = grid->nz - 2;
            }

            // Recorrer los bloques espaciales mediante Tiling en Y
            for (int yb = 2; yb < grid->ny - 2; yb += BLOCK_Y) {
                int y_end = yb + BLOCK_Y;
                if (y_end > grid->ny - 2) {
                    y_end = grid->ny - 2;
                }

                // Recorrer los bloques espaciales mediante Tiling en X
                for (int xb = 2; xb < grid->nx - 2; xb += BLOCK_X) {
                    int x_end = xb + BLOCK_X;
                    if (x_end > grid->nx - 2) {
                        x_end = grid->nx - 2;
                    }

                    // Recorrer las filas del bloque
                    for (int z = zb; z < z_end; z++) {
                        for (int y = yb; y < y_end; y++) {
                            // Actualizar los puntos de la fila mediante Loop Unrolling
                            size_t row = grid_index(grid, 0, y, z);
                            update_row(grid, model->velocity, wave->previous, wave->current, wave->next, row + xb, row + x_end, dt2);
                        }
                    }
                }
            }
        }
        // Aplicar la fuente en su posición
        wave->next[source_index] += dt2 * source_value;

        // Actualizar los campos de presion
        double *temp = wave->previous;
        wave->previous = wave->current;
        wave->current = wave->next;
        wave->next = temp;
    }
    return 1;
}
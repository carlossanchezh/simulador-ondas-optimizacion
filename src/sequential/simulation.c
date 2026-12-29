#include "simulation.h"

//Valores constantes del stencil durante toda la simulacion
typedef struct{
    // distancia en memoria entre puntos vecinos en Y y en Z
    size_t stride_y;
    size_t stride_z;

    // Coefeicientes de  las derivadas espaciales
    double coef_x;
    double coef_y;
    double coef_z;

    // Cuadrado del paso temporal
    double dt2;
} Stencil;

// Calcula la presion de un punto en el siguiente instante temporal
static inline void update_point(const Stencil *stencil, const double *restrict velocity, const double *restrict previous, const double *restrict current, double *restrict next, size_t index) {
    const size_t sy = stencil->stride_y;
    const size_t sz = stencil->stride_z;

    // Derivadas segundas mediante diferencias finitas de cuarto orden
    double d2p_dx2 = (-current[index + 2] + 16.0 * current[index + 1] - 30.0 * current[index] + 16.0 * current[index - 1] - current[index - 2]) * stencil->coef_x;
    double d2p_dy2 = (-current[index + 2 * sy] + 16.0 * current[index + sy] - 30.0 * current[index] + 16.0 * current[index - sy] - current[index - 2 * sy]) * stencil->coef_y;
    double d2p_dz2 = (-current[index + 2 * sz] + 16.0 * current[index + sz] - 30.0 * current[index] + 16.0 * current[index - sz] - current[index - 2 * sz]) * stencil->coef_z;

    double laplacian = d2p_dx2 + d2p_dy2 + d2p_dz2;

    next[index] = 2.0 * current[index] - previous[index] + velocity[index] * velocity[index] * stencil->dt2 * laplacian;
}

// Actualiza los puntos consecutivos de una fila, desde first hasta last (sin incluirlo)
static void update_row(const Stencil *stencil, const double *restrict velocity, const double *restrict previous, const double *restrict current, double *restrict next, size_t first, size_t last) {
    // TODO: Aplicar loop unrolling para procesar varios puntos de la malla en cada iteracion
    for (size_t index = first; index < last; index++) {
        update_point(stencil, velocity, previous, current, next, index);
    }
}

// Ejecuta la simulación de propagación de ondas durante nt pasos temporales
int simulate(const Grid *grid, const Model *model, const Source *source, Wave *wave, int nt, double dt) {

    // Comprobar los datos necesarios para ejecutar la simulacion
    if (grid == NULL || model == NULL || source == NULL || wave == NULL || model->velocity == NULL || wave->previous == NULL || wave->current == NULL || wave->next == NULL ||nt <= 0 || dt <= 0.0) {
        return 0;
    }

    // Calcular una sola vez los valores que no cambian durante la simulacion
    const Stencil stencil = {
        .stride_y = (size_t) grid->nx,
        .stride_z = (size_t) grid->nx * grid->ny,
        .coef_x = 1.0 / (12.0 * grid->dx * grid->dx),
        .coef_y = 1.0 / (12.0 * grid->dy * grid->dy),
        .coef_z = 1.0 / (12.0 * grid->dz * grid->dz),
        .dt2 = dt * dt
    };

    // Obtener el indice de la posicion de la fuente de la malla
    const size_t source_index = grid_index(grid, source->x, source->y, source->z);

    // TODO: Aplicar temporal tiling para procesar varios pasos temporales mediante bloques.

    // Recorrer los pasos temporales de la simulacion
    for (int n = 0; n < nt; n++) {
        // TODO: Aplicar spatial tiling para dividir el recorrido de la malla en bloques tridimensionales.

        // Recorrer los puntos interiores de la malla
        for (int z = 2; z < grid->nz - 2; z++) {

            for (int y = 2; y < grid->ny - 2; y++) {
                size_t row = grid_index(grid, 0, y, z);
                update_row(&stencil, model->velocity, wave->previous, wave->current, wave->next, row + 2, row + grid->nx -2);
            }
        }

        //Aplicar la fuente en su posición, fuera de los bucles espaciales
        wave->next[source_index] += stencil.dt2 * source_ricker(source, n * dt);

        // Actualizar los campos de presion
        double *temp = wave->previous;
        wave->previous = wave->current;
        wave->current = wave->next;
        wave->next = temp;
    }

    return 1;
}
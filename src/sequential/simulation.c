#include "simulation.h"
#include <stdlib.h>
#include <string.h>
// Tamaño de los bloques en cada dimension
#ifndef BLOCK_X
#define BLOCK_X 256
#endif

#ifndef BLOCK_Y
#define BLOCK_Y 32
#endif

#ifndef BLOCK_Z
#define BLOCK_Z 32
#endif

// Numero de pasos temporales de cada bloque
#ifndef BLOCK_T
#define BLOCK_T 4
#endif

// Alineacion de los campos de presion igual al tamaño de una linea cache
#define CACHE_LINE 64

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

static inline int min_int(int a, int b){
    return a < b ? a : b;
}

static inline int max_int(int a, int b){
    return a > b ? a : b;
}

// Sustituye un campo de presion por una copia alineada a linea de cache
static int align_field(double **field, size_t size){
    // calculamos tamaño multiplo de la alineacion para usar alligned_alloc
    size_t bytes = size * sizeof(double);
    size_t aligned_bytes = (bytes + CACHE_LINE - 1) / CACHE_LINE * CACHE_LINE;

    double *aligned = aligned_alloc(CACHE_LINE, aligned_bytes);
    if(aligned == NULL){
        return 0;
    }
    memcpy(aligned, *field, bytes);
    free(*field);
    *field = aligned;

    return 1;
}

// Calcula la presion de un punto en el siguiente instante temporal
// Al entrar next contiene la presion del instante anterior que se sobrescribe con la del siguiente
static inline void update_point(const Stencil *stencil, const double *restrict velocity, const double *restrict current, double *restrict next, size_t index) {
    const size_t sy = stencil->stride_y;
    const size_t sz = stencil->stride_z;

    // Derivadas segundas mediante diferencias finitas de cuarto orden
    double d2p_dx2 = (-current[index + 2] + 16.0 * current[index + 1] - 30.0 * current[index] + 16.0 * current[index - 1] - current[index - 2]) * stencil->coef_x;
    double d2p_dy2 = (-current[index + 2 * sy] + 16.0 * current[index + sy] - 30.0 * current[index] + 16.0 * current[index - sy] - current[index - 2 * sy]) * stencil->coef_y;
    double d2p_dz2 = (-current[index + 2 * sz] + 16.0 * current[index + sz] - 30.0 * current[index] + 16.0 * current[index - sz] - current[index - 2 * sz]) * stencil->coef_z;

    double laplacian = d2p_dx2 + d2p_dy2 + d2p_dz2;

    next[index] = 2.0 * current[index] - next[index] + velocity[index] * velocity[index] * stencil->dt2 * laplacian;
}

// Actualiza los puntos consecutivos de una fila desde first hasta last sin incluirlo
static void update_row(const Stencil *stencil, const double *restrict velocity, const double *restrict current, double *restrict next, size_t first, size_t last) {
    size_t index = first;

    // Procesar cuatro puntos en cada iteracion
    for(; index + 4 <= last; index += 4){
        update_point(stencil, velocity, current, next, index);
        update_point(stencil, velocity, current, next, index + 1);
        update_point(stencil, velocity, current, next, index + 2);
        update_point(stencil, velocity, current, next, index + 3);
    }

    // Procesar los puntos restantes
    for(; index < last; index++){
        update_point(stencil, velocity, current, next, index);
    }
}

// Ejecuta la simulación de propagación de ondas durante nt pasos temporales
int simulate(const Grid *grid, const Model *model, const Source *source, Wave *wave, int nt, double dt) {

    // Comprobar los datos necesarios para ejecutar la simulacion
    if (grid == NULL || model == NULL || source == NULL || wave == NULL || model->velocity == NULL || wave->previous == NULL || wave->current == NULL || wave->next == NULL ||nt <= 0 || dt <= 0.0) {
        return 0;
    }

    // Alinear los dos campos de presión que utiliza el algoritmo
    if(!align_field(&wave->previous, grid_size(grid)) || !align_field(&wave->current, grid_size(grid))){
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

    // Recorrer los bloques temporales
    for (int nb = 0; nb < nt; nb += BLOCK_T){
        int steps = min_int(BLOCK_T, nt - nb);
        // Los bloques se desplazan 2 puntos por paso asi que hay que alargar el recorrido para cubrir el final de la malla
        int extra = 2 * (steps - 1);

        for (int zb = 2; zb < grid->nz - 2 + extra; zb += BLOCK_Z){
            for (int yb = 2; yb < grid->ny - 2 + extra; yb += BLOCK_Y){
                for (int xb = 2; xb < grid->nx - 2 + extra; xb += BLOCK_X){

                    // Avanzar varios pasos temporales sobre el mismo bloque espacial
                    for (int s = 0; s < steps; s++){
                        // Los dos campos se alternan. En los pasos impares se intercambian sus papeles
                        double *current = s % 2 == 0 ? wave->current : wave->previous;
                        double *next = s % 2 == 0 ? wave->previous : wave->current;
                        //Desplazar el bloque para que los vecinos necesarios ya esten calculados
                        int shift = 2 * s;

                        int z_start = max_int(zb - shift, 2);
                        int y_start = max_int(yb - shift, 2);
                        int x_start = max_int(xb - shift, 2);

                        int z_end = min_int(zb - shift + BLOCK_Z, grid->nz - 2);
                        int y_end = min_int(yb - shift + BLOCK_Y, grid->ny - 2);
                        int x_end = min_int(xb - shift + BLOCK_X, grid->nx - 2);

                        // El bloque desplazado puede quedar fuera de la malla en X
                        if (x_start >= x_end){
                            continue;
                        }

                        for (int z = z_start; z < z_end; z++){
                            for (int y = y_start; y < y_end; y++){
                                size_t row = grid_index(grid, 0, y, z);
                                update_row(&stencil, model->velocity, current, next, row + x_start, row + x_end);
                            }
                        }
                        // Aplicar la fuente si pertenece a este bloque
                        if (source->z >= z_start && source->z < z_end && source->y >= y_start && source->y < y_end && source->x >= x_start && source->x < x_end){
                            next[source_index] += stencil.dt2 * source_ricker(source, (nb + s) * dt);
                        }
                    }
                }
            }
        }
        // Tras un numero impar de pasos el ultimo instante calculado esta en el campo anterior
        if (steps % 2 != 0){
            double *temp = wave->previous;
            wave->previous = wave->current;
            wave->current = temp;
        }
    }

    return 1;
}
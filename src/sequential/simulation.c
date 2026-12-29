#include "simulation.h"

// Ejecuta la simulación de propagación de ondas durante nt pasos temporales
int simulate(const Grid *grid, const Model *model, const Source *source, Wave *wave, int nt, double dt) {

    // Comprobar los datos necesarios para ejecutar la simulacion
    if (grid == NULL || model == NULL || source == NULL || wave == NULL || model->velocity == NULL || wave->previous == NULL || wave->current == NULL || wave->next == NULL ||nt <= 0 || dt <= 0.0) {
        return 0;
    }

    //Calcular una sola vez los valores que no cambian durante la simulacion
    const double coef_x = 1.0 / (12.0 * grid->dx * grid->dx);
    const double coef_y = 1.0 / (12.0 * grid->dy * grid->dy);
    const double coef_z = 1.0 / (12.0 * grid->dz * grid->dz);
    const double dt2 = dt * dt;

    //Obtener el indice de la posicion de la fuente de la malla
    const size_t source_index = grid_index(grid, source->x, source->y, source->z);

    // TODO: Aplicar temporal tiling para procesar varios pasos temporales mediante bloques.

    // Recorrer los pasos temporales de la simulacion
    for (int n = 0; n < nt; n++) {
        // TODO: Aplicar spatial tiling para dividir el recorrido de la malla en bloques tridimensionales.

        // Recorrer los puntos interiores de la malla
        for (int z = 2; z < grid->nz - 2; z++) {

            for (int y = 2; y < grid->ny - 2; y++) {

                // TODO: Aplicar loop unrolling para procesar varios puntos de la malla en cada iteración.

                for (int x = 2; x < grid->nx - 2; x++) {

                    // Obtener el índice del punto actual de la malla
                    size_t index = grid_index(grid, x, y, z);

                    // Calcular las derivadas segundas mediante diferencias finitas de cuarto orden
                    double d2p_dx2 = (
                        -wave->current[grid_index(grid, x + 2, y, z)]
                        + 16.0 * wave->current[grid_index(grid, x + 1, y, z)]
                        - 30.0 * wave->current[index]
                        + 16.0 * wave->current[grid_index(grid, x - 1, y, z)]
                        - wave->current[grid_index(grid, x - 2, y, z)]
                    ) * coef_x;

                    double d2p_dy2 = (
                        -wave->current[grid_index(grid, x, y + 2, z)]
                        + 16.0 * wave->current[grid_index(grid, x, y + 1, z)]
                        - 30.0 * wave->current[index]
                        + 16.0 * wave->current[grid_index(grid, x, y - 1, z)]
                        - wave->current[grid_index(grid, x, y - 2, z)]
                    ) * coef_y;

                    double d2p_dz2 = (
                        -wave->current[grid_index(grid, x, y, z + 2)]
                        + 16.0 * wave->current[grid_index(grid, x, y, z + 1)]
                        - 30.0 * wave->current[index]
                        + 16.0 * wave->current[grid_index(grid, x, y, z - 1)]
                        - wave->current[grid_index(grid, x, y, z - 2)]
                    ) * coef_z;

                    // Calcular el laplaciano de la presion
                    double laplacian = d2p_dx2 + d2p_dy2 + d2p_dz2;

                    // Obtener la velocidad de propagacion en el punto actual
                    double velocity = model->velocity[index];

                    // Calcular la presion en el siguiente instante temporal
                    wave->next[index] = 2.0 * wave->current[index] - wave->previous[index] + velocity * velocity * dt2 * laplacian;

                }
            }
        }

        //Aplicar la fuente en su posición, fuera de los bucles espaciales
        wave->next[source_index] += dt2 * source_ricker(source, n * dt);

        // Actualizar los campos de presion
        double *temp = wave->previous;
        wave->previous = wave->current;
        wave->current = wave->next;
        wave->next = temp;
    }

    return 1;
}
#include "simulation.h"

// Ejecuta la simulación de propagación de ondas durante nt pasos temporales
int simulate(const Grid *grid, const Model *model, const Source *source, Wave *wave, int nt, double dt) {

    // Comprobar los datos necesarios para ejecutar la simulacion
    if (grid == NULL || model == NULL || source == NULL || wave == NULL || model->velocity == NULL || wave->previous == NULL || wave->current == NULL || wave->next == NULL ||nt <= 0 || dt <= 0.0) {
        return 0;
    }

    // Recorrer los pasos temporales de la simulacion
    for (int n = 0; n < nt; n++) {

        // Calcular el instante temporal actual
        double time = n * dt;

        // Calcular el valor de la fuente en el instante actual
        double source_value = source_ricker(source, time);

        // Obtener el índice de la posición de la fuente en la malla
        size_t source_index = grid_index(grid, source->x, source->y, source->z);

        // Crear la region paralela y definir el ambito de las variables
        #pragma omp parallel default(none) shared(grid, model, wave, dt, source_index, source_value)
        {
            // Repartir los planos Z entre los hilos
            #pragma omp for schedule(runtime)
            // Recorrer los puntos interiores de la malla
            for (int z = 2; z < grid->nz - 2; z++) {

                for (int y = 2; y < grid->ny - 2; y++) {

                    for (int x = 2; x < grid->nx - 2; x++) {

                        // Obtener el índice del punto actual de la malla
                        size_t index = grid_index(grid, x, y, z);

                        // Cuadrado de los espaciamientos
                        double dx2 = grid->dx * grid->dx;
                        double dy2 = grid->dy * grid->dy;
                        double dz2 = grid->dz * grid->dz;

                        // Calcular la derivada segunda en X mediante diferencias finitas de cuarto orden
                        double d2p_dx2 = (
                            -wave->current[grid_index(grid, x + 2, y, z)]
                            + 16.0 * wave->current[grid_index(grid, x + 1, y, z)]
                            - 30.0 * wave->current[index]
                            + 16.0 * wave->current[grid_index(grid, x - 1, y, z)]
                            - wave->current[grid_index(grid, x - 2, y, z)]
                        ) / (12.0 * dx2);

                        // Calcular la derivada segunda en Y mediante diferencias finitas de cuarto orden
                        double d2p_dy2 = (
                            -wave->current[grid_index(grid, x, y + 2, z)]
                            + 16.0 * wave->current[grid_index(grid, x, y + 1, z)]
                            - 30.0 * wave->current[index]
                            + 16.0 * wave->current[grid_index(grid, x, y - 1, z)]
                            - wave->current[grid_index(grid, x, y - 2, z)]
                        ) / (12.0 * dy2);

                        // Calcular la derivada segunda en Z mediante diferencias finitas de cuarto orden
                        double d2p_dz2 = (
                            -wave->current[grid_index(grid, x, y, z + 2)]
                            + 16.0 * wave->current[grid_index(grid, x, y, z + 1)]
                            - 30.0 * wave->current[index]
                            + 16.0 * wave->current[grid_index(grid, x, y, z - 1)]
                            - wave->current[grid_index(grid, x, y, z - 2)]
                        ) / (12.0 * dz2);

                        // Calcular el laplaciano de la presion
                        double laplacian = d2p_dx2 + d2p_dy2 + d2p_dz2;

                        // Obtener la velocidad de propagacion en el punto actual
                        double velocity = model->velocity[index];

                        // Calcular la presion en el siguiente instante temporal
                        wave->next[index] = 2.0 * wave->current[index] - wave->previous[index] + velocity * velocity * dt * dt * laplacian;

                        // Aplicar la fuente en su posición
                        if (index == source_index) {
                            wave->next[index] += dt * dt * source_value;
                        }
                    }
                }
            }
        }

        // Actualizar los campos de presion
        double *temp = wave->previous;
        wave->previous = wave->current;
        wave->current = wave->next;
        wave->next = temp;
    }

    return 1;
}
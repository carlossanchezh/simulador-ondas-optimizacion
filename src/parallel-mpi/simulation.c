#include "simulation.h"
#include <mpi.h>

// Ejecuta la simulación de propagación de ondas durante nt pasos temporales
int simulate(const Grid *grid, const Model *model, const Source *source, Wave *wave, int nt, double dt) {

    // Comprobar los datos necesarios para ejecutar la simulacion
    if (grid == NULL || model == NULL || source == NULL || wave == NULL || model->velocity == NULL || wave->previous == NULL || wave->current == NULL || wave->next == NULL ||nt <= 0 || dt <= 0.0) {
        return 0;
    }

    // Identificador del proceso y número total de procesos
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // Información sobre la comunicación
    MPI_Status status;

    // Planos interiores a repartir (excluye extremos)
    int planes = grid->nz - 4;

    // Comprobar si hay planos suficientes a repartir entre los procesos
    if (size > 1 && planes < 2 * size) {
        return 0;
    }

    // Planos por proceso
    int base = planes / size;

    // Planos sobrantes
    int rest = planes % size;

    // Planos [start, end) asignados a proceso
    int start = 2 + rank * base + (rank < rest ? rank : rest);
    int end = start + base + (rank < rest ? 1 : 0);

    // Número de puntos de un plano
    int plane = grid->nx * grid->ny;

    // Recorrer los pasos temporales de la simulacion
    for (int n = 0; n < nt; n++) {

        // Calcular el instante temporal actual
        double time = n * dt;

        // Calcular el valor de la fuente en el instante actual
        double source_value = source_ricker(source, time);

        // Obtener el índice de la posición de la fuente en la malla
        size_t source_index = grid_index(grid, source->x, source->y, source->z);

        // Cada proceso recorre sus planos asignados
        for (int z = start; z < end; z++) {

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

        // Preparar las solicitudes para el intercambio de planos con vecinos
        MPI_Request requests[4];

        // Contar comunicaciones abiertas
        int num_requests = 0;

        // Intercambiar dos planos con el proceso anterior
        if (rank > 0) {
            MPI_Irecv(&wave->next[(start - 2) * plane], 2 * plane, MPI_DOUBLE, rank - 1, 0, MPI_COMM_WORLD, &requests[num_requests++]);
            MPI_Isend(&wave->next[start * plane], 2 * plane, MPI_DOUBLE, rank - 1, 0, MPI_COMM_WORLD, &requests[num_requests++]);
        }

        // Intercambiar dos planos con el proceso posterior
        if (rank < size - 1) {
            MPI_Irecv(&wave->next[end * plane], 2 * plane, MPI_DOUBLE, rank + 1, 0, MPI_COMM_WORLD, &requests[num_requests++]);
            MPI_Isend(&wave->next[(end - 2) * plane], 2 * plane, MPI_DOUBLE, rank + 1, 0, MPI_COMM_WORLD, &requests[num_requests++]);
        }

        // Esperar a que finalicen todas las comunicaciones
        for (int i = 0; i < num_requests; i++) {
            MPI_Wait(&requests[i], &status);
        }

        // Actualizar los campos de presion
        double *temp = wave->previous;
        wave->previous = wave->current;
        wave->current = wave->next;
        wave->next = temp;
    }

    // Enviar los resultados al proceso 0
    if (rank != 0) {

        MPI_Send(&wave->current[start * plane], (end - start) * plane, MPI_DOUBLE, 0, 1, MPI_COMM_WORLD);

    } else {

        for (int p = 1; p < size; p++) {

            int p_start = 2 + p * base + (p < rest ? p : rest);
            int p_planes = base + (p < rest ? 1 : 0);

            MPI_Recv(&wave->current[p_start * plane], p_planes * plane, MPI_DOUBLE, p, 1, MPI_COMM_WORLD, &status);
        }
    }

    return 1;
}
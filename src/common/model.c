#include <stdlib.h>
#include "model.h"

// Reserva memoria para almacenar las velocidades del modelo
int model_init(Model *model, const Grid *grid) {

    if (model == NULL || grid == NULL) {
        return 0;
    }

    model->velocity = NULL;

    size_t size = grid_size(grid);

    if (size == 0) {
        return 0;
    }

    model->velocity = malloc(size * sizeof(double));

    if (model->velocity == NULL) {
        return 0;
    }

    return 1;
}

// Asigna la velocidad correspondiente a cada punto según su capa
int model_set_layers(Model *model, const Grid *grid, const Layer *layers, int num_layers) {

    // Comprueba que el modelo, la malla y las capas estén inicializados
    if (model == NULL || model->velocity == NULL || grid == NULL || layers == NULL || num_layers <= 0) {
        return 0;
    }

    double total_thickness = 0.0;

    // Comprueba que las capas tengan espesores y velocidades válidos
    for (int i = 0; i < num_layers; i++) {

        if (layers[i].thickness <= 0.0 || layers[i].velocity <= 0.0) {
            return 0;
        }

        total_thickness += layers[i].thickness;
    }

    // Comprueba que las capas cubran toda la profundidad de la malla
    double grid_depth = (grid->nz - 1) * grid->dz;

    if (total_thickness < grid_depth) {
        return 0;
    }

    // Recorre la profundidad y determina a qué capa pertenece cada posición.
    for (int z = 0; z < grid->nz; z++) {

        double depth = z * grid->dz;

        int layer_index = 0;
        double accumulated_depth = layers[0].thickness;

        // Localiza la capa correspondiente a la profundidad actual
        while (layer_index < num_layers - 1 && depth >= accumulated_depth) {
            layer_index++;
            accumulated_depth += layers[layer_index].thickness;
        }

        // Asigna la velocidad de la capa a todos los puntos del plano XY
        for (int y = 0; y < grid->ny; y++) {
            for (int x = 0; x < grid->nx; x++) {

                size_t index = grid_index(grid, x, y, z);

                model->velocity[index] = layers[layer_index].velocity;
            }
        }
    }

    return 1;
}

// Libera la memoria del modelo
void model_free(Model *model) {

    if (model != NULL) {
        free(model->velocity);
        model->velocity = NULL;
    }
}
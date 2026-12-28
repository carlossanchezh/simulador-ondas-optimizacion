#ifndef MODEL_H
#define MODEL_H

#include "grid.h"

// Define las propiedades de una capa del medio
typedef struct {
    double thickness;
    double velocity;
} Layer;

// Almacena la velocidad de propagación de cada punto de la malla
typedef struct {
    double *velocity;
} Model;

// Reserva memoria para almacenar las velocidades
int model_init(Model *model, const Grid *grid);

// Asigna las velocidades de las capas al modelo
int model_set_layers(Model *model, const Grid *grid, const Layer *layers, int num_layers);

// Libera la memoria del modelo
void model_free(Model *model);

#endif
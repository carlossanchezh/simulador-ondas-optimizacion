#ifndef SIMULATION_H
#define SIMULATION_H


#include "grid.h"
#include "model.h"
#include "source.h"
#include "wave.h"

// Ejecuta la simulación de propagación de ondas durante nt pasos temporales
int simulate(const Grid *grid, const Model *model, const Source *source, Wave *wave, int nt, double dt);

#endif


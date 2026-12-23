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
    }

    // TODO: Calcular el campo de presion mediante diferencias finitas

    // TODO: Aplicar la fuente de ondas

    // TODO: Aplicar las condiciones de contorno absorbentes

    // TODO: Actualizar los campos de presion (anterior, actual y siguiente)

    return 0;
}
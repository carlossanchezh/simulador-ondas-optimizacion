#ifndef SOURCE_H
#define SOURCE_H

#include "grid.h"

typedef struct {

    // Coordenadas de la fuente en la malla
    int x;
    int y;
    int z;

    // Frecuencia de la señal, en Hz
    double frequency;

    // Amplitud de la señal
    double amplitude;

    // Instante de máximo valor de la señal, en segundos
    double t0;

} Source;

// Inicializa la fuente
int source_init(Source *source, const Grid *grid, int x, int y, int z, double frequency, double amplitude, double t0);

// Calcula el valor de la señal Ricker en un instante
double source_ricker(const Source *source, double time);

#endif
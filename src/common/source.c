#include <math.h>
#include "source.h"

// Inicializa la fuente y comprueba sus parámetros
int source_init(Source *source, const Grid *grid, int x, int y, int z, double frequency, double amplitude, double t0) {

    if (source == NULL || grid == NULL || x < 0 || x >= grid->nx || y < 0 || y >= grid->ny || z < 0 || z >= grid->nz || frequency <= 0.0) {
        return 0;
    }

    source->x = x;
    source->y = y;
    source->z = z;

    source->frequency = frequency;
    source->amplitude = amplitude;
    source->t0 = t0;

    return 1;
}

// Calcula la señal Ricker
double source_ricker(const Source *source, double time) {

    if (source == NULL) {
        return 0.0;
    }

    const double pi = 3.14159265358979323846;

    double tau = time - source->t0;
    double term = pi * source->frequency * tau;

    double term_squared = term * term;

    return source->amplitude * (1.0 - 2.0 * term_squared) * exp(-term_squared);
}

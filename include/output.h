#ifndef OUTPUT_H
#define OUTPUT_H

#include "grid.h"

// Guarda los valores de presión de toda la malla en formato CSV
int output_write_csv(const char *filename, const Grid *grid, const double *pressure);

#endif
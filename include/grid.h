#ifndef GRID_H
#define GRID_H

#include <stddef.h>

// Estructura de la malla tridimensional
typedef struct {

    // Número de puntos en cada dimensión
    int nx;
    int ny;
    int nz;

    // Distancia entre puntos consecutivos, en metros
    double dx;
    double dy;
    double dz;

} Grid;

// Inicializa la malla
int grid_init(Grid *grid, int nx, int ny, int nz, double dx, double dy, double dz);

// Devuelve el número total de puntos
size_t grid_size(const Grid *grid);

// Convierte coordenadas 3D en un índice
size_t grid_index(const Grid *grid, int x, int y, int z);

#endif
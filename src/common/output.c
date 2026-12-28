#include <stdio.h>
#include "output.h"

// Guarda los valores de presión de toda la malla en formato CSV
int output_write_csv(const char *filename, const Grid *grid, const double *pressure) {

    // Comprueba que los parámetros sean válidos
    if (filename == NULL || grid == NULL || pressure == NULL || grid->nx <= 0 || grid->ny <= 0 || grid->nz <= 0) {
        return 0;
    }

    // Abre el archivo en modo escritura
    FILE *file = fopen(filename, "w");

    if (file == NULL) {
        return 0;
    }

    // Escribe la cabecera del CSV
    if (fprintf(file, "x,y,z,pressure\n") < 0) {
        fclose(file);
        return 0;
    }

    // Recorre toda la malla y escribe las coordenadas y la presión
    for (int z = 0; z < grid->nz; z++) {

        for (int y = 0; y < grid->ny; y++) {

            for (int x = 0; x < grid->nx; x++) {

                // Obtiene el índice del punto en el almacenamiento lineal
                size_t index = grid_index(grid, x, y, z);

                // Escribe las coordenadas y el valor de presión
                if (fprintf(file, "%d,%d,%d,%.15e\n", x, y, z, pressure[index]) < 0) {
                    fclose(file);
                    return 0;
                }
            }
        }
    }

    // Cierra el archivo
    if (fclose(file) != 0) {
        return 0;
    }

    return 1;
}

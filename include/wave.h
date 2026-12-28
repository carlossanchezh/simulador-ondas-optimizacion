#ifndef WAVE_H
#define WAVE_H

#include <stddef.h>

// Valores de presión en los distintos instantes temporales
typedef struct {

    // Presión en el instante anterior
    double *previous;

    // Presión en el instante actual
    double *current;

    // Presión en el siguiente instante
    double *next;

} Wave;

// Inicializa los tres estados de presión
int wave_init(Wave *wave, size_t size);

// Libera la memoria de los tres estados
void wave_free(Wave *wave);

#endif
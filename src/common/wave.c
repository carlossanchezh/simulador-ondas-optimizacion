#include <stdlib.h>
#include "wave.h"

// Inicializa los tres estados de presión
int wave_init(Wave *wave, size_t size) {

    if (wave == NULL || size == 0) {
        return 0;
    }

    // Inicializar los punteros
    wave->previous = NULL;
    wave->current = NULL;
    wave->next = NULL;

    // Reservar memoria e inicializar los valores a cero
    wave->previous = calloc(size, sizeof(double));
    wave->current = calloc(size, sizeof(double));
    wave->next = calloc(size, sizeof(double));

    // Liberar la memoria reservada si falla alguna asignación
    if (wave->previous == NULL || wave->current == NULL || wave->next == NULL) {

        wave_free(wave);
        return 0;
    }

    return 1;
}

// Libera la memoria de los tres estados
void wave_free(Wave *wave) {

    if (wave != NULL) {
        free(wave->previous);
        free(wave->current);
        free(wave->next);

        wave->previous = NULL;
        wave->current = NULL;
        wave->next = NULL;
    }
}

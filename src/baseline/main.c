#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "grid.h"
#include "model.h"
#include "source.h"
#include "wave.h"
#include "output.h"
#include "simulation.h"

int main (void){

    Grid grid = {0};
    Model model = {0};
    Source source = {0};
    Wave wave = {0};

    Layer *layers = NULL;

    int nt;
    int num_layers;
    int source_x, source_y, source_z;

    double frequency;
    double t0;
    double dt;
    double cmax = 0.0;

    // Presentacion del simulador
    printf("=================================================================\n");
    printf("                SIMULADOR DE PROPAGACION DE ONDAS                \n");
    printf("=================================================================\n");
    printf("\n");

    printf("Introduce los datos solicitados para configurar la simulacion.\n");
    printf("\n");

    // Configuracion de la malla
    printf("---------- CONFIGURACION DE LA MALLA ----------\n");

    printf("Numero de puntos en X, Y y Z: ");
    if (scanf("%d %d %d", &grid.nx, &grid.ny, &grid.nz) != 3) {

        printf("Error al leer las dimensiones de la malla.\n");

        exit(1);
    }

    printf("Espaciado de la malla DX, DY y DZ (m): ");
    if (scanf("%lf %lf %lf", &grid.dx, &grid.dy, &grid.dz) != 3) {

        printf("Error al leer el espaciado de la malla.\n");

        exit(1);
    }

    if (!grid_init(&grid, grid.nx, grid.ny, grid.nz, grid.dx, grid.dy, grid.dz)) {

        printf("Error en la configuracion de la malla.\n");

        exit(1);
    }

    printf("\n");

    // Configuracion temporal
    printf("---------- CONFIGURACION TEMPORAL ----------\n");

    printf("Numero de pasos temporales: ");
    if (scanf("%d", &nt) != 1 || nt <= 0) {

        printf("Error en el numero de pasos temporales.\n");

        exit(1);
    }

    printf("\n");

    // Definicion de las capas del medio
    printf("---------- DEFINICION DEL MEDIO ----------\n");

    printf("Numero de capas del medio: ");
    if (scanf("%d", &num_layers) != 1 || num_layers <= 0) {

        printf("Error en el numero de capas.\n");

        exit(1);
    }

    layers = malloc((size_t) num_layers * sizeof(Layer));
    if (layers == NULL) {

        printf("Error al reservar memoria para las capas.\n");

        exit(1);
    }

    for (int i = 0; i < num_layers; i++) {
        printf("Espesor y velocidad de la capa %d (m, m/s): ", i + 1);

        if (scanf("%lf %lf", &layers[i].thickness, &layers[i].velocity) != 2){

            printf("Error al leer los datos de la capa.\n");

            free(layers);

            exit(1);
        }

        // Velocidad máxima de las capas
        if (layers[i].velocity > cmax) {
            cmax = layers[i].velocity;
        }
    }

    if (!model_init(&model, &grid) || !model_set_layers(&model, &grid, layers, num_layers)) {

        printf("Error al inicializar el modelo.\n");

        free(layers);
        model_free(&model);

        exit(1);
    }

    printf("\n");

    // Configuracion de la fuente
    printf("---------- CONFIGURACION DE LA FUENTE ----------\n");

    printf("Posicion de la fuente X, Y y Z: ");
    if (scanf("%d %d %d", &source_x, &source_y, &source_z) != 3) {

        printf("Error al leer la posicion de la fuente.\n");

        free(layers);
        model_free(&model);

        exit(1);
    }

    printf("Frecuencia de la fuente (Hz): ");
    if (scanf("%lf", &frequency) != 1) {

        printf("Error al leer la frecuencia.\n");

        free(layers);
        model_free(&model);

        exit(1);
    }

    printf("Tiempo de retardo de la fuente (s): ");
    if (scanf("%lf", &t0) != 1) {

        printf("Error al leer el tiempo de retardo.\n");

        free(layers);
        model_free(&model);

        exit(1);
    }

    if (!source_init(&source, &grid, source_x, source_y, source_z, frequency, 1.0, t0)) {

        printf("Error en la configuracion de la fuente.\n");

        free(layers);
        model_free(&model);

        exit(1);
    }

    // Cálculo del paso temporal mediante la condicion CFL (90% del límite maximo teorico para garantizar la estabilidad)
    dt = 0.9 * sqrt(3.0) / (2.0 * cmax * sqrt(1.0 / (grid.dx * grid.dx) + 1.0 / (grid.dy * grid.dy) + 1.0 / (grid.dz * grid.dz)));

    printf("\nPaso temporal calculado: %.8f s\n", dt);

    // Inicializacion de los campos de presion (anterior, actual y siguiente)
    if (!wave_init(&wave, grid_size(&grid))) {

        printf("Error al reservar memoria para las ondas.\n");

        free(layers);
        model_free(&model);
        wave_free(&wave);

        exit(1);
    }

    // Ejecucion de la simulacion durante nt pasos temporales (dt) (T = nt * dt)
    printf("\n---------- EJECUCION DE LA SIMULACION ----------\n");

    printf("Realizando simulacion...\n");  

    if (!simulate(&grid, &model, &source, &wave, nt, dt)) {

        printf("Error durante la simulacion.\n");

        free(layers);
        model_free(&model);
        wave_free(&wave);

        exit(1);
    }

    printf("Simulacion finalizada.\n");

    // Guardar resultados
    printf("\n---------- RESULTADOS ----------\n");

    if (!output_write_csv("resultado.csv", &grid, wave.current)) {

        printf("Error al guardar los resultados.\n");

        free(layers);
        model_free(&model);
        wave_free(&wave);

        exit(1);
    }

    printf("Resultados guardados en resultado.csv\n");
    printf("Simulacion completada correctamente.\n");

    // Liberacion de memoria
    free(layers);
    model_free(&model);
    wave_free(&wave);

    exit(0);
}
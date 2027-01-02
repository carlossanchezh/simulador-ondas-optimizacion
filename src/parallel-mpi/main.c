#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <mpi.h>

#include "grid.h"
#include "model.h"
#include "source.h"
#include "wave.h"
#include "output.h"
#include "simulation.h"

// Identificador del proceso y número total de procesos
static int rank, size;

// Compartir el valor leido por el proceso 0 con el resto de procesos
static int read_enter(const char *format, void *value) {

    int valid = 0;

    // El proceso 0 es el único que lee la entrada
    if (rank == 0) {
        valid = scanf(format, value);
    }

    // Comprobar que la lectura ha sido válida
    MPI_Bcast(&valid, 1, MPI_INT, 0, MPI_COMM_WORLD);

    // Recibir la entrada leida del proceso 0 por el resto de procesos
    if (valid == 1) {

        if (strcmp(format, "%d") == 0) {
            MPI_Bcast(value, 1, MPI_INT, 0, MPI_COMM_WORLD);

        } else if (strcmp(format, "%lf") == 0) {
            MPI_Bcast(value, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        }
    }

    return valid;
}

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

    // Inicializar MPI
    MPI_Init(NULL, NULL);

    // Obtener el identificador y número de procesos
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // Redirigir la salida estandar de los procesos distintos del 0 (solo escribe proceso 0)
    if (rank != 0 && freopen("/dev/null", "w", stdout) == NULL) {
        exit(1);
    }

    // Sin buffer para que cada pregunta se muestre antes de leer
    setvbuf(stdout, NULL, _IONBF, 0);

    // Presentacion del simulador
    printf("=======================================================================================\n");
    printf("                SIMULADOR DE PROPAGACION DE ONDAS OPTIMIZADO PARALELO                  \n");
    printf("=======================================================================================\n");
    printf("\n");

    printf("Introduce los datos solicitados para configurar la simulacion.\n");
    printf("\n");

    // Configuracion de la malla
    printf("[1] CONFIGURACION DE LA MALLA\n");
    printf("-----------------------------\n");
    printf("\n");

    printf("Numero de puntos en X: ");
    if (read_enter("%d", &grid.nx) != 1 || grid.nx < 5) {

        printf("\n");
        printf("Error: la dimension X debe tener al menos 5 puntos.\n");

        MPI_Finalize();
        exit(1);
    }

    printf("Numero de puntos en Y: ");
    if (read_enter("%d", &grid.ny) != 1 || grid.ny < 5) {

        printf("\n");
        printf("Error: la dimension Y debe tener al menos 5 puntos.\n");

        MPI_Finalize();
        exit(1);
    }

    printf("Numero de puntos en Z: ");
    if (read_enter("%d", &grid.nz) != 1 || grid.nz < 5) {

        printf("\n");
        printf("Error: la dimension Z debe tener al menos 5 puntos.\n");

        MPI_Finalize();
        exit(1);
    }

    printf("\n");

    printf("Espaciado de la malla en DX (m): ");
    if (read_enter("%lf", &grid.dx) != 1 || grid.dx <= 0.0) {

        printf("\n");
        printf("Error: el espaciado DX debe ser un numero positivo.\n");

        MPI_Finalize();
        exit(1);
    }

    printf("Espaciado de la malla en DY (m): ");
    if (read_enter("%lf", &grid.dy) != 1 || grid.dy <= 0.0) {

        printf("\n");
        printf("Error: el espaciado DY debe ser un numero positivo.\n");

        MPI_Finalize();
        exit(1);
    }

    printf("Espaciado de la malla en DZ (m): ");
    if (read_enter("%lf", &grid.dz) != 1 || grid.dz <= 0.0) {

        printf("\n");
        printf("Error: el espaciado DZ debe ser un numero positivo.\n");

        MPI_Finalize();
        exit(1);
    }

    // Inicializar la malla
    if (!grid_init(&grid, grid.nx, grid.ny, grid.nz, grid.dx, grid.dy, grid.dz)) {

        printf("\n");
        printf("Error: no se pudo inicializar la malla.\n");
        exit(1);
    }

    printf("\n");

    // Definicion de las capas del medio
    printf("[2] DEFINICION DEL MEDIO\n");
    printf("------------------------\n");
    printf("\n");

    printf("Numero de capas del medio: ");
    if (read_enter("%d", &num_layers) != 1 || num_layers <= 0) {

        printf("\n");
        printf("Error: el numero de capas debe ser un entero positivo.\n");

        MPI_Finalize();
        exit(1);
    }

    layers = malloc((size_t) num_layers * sizeof(Layer));

    if (layers == NULL) {

        printf("\n");
        printf("Error: no se pudo reservar memoria para las capas.\n");
        exit(1);
    }

    for (int i = 0; i < num_layers; i++) {

        printf("\n");
        printf("Capa %d:\n", i + 1);

        printf("Espesor (m): ");
        if (read_enter("%lf", &layers[i].thickness) != 1 || layers[i].thickness <= 0.0) {

            printf("\n");
            printf("Error: el espesor debe ser un numero positivo.\n");

            free(layers);

            MPI_Finalize();
            exit(1);
        }

        printf("Velocidad de propagacion (m/s): ");
        if (read_enter("%lf", &layers[i].velocity) != 1 || layers[i].velocity <= 0.0) {

            printf("\n");
            printf("Error: la velocidad debe ser un numero positivo.\n");

            free(layers);

            MPI_Finalize();
            exit(1);
        }

        // Actualizar la velocidad maxima del medio
        if (layers[i].velocity > cmax) {
            cmax = layers[i].velocity;
        }
    }

    // Inicializar el modelo
    if (!model_init(&model, &grid) || !model_set_layers(&model, &grid, layers, num_layers)) {

        printf("\n");
        printf("Error: no se pudo inicializar el modelo del medio.\n");

        free(layers);
        model_free(&model);

        exit(1);
    }

    printf("\n");

    // Configuracion temporal
    printf("[3] CONFIGURACION TEMPORAL\n");
    printf("--------------------------\n");
    printf("\n");

    printf("Numero de pasos temporales: ");
    if (read_enter("%d", &nt) != 1 || nt <= 0) {

        printf("\n");
        printf("Error: el numero de pasos temporales debe ser un entero positivo.\n");

        free(layers);
        model_free(&model);

        MPI_Finalize();
        exit(1);
    }

    printf("\n");

    // Cálculo del paso temporal mediante la condicion CFL (90% del límite maximo teorico para garantizar la estabilidad)
    dt = 0.9 * sqrt(3.0) / (2.0 * cmax * sqrt(1.0 / (grid.dx * grid.dx) + 1.0 / (grid.dy * grid.dy) + 1.0 / (grid.dz * grid.dz)));

    if (dt <= 0.0) {

        printf("\n");
        printf("Error: no se pudo calcular un paso temporal valido.\n");

        free(layers);
        model_free(&model);

        MPI_Finalize();
        exit(1);
    }

    printf("Paso temporal calculado (s): %.8f \n", dt);
    printf("Tiempo de simulacion (s): %.8f\n", nt * dt);

    printf("\n");

    // Configuracion de la fuente
    printf("[4] CONFIGURACION DE LA FUENTE\n");
    printf("------------------------------\n");
    printf("\n");

    printf("Posicion de la fuente X: ");
    if (read_enter("%d", &source_x) != 1 || source_x < 2 || source_x >= grid.nx - 2) {

        printf("\n");
        printf("Error: la coordenada X debe estar entre 2 y %d.\n", grid.nx - 3);

        free(layers);
        model_free(&model);

        MPI_Finalize();
        exit(1);
    }

    printf("Posicion de la fuente Y: ");
    if (read_enter("%d", &source_y) != 1 || source_y < 2 || source_y >= grid.ny - 2) {

        printf("\n");
        printf("Error: la coordenada Y debe estar entre 2 y %d.\n", grid.ny - 3);

        free(layers);
        model_free(&model);

        MPI_Finalize();
        exit(1);
    }

    printf("Posicion de la fuente Z: ");
    if (read_enter("%d", &source_z) != 1 || source_z < 2 || source_z >= grid.nz - 2) {

        printf("\n");
        printf("Error: la coordenada Z debe estar entre 2 y %d.\n", grid.nz - 3);

        free(layers);
        model_free(&model);

        MPI_Finalize();
        exit(1);
    }

    printf("\n");

    printf("Frecuencia de la fuente (Hz): ");
    if (read_enter("%lf", &frequency) != 1 || frequency <= 0.0) {

        printf("\n");
        printf("Error: la frecuencia debe ser un numero positivo.\n");

        free(layers);
        model_free(&model);

        MPI_Finalize();
        exit(1);
    }

    printf("Tiempo de retardo de la fuente (s): ");
    if (read_enter("%lf", &t0) != 1 || t0 < 0.0) {

        printf("\n");
        printf("Error: el tiempo de retardo debe ser un numero no negativo.\n");

        free(layers);
        model_free(&model);

        MPI_Finalize();
        exit(1);
    }

    // Inicializar la fuente
    if (!source_init(&source, &grid, source_x, source_y, source_z, frequency, 1.0, t0)) {

        printf("\n");
        printf("Error: no se pudo inicializar la fuente.\n");

        free(layers);
        model_free(&model);

        exit(1);
    }

    printf("\n");

    // Ejecucion de la simulacion durante nt pasos temporales (dt) (T = nt * dt)
    printf("[5] EJECUCION DE LA SIMULACION\n");
    printf("------------------------------\n");
    printf("\n");

    // Inicializacion de los campos de presion (anterior, actual y siguiente)
    if (!wave_init(&wave, grid_size(&grid))) {

        printf("\n");
        printf("Error: no se pudo reservar memoria para los campos de presion.\n");

        free(layers);
        model_free(&model);
        wave_free(&wave);

        exit(1);
    }

    printf("Realizando simulacion...\n");

    if (!simulate(&grid, &model, &source, &wave, nt, dt)) {

        if (rank == 0) {
            printf("\n");
            printf("Error: se ha producido un problema durante la simulacion.\n");
            printf("Prueba a ejecutar nuevamente reduciendo el numero de procesos.\n");
        }

        free(layers);
        model_free(&model);
        wave_free(&wave);

        MPI_Finalize();
        exit(1);
    }

    printf("Simulacion finalizada correctamente.\n");
    printf("\n");

    // Guardar resultados
    printf("[6] RESULTADOS\n");
    printf("--------------\n");
    printf("\n");

    // El proceso 0 escribe los resultados
    if (rank == 0 && !output_write_csv("resultado.csv", &grid, wave.current)) {

        printf("\n");
        printf("Error: no se pudieron guardar los resultados en resultado.csv.\n");

        free(layers);
        model_free(&model);
        wave_free(&wave);

        exit(1);
    }

    printf("Resultados guardados en resultado.csv\n");
    printf("\n");

    // Liberacion de memoria
    free(layers);
    model_free(&model);
    wave_free(&wave);

    MPI_Finalize();
    exit(0);
}
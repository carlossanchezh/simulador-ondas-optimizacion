# Simulador de propagación de ondas acústicas

[![Build](https://img.shields.io/github/actions/workflow/status/carlossanchezh/simulador-ondas-optimizacion/build.yml?branch=develop&style=flat&logo=githubactions&logoColor=white&label=Build)](https://github.com/carlossanchezh/simulador-ondas-optimizacion/actions/workflows/build.yml)
![C](https://img.shields.io/badge/C-C23-A8B9CC?logo=c&logoColor=white&labelColor=555)

## Descripción

Simulador de propagación de **ondas acústicas en un medio tridimensional heterogéneo**, mediante la resolución numérica de la ecuación de onda utilizando el método de **diferencias finitas**.

El modelo permite estudiar de forma simplificada la propagación de ondas en medios similares a los considerados en aplicaciones sísmicas. Para ello, se considera un medio con **densidad constante** y **velocidad de propagación variable** según la posición.

### Modelo físico

El problema se describe mediante la siguiente **ecuación escalar de ondas acústicas**:

<br>

$$
\frac{\partial^2 p}{\partial t^2} = c^2(x,y,z) \left( \frac{\partial^2 p}{\partial x^2} + \frac{\partial^2 p}{\partial y^2} + \frac{\partial^2 p}{\partial z^2} \right)
$$

Donde:

- $p$: presión acústica.
- $t$: tiempo.
- $x,y,z$: coordenadas espaciales.
- $c(x,y,z)$: velocidad de propagación de la onda.

> [!NOTE]
> Las tres derivadas espaciales representan cómo varía la onda en cada dirección.

### Modelo del medio

El medio tridimensional se define mediante un conjunto de **capas horizontales**, cada una caracterizada por un espesor y una velocidad de propagación.

Las capas se extienden a lo largo de los ejes X e Y, mientras que su espesor se define en la dirección Z. De esta forma, cada punto de la malla recibe la velocidad correspondiente a la capa a la que pertenece.

El modelo permite representar medios heterogéneos en los que la velocidad de propagación cambia con la profundidad.

> [!WARNING]
> Las capas deben cubrir toda la profundidad de la malla. El espesor sobrante queda fuera del dominio.

### Discretización mediante diferencias finitas

La ecuación de onda se resuelve aproximando sus derivadas espaciales y temporales mediante el método de **diferencias finitas**.

Para aproximar la variación espacial de la presión entre los puntos de la malla, se utiliza una aproximación de **cuarto orden**. Por ejemplo, en la dirección $x$:

<br>

$$
\frac{\partial^2 p}{\partial x^2} \approx
\frac{ -p_{i-2,j,k}^{n} +16p_{i-1,j,k}^{n} -30p_{i,j,k}^{n} +16p_{i+1,j,k}^{n} -p_{i+2,j,k}^{n}
}{12\Delta x^2}
$$

Donde:

- $p_{i,j,k}^{n}$: presión en el punto $(i,j,k)$ en el instante temporal $n$.
- $p_{i-1,j,k}^{n}$ y $p_{i+1,j,k}^{n}$: presión en los puntos vecinos inmediatos en $x$.
- $p_{i-2,j,k}^{n}$ y $p_{i+2,j,k}^{n}$: presión en los puntos situados a dos posiciones en $x$.
- $i,j,k$: índices espaciales de la malla.
- $n$: índice del instante temporal.
- $\Delta x$: separación entre puntos consecutivos en la dirección $x$.

> [!NOTE]
> La misma aproximación se aplica en las direcciones $y$ y $z$.

Para aproximar la evolución de la presión entre instantes de tiempo, se utiliza una aproximación de **segundo orden**:

<br>

$$
\frac{\partial^2 p}{\partial t^2} \approx \frac{ p_{i,j,k}^{n+1}-2p_{i,j,k}^{n}+p_{i,j,k}^{n-1} }{\Delta t^2}
$$

Donde:

- $p_{i,j,k}^{n}$: presión en el punto $(i,j,k)$ en el instante temporal $n$.
- $p_{i,j,k}^{n+1}$: presión en el siguiente instante temporal.
- $p_{i,j,k}^{n-1}$: presión en el instante anterior.
- $i,j,k$: índices espaciales de la malla.
- $n$: índice del instante temporal.
- $\Delta t$: paso temporal de la simulación.

Sustituyendo las aproximaciones espaciales y temporales en la ecuación de onda original y despejando la presión del siguiente instante, se obtiene la **ecuación de actualización temporal**:

<br>

$$
p_{i,j,k}^{n+1}=2p_{i,j,k}^{n}-p_{i,j,k}^{n-1}+ c_{i,j,k}^{2}\Delta t^2 (\nabla_h^2p^n)_{i,j,k}
$$

Donde:

- $p_{i,j,k}^{n}$: presión en el punto $(i,j,k)$ en el instante temporal $n$.
- $p_{i,j,k}^{n+1}$: presión en el siguiente instante temporal.
- $p_{i,j,k}^{n-1}$: presión en el instante anterior.
- $c_{i,j,k}$: velocidad de propagación en el punto $(i,j,k)$.
- $i,j,k$: índices espaciales de la malla.
- $n$: índice del instante temporal.
- $\Delta t$: paso temporal de la simulación.
- $(\nabla_h^2p^n)_{i,j,k}$: laplaciano discreto de la presión en el instante actual.

El **laplaciano espacial discretizado** $(\nabla_h^2p^n)_{i,j,k}$ se obtiene mediante la siguiente expresión:

<br>

$$
\begin{aligned}
(\nabla_h^2 p^n)_{i,j,k} ={}&
\frac{-p^n_{i-2,j,k}+16p^n_{i-1,j,k}-30p^n_{i,j,k}+16p^n_{i+1,j,k}-p^n_{i+2,j,k}}{12\Delta x^2}
\\
&+\frac{-p^n_{i,j-2,k}+16p^n_{i,j-1,k}-30p^n_{i,j,k}+16p^n_{i,j+1,k}-p^n_{i,j+2,k}}{12\Delta y^2}
\\
&+\frac{-p^n_{i,j,k-2}+16p^n_{i,j,k-1}-30p^n_{i,j,k}+16p^n_{i,j,k+1}-p^n_{i,j,k+2}}{12\Delta z^2}
\end{aligned}
$$

<br>

El laplaciano espacial resultante se utiliza en la ecuación de actualización temporal para determinar la contribución de la propagación de la onda en cada punto de la malla.

> [!NOTE]
> La expresión suma las aproximaciones de cuarto orden de las derivadas espaciales en $x$, $y$ y $z$.

### Estabilidad numérica

El paso temporal $\Delta t$ se selecciona respetando la **condición de estabilidad CFL** (*Courant-Friedrichs-Lewy*), teniendo en cuenta el tamaño de la malla espacial y la velocidad máxima de propagación del medio:

<br>

$$
\Delta t \leq \frac{\sqrt{3}} {2c_{\max} \sqrt{ \frac{1}{\Delta x^2} +\frac{1}{\Delta y^2} +\frac{1}{\Delta z^2} }}
$$

Donde:

- $\Delta t$: paso temporal de la simulación.
- $c_{\max}$: velocidad máxima de propagación en el modelo.
- $\Delta x$, $\Delta y$ y $\Delta z$: separaciones entre puntos de la malla en $x$, $y$ y $z$.

Esta condición establece un límite para el paso temporal y permite mantener la estabilidad numérica de la simulación.

> [!NOTE]
> En la implementación se utiliza el 90 % del límite establecido por la condición CFL, manteniendo un margen de seguridad frente a posibles inestabilidades numéricas.

### Condiciones de frontera

La simulación utiliza condiciones de **presión fija igual a cero en los límites del dominio**. Debido al stencil espacial de cuarto orden, los dos planos de puntos más próximos a cada límite permanecen sin actualizar durante la ejecución, conservando su valor inicial de presión.

Cuando las ondas alcanzan los límites de la malla, podrían producirse reflexiones que hagan que parte de la perturbación vuelva a propagarse hacia el interior del dominio. 

> [!WARNING]
> Estas ondas reflejadas podrían superponerse con las originales e introducir interferencias en el campo de presión.

Este comportamiento debe tenerse en cuenta al interpretar los resultados, especialmente en simulaciones de larga duración o cuando la fuente se encuentra cerca de los límites del dominio.

> [!TIP]
> Aumentar las dimensiones de la malla permite alejar los límites de la región de interés y reducir la influencia de las ondas reflejadas.

### Fuente de excitación

La propagación de las ondas se inicia mediante una **fuente puntual** que introduce una perturbación en el medio. Para modelar esta fuente se utiliza la **función de Ricker**:

<br>

$$
s(t)=A \left(1-2\pi^2 f_0^2(t-t_0)^2 \right)e^{-\pi^2 f_0^2(t-t_0)^2}
$$

Donde:

- $s(t)$: amplitud de la perturbación introducida por la fuente en el instante $t$.
- $A$: amplitud de la fuente, fijada en 1.
- $f_0$: frecuencia dominante de la fuente.
- $t_0$: tiempo de retardo de la fuente.
- $t$: tiempo actual de simulación.

La perturbación generada por la fuente se incorpora a la ecuación de actualización temporal mediante el término $\Delta t^2 s(t_n)$. Por tanto, la ecuación de actualización en dicho punto queda:


<br>

$$p_{i,j,k}^{n+1}=2p_{i,j,k}^{n}-p_{i,j,k}^{n-1}+c_{i,j,k}^{2}\Delta t^{2}(\nabla_h^{2}p^{n})_{i,j,k}+\Delta t^{2}s(t_n)$$

<br>

Esta modificación de la ecuación de actualización permite incorporar la perturbación generada por la fuente en el punto donde está situada.

> [!NOTE]
> En el resto de puntos de la malla, la actualización se realiza sin añadir el término de la fuente.

### Implementación y optimización

El simulador está desarrollado en **C** y toma como referencia implementaciones de propagación de ondas mediante diferencias finitas, como *FD3D*.

Se desarrollan tres implementaciones del simulador:

- **Línea Base:** implementación inicial del algoritmo de propagación de ondas, que sirve como **referencia de rendimiento** para evaluar las mejoras posteriores.

- **Optimización secuencial:** implementación que aplica **técnicas de optimización secuencial** para mejorar el rendimiento del algoritmo.

- **Optimización paralela:** implementación que utiliza **OpenMP** para distribuir los cálculos entre varios hilos de ejecución y aprovechar los núcleos del procesador.

Las tres implementaciones permiten **comparar el rendimiento** de las diferentes estrategias y evaluar las mejoras obtenidas mediante las técnicas de optimización.

## Tecnologías

### Lenguaje y compilación

- Lenguaje: **C23**
- Compilador: **GCC**

### Automatización

- Integración continua (CI): **GitHub Actions**

## Instalación y ejecución

### Requisitos

Para compilar y ejecutar el simulador se necesita:

- **GCC** compatible con C23.

### Clonación del repositorio

Para obtener el código fuente del proyecto, se debe clonar el repositorio:

```bash
git clone https://github.com/carlossanchezh/simulador-ondas-optimizacion.git
```
```bash
cd simulador-ondas-optimizacion
```

### Compilación

Desde el directorio raíz del repositorio, se puede compilar la implementación baseline mediante el siguiente comando:

```bash
gcc -std=c23 -Wall -Wextra -Wpedantic -Iinclude src/common/*.c src/baseline/*.c -lm -o simulador
```

Esto genera el ejecutable `simulador` en el directorio raíz del proyecto.

> [!NOTE]
> Las opciones `-Wall`, `-Wextra` y `-Wpedantic` permiten mostrar advertencias durante la compilación.

La implementación secuencial optimizada se compila de la misma forma, activando las optimizaciones del compilador:

```bash
gcc -std=c23 -O3 -Wall -Wextra -Wpedantic -Iinclude src/common/*.c src/sequential/*.c -lm -o simulador_secuencial
```

Los tamaños de los bloques se pueden modificar al compilar, sin cambiar el código. Por ejemplo:

```bash
gcc -std=c23 -O3 -DBLOCK_X=512 -DBLOCK_Y=64 -DBLOCK_Z=64 -DBLOCK_T=8 -Iinclude src/common/*.c src/sequential/*.c -lm -o simulador_secuencial
```

> [!IMPORTANT]
> Para comparar el rendimiento de las implementaciones, todas deben compilarse con las mismas opciones de optimización.

### Ejecución

Una vez compilado el proyecto, se puede iniciar el simulador mediante:

```bash
./simulador
```

Durante la ejecución, el programa solicita los parámetros necesarios para configurar la simulación:
- Dimensiones de la malla y separación entre puntos.
- Número de capas, espesor y velocidad de propagación de cada una.
- Número de pasos temporales.
- Coordenadas de la fuente de excitación.
- Frecuencia y tiempo de retardo de la fuente.

> [!TIP]
> Se pueden realizar varias ejecuciones con los mismos parámetros, aumentando el número de pasos temporales, para observar cómo evoluciona la propagación de las ondas.

### Archivo de salida

Al finalizar la simulación, se genera un archivo **CSV** con los valores de presión del último paso temporal en cada punto de la malla.

El archivo contiene las siguientes columnas:

- `x`: coordenada del punto en la dirección X.
- `y`: coordenada del punto en la dirección Y.
- `z`: coordenada del punto en la dirección Z.
- `pressure`: presión en el punto.

El archivo se genera con el nombre `resultado.csv` en el directorio desde el que se ejecuta el simulador.

## Arquitectura

### Organización modular

El programa está desarrollado siguiendo una arquitectura modular, en la que cada componente tiene una responsabilidad específica dentro de la simulación. Esta organización facilita el mantenimiento del código, la reutilización de funcionalidades y el desarrollo de diferentes implementaciones del algoritmo.

Los módulos se distribuyen en dos grupos:

- **Módulos comunes:** agrupan las funcionalidades compartidas por las distintas implementaciones del simulador, evitando duplicar código.
- **Módulos de implementación:** contienen el código específico de cada versión del simulador, incluyendo el programa principal y el algoritmo de propagación de las ondas.

#### Módulos comunes

| Módulo | Responsabilidad |
|---|---|
| `grid` | Gestión de la malla tridimensional. |
| `model` | Definición del medio y sus velocidades. |
| `source` | Configuración y cálculo de la fuente de excitación. |
| `wave` | Gestión de los campos de presión. |
| `output` | Generación de los archivos de resultados. |

#### Módulos de implementación

| Módulo | Responsabilidad |
|---|---|
| `main` | Configuración y coordinación del programa. |
| `simulation` | Ejecución del algoritmo de propagación de ondas. |

### Relación entre los módulos

Los módulos comunes proporcionan las estructuras de datos y funcionalidades necesarias para ejecutar la simulación. El módulo `main` utiliza estas funcionalidades para configurar la malla, definir el medio, inicializar la fuente y reservar los campos de presión.

Una vez configurados los datos, `main` llama a `simulation`, que ejecuta el algoritmo de propagación utilizando la información proporcionada por los módulos comunes. 

Finalmente, el módulo `output` se encarga de guardar los resultados de la simulación en un archivo CSV.

> [!NOTE]
> La separación entre módulos permite reutilizar las funcionalidades comunes y mantener independientes las distintas implementaciones del algoritmo.

### Gestión de memoria

Los datos de la simulación se almacenan en memoria dinámica, ya que su tamaño depende de las dimensiones de la malla.

Durante la inicialización se reserva memoria para el modelo de velocidades y los tres campos de presión utilizados por el algoritmo: anterior, actual y siguiente.

En cada paso temporal, los punteros de estos campos se intercambian para reutilizar la memoria reservada, evitando realizar nuevas asignaciones. Al finalizar la ejecución, se libera toda la memoria dinámica utilizada.

### Implementaciones

El proyecto contempla tres implementaciones del simulador:

- **Baseline:** implementación inicial que sirve como referencia para evaluar el rendimiento.
- **Secuencial:** versión con optimizaciones secuenciales para mejorar el rendimiento de la ejecución.
- **Paralela:** versión que utiliza OpenMP para distribuir el cálculo entre varios hilos de ejecución.

Las tres implementaciones comparten los módulos comunes y mantienen el mismo modelo físico y esquema numérico, lo que permite comparar su rendimiento en las mismas condiciones.

### Optimizaciones secuenciales

La implementación secuencial mantiene los resultados del baseline, salvo diferencias de redondeo, y aplica las siguientes técnicas:

| Técnica | Descripción |
|---|---|
| Cálculo previo de constantes | Los coeficientes que no cambian se calculan una sola vez, fuera de los bucles. |
| Cálculo por filas | Se accede a los vecinos mediante desplazamientos fijos y punteros `restrict`, lo que facilita la vectorización automática. |
| Spatial tiling | La malla se recorre en bloques tridimensionales para mejorar la localidad de los datos. |
| Loop unrolling | Se procesan cuatro puntos en cada iteración del bucle interior. |
| Reutilización de campos | El siguiente instante se escribe sobre el anterior, por lo que el algoritmo utiliza dos campos de presión en lugar de tres. |
| Temporal tiling | Se avanzan varios pasos temporales sobre cada bloque, que se desplaza dos puntos por paso para respetar las dependencias. |
| Alineamiento de memoria | Los campos de presión se alinean a 64 bytes, el tamaño habitual de una línea de caché. |

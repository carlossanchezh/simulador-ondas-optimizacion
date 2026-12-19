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

- $p$: presión acústica o campo de ondas.
- $t$: tiempo.
- $x,y,z$: coordenadas espaciales.
- $c(x,y,z)$: velocidad de propagación de la onda, variable según la posición.

> [!NOTE]
> Las tres derivadas espaciales representan cómo varía la onda en cada dirección.

### Discretización mediante diferencias finitas

La ecuación de onda se resuelve aproximando sus derivadas espaciales y temporales mediante el método de **diferencias finitas**.

Para aproximar la variación espacial de la presión entre los puntos de la malla, se utiliza una aproximación de **cuarto orden**. Por ejemplo, en la dirección X:

<br>

$$
\frac{\partial^2 p}{\partial x^2} \approx \frac{ -p_{i-2,j,k}+16p_{i-1,j,k} -30p_{i,j,k}+16p_{i+1,j,k} -p_{i+2,j,k} }{12\Delta x^2}
$$

Donde:

- $p_{i,j,k}$: valor de la presión en el punto actual de la malla.
- $p_{i-1,j,k}$ y $p_{i+1,j,k}$: valores de presión en los puntos vecinos de la dirección X.
- $p_{i-2,j,k}$ y $p_{i+2,j,k}$: valores de presión en los puntos a dos posiciones del punto actual.
- $i,j,k$: índices espaciales de la malla en las direcciones X, Y y Z.
- $\Delta x$: distancia entre puntos consecutivos de la malla en la dirección X.

> [!NOTE]
> La misma aproximación se aplica en las direcciones Y y Z.

Para aproximar la evolución de la presión entre instantes de tiempo, se utiliza una aproximación de **segundo orden**:

<br>

$$
\frac{\partial^2 p}{\partial t^2} \approx \frac{ p_{i,j,k}^{n+1}-2p_{i,j,k}^{n}+p_{i,j,k}^{n-1} }{\Delta t^2}
$$

Donde:

- $p_{i,j,k}^{n}$: valor de la presión en el punto actual de la malla e instante de tiempo actual.
- $p_{i,j,k}^{n+1}$: valor de la presión en el siguiente instante de tiempo.
- $p_{i,j,k}^{n-1}$: valor de la presión en el instante de tiempo anterior.
- $n$: índice del instante temporal.
- $\Delta t$: intervalo de tiempo entre dos instantes consecutivos.

Sustituyendo las aproximaciones espaciales y temporales en la ecuación de onda original y despejando la presión del siguiente instante, se obtiene la **ecuación de actualización temporal**:

<br>

$$
p_{i,j,k}^{n+1}=2p_{i,j,k}^{n}-p_{i,j,k}^{n-1}+ c_{i,j,k}^{2}\Delta t^2 (\nabla_h^2p^n)_{i,j,k}
$$

Donde:

- $p_{i,j,k}^{n}$: valor de la presión en el instante de tiempo actual.
- $p_{i,j,k}^{n+1}$: valor de la presión en el siguiente instante de tiempo.
- $p_{i,j,k}^{n-1}$: valor de la presión en el instante de tiempo anterior.
- $n$: índice del instante temporal.
- $c_{i,j,k}$: velocidad de propagación de la onda en el punto actual de la malla.
- $\Delta t$: intervalo de tiempo entre dos instantes consecutivos.
- $(\nabla_h^2p^n)_{i,j,k}$: laplaciano espacial discretizado en el punto y el instante actual.

El **laplaciano espacial discretizado** se calcula sumando las aproximaciones de cuarto orden en las tres direcciones espaciales:

<br>

$$
\begin{aligned} (\nabla_h^2p^n)_{i,j,k}={}& \frac{ -p_{i-2,j,k}^{n} +16p_{i-1,j,k}^{n} -30p_{i,j,k}^{n} +16p_{i+1,j,k}^{n} -p_{i+2,j,k}^{n} }{12\Delta x^2} \\[6pt]&+ \frac{ -p_{i,j-2,k}^{n} +16p_{i,j-1,k}^{n} -30p_{i,j,k}^{n} +16p_{i,j+1,k}^{n} -p_{i,j+2,k}^{n} }{12\Delta y^2} \\[6pt]&+ \frac{ -p_{i,j,k-2}^{n} +16p_{i,j,k-1}^{n} -30p_{i,j,k}^{n} +16p_{i,j,k+1}^{n} -p_{i,j,k+2}^{n} }{12\Delta z^2} \end{aligned}
$$

Donde:

- $(\nabla_h^2p^n)_{i,j,k}$: laplaciano espacial discretizado en el punto actual.
- $\Delta x$: distancia entre puntos consecutivos de la malla en el eje X.
- $\Delta y$: distancia entre puntos consecutivos de la malla en el eje Y.
- $\Delta z$: distancia entre puntos consecutivos de la malla en el eje Z.
- $p^n_{i\pm1,j,k}$, $p^n_{i,j\pm1,k}$ y $p^n_{i,j,k\pm1}$: valores de presión vecinos en el instante actual.
- $p^n_{i\pm2,j,k}$, $p^n_{i,j\pm2,k}$ y $p^n_{i,j,k\pm2}$: valores de presión a dos posiciones en el instante actual.
- $n$: instante temporal en el que se calcula el laplaciano.

### Estabilidad numérica

El paso temporal $\Delta t$ se selecciona respetando la **condición de estabilidad CFL** (*Courant-Friedrichs-Lewy*), teniendo en cuenta el tamaño de la malla espacial y la velocidad máxima de propagación del medio:

<br>

$$
\Delta t \leq \frac{\sqrt{3}} {2c_{\max} \sqrt{ \frac{1}{\Delta x^2} +\frac{1}{\Delta y^2} +\frac{1}{\Delta z^2} }}
$$

Donde:

- $\Delta t$: intervalo de tiempo entre dos instantes consecutivos.
- $c_{\max}$: velocidad máxima de propagación de la onda en el medio.
- $\Delta x$: distancia entre dos puntos consecutivos de la malla en el eje X.
- $\Delta y$: distancia entre dos puntos consecutivos de la malla en el eje Y.
- $\Delta z$: distancia entre dos puntos consecutivos de la malla en el eje Z.

Esta condición establece un límite para el paso temporal y permite mantener la estabilidad numérica de la simulación.

> [!NOTE]
> En la implementación se aplica un factor de seguridad de 0,9 sobre el límite temporal calculado para utilizar un paso de tiempo más conservador.

### Fuente de excitación

La propagación de las ondas se inicia mediante una **fuente puntual** que introduce una perturbación en el medio. Para modelar esta fuente se utiliza la **función de Ricker**, que permite generar un pulso con una forma de onda adecuada para simular una excitación acústica:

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

### Implementación y optimización

El simulador está desarrollado en **C** y toma como referencia implementaciones de propagación de ondas mediante diferencias finitas, como *FD3D*.

Se desarrollan tres implementaciones del simulador:

- **Línea Base:** implementación inicial del algoritmo de propagación de ondas, que sirve como **referencia de rendimiento** para evaluar las mejoras posteriores.

- **Optimización secuencial:** implementación que aplica **técnicas de optimización secuencial** para mejorar el rendimiento del algoritmo.

- **Optimización paralela:** implementación que utiliza **OpenMP** para distribuir los cálculos entre varios hilos de ejecución y aprovechar los núcleos del procesador.

Las tres implementaciones permiten **comparar el rendimiento** de las diferentes estrategias y evaluar las mejoras obtenidas mediante las técnicas de optimización.
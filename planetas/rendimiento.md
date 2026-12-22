# Planetas: tiempos por paso desde el código C

Texto sin revisar. Las cifras son de una sola máquina, compartida con otros procesos.

## Cómo se mide

```
OPENBLAS_NUM_THREADS=1 python planetas/bench.py tabla --tandas 3
```

La orden tarda alrededor de un minuto y necesita numpy, numba y gcc.

- Un paso es un paso de Verlet, con dos evaluaciones de la fuerza. No se cuentan la compilación, la escritura de resultados ni el cálculo de la energía.
- Cada cifra es el mínimo de varias repeticiones.
- El C son las funciones `Evoluciona_dt` y `Calcula_Fuerza` de `N_particulas.c`, sin cambios, con el programa principal de medida de `motor.c`.
- Los ejemplos en Python son los ficheros originales. `ejemplos.py` cambia `N_par`, quita la llamada a `main()` y llama a sus funciones.
- Las versiones `numba`, `numba-n3` y `numba-prange` están en `nbody.py`. `n3` indica que usa la tercera ley de Newton y calcula cada par una sola vez.
- Equipo: Intel i9-11900 (8 núcleos, 16 CPU lógicas), gcc 15.2, Python 3.14.4, numpy 2.5.5, numba 0.68.1, capa de hilos tbb, como máximo 4 hilos. La carga del sistema durante la medida era de 10.

## Tabla

| versión | N=100: µs/paso | veces C | N=1000: µs/paso | veces C |
|---|---:|---:|---:|---:|
| C -O3 (`N_particulas.c`) | 102 | 1 | 10300 | 1 |
| C -O0 | 351 | 3.44 | 34800 | 3.39 |
| C -O3 -march=native | 101 | 0.99 | 9920 | 0.97 |
| Python puro (`N_particulas.py`) | 7550 | 74 | 784000 | 76 |
| numpy (`N_p_numpy.py`) | 352 | 3.45 | 48400 | 4.71 |
| numpy con numba (`N_p_numpy_jit.py`) | 149 | 1.46 | 53200 | 5.17 |
| numba (`N_particulas_jit.py`) | 102 | 1.00 | 10200 | 0.99 |
| numba (`nbody.py`) | 95 | 0.93 | 9470 | 0.92 |
| numba, tercera ley | 54 | 0.53 | 5270 | 0.51 |
| `N_particulas_jit.py` con prange, 2 hilos | 59 | 0.58 | 5150 | 0.50 |
| `N_particulas_jit.py` con prange, 4 hilos | 46 | 0.45 | 4930 | 0.48 |
| numba prange, 2 hilos | 59 | 0.58 | 5030 | 0.49 |
| numba prange, 4 hilos | 45 | 0.44 | 2830 | 0.28 |
| numba prange, tercera ley, 2 hilos | 41 | 0.40 | 3210 | 0.31 |
| numba prange, tercera ley, 4 hilos | 37 | 0.36 | 1690 | 0.16 |

## Lectura

- El bucle explícito compilado por numba tarda lo mismo que el C con -O3.
- numpy es unas 3,5 veces más lento que C con 100 cuerpos y unas 4,7 veces con 1000. Cada evaluación de la fuerza crea matrices temporales de tamaño N×N y 3×N×N; con N=1000 estas últimas ocupan 24 MB, más que la caché L3 (16 MB). Aplicar numba a ese código vectorizado ayuda con N=100 y no con N=1000.
- La tercera ley reduce el tiempo en serie a poco más de la mitad.
- Las filas con varios hilos y N=1000 son las más sensibles a la carga. En cuatro ejecuciones de la tabla, el caso de 4 hilos con tercera ley dio entre 1,7 y 3,4 ms, y `numba prange` con 4 hilos entre 2,8 y 5,6 ms. El C en serie varió entre 10,3 y 11,3 ms. La fila de `N_particulas_jit.py` con prange y 4 hilos muestra el mismo efecto: los 4,9 ms de la tabla bajaron a 2,75 ms en otra ejecución, a la par de `numba prange` (2,78 ms).

## Comparación con las cifras del issue #1

El programa original da 200×1000 = 200000 pasos con 100 cuerpos. La segunda columna multiplica el tiempo por paso medido aquí por ese número, así que omite la compilación y la escritura.

| programa (Verlet) | issue #1, otra máquina (s) | este equipo, extrapolado (s) |
|---|---:|---:|
| `N_particulas.py` | 4155 | 1510 |
| `N_particulas_jit.py` | 24,6 | 20 |
| `N_p_numpy_jit.py` | 42,1 | 30 |
| `N_p_numpy.py` | 85,3 | 70 |

El issue da para C unos 12 s con Euler, que evalúa la fuerza una vez por paso, y entre 40 y 50 s con -O0. Aquí el C con Verlet da 20 s con -O3 y la razón entre -O0 y -O3 es 3,4. La razón entre Python puro y numba baja de 169 en el issue a 74 aquí; el issue no indica su versión de Python.

## ¿Se pueden paralelizar los ejemplos con numba?

| ejemplo | resultado |
|---|---|
| `N_particulas.py` | Python puro. `prange` solo actúa en código compilado, así que antes hay que pasar a numba. |
| `N_particulas_jit.py` | Sí, con dos cambios en `Calcula_Fuerza`: `@njit(parallel=True)` y `prange` en el bucle sobre `i`. |
| `N_p_numpy.py` | numpy solo, sin bucle que anotar. |
| `N_p_numpy_jit.py` | No. Con el `parallel=True` que trae comentado falla la compilación (`TypingError`): numba no consigue tipar la expresión con `np.expand_dims` al convertirla en bucles paralelos. |

En `N_particulas_jit.py` el cambio es seguro porque cada iteración escribe solo `Fx[i]`, `Fy[i]` y `Fz[i]`. Los ficheros originales quedan como estaban: `ejemplos.carga(nombre, n, paralelo=True)` aplica los cambios al cargarlos.

El ejemplo en C con hilos, `par_g.c`, tiene una condición de carrera: cada hilo actualiza `x[i]` mientras los demás todavía leen las posiciones para calcular sus fuerzas.

## Tercera ley sin condiciones de carrera

Con la tercera ley, la iteración `i` suma en `F[:, i]` y resta en `F[:, j]`. Un `prange` directo sobre `i` hace que dos hilos escriban la misma componente a la vez. Se probó esa versión con 4 hilos y posiciones aleatorias: las 200 evaluaciones fueron erróneas, con N=100 y con N=1000, y el error relativo máximo llegó a 0,87 o más.

`fuerza_n3_prange` reparte las filas en tantos trozos como hilos. Cada trozo acumula en su propia copia `Fp[t]` y las copias se suman en serie al final. Las filas se reparten cíclicamente (`t, t+p, t+2p, ...`) porque la fila `i` tiene `N-1-i` pares. Cuesta una memoria de `3 p N` números y una suma de ese tamaño en cada evaluación.

## ¿Las trayectorias son las mismas?

`pytest planetas` compara, tras 50 o 200 pasos, los ejemplos en Python, `N_particulas_jit.py` con `prange`, el C con tres juegos de opciones y las cuatro versiones de `nbody.py` con 1 a 4 hilos. La tolerancia es 1e-12 en posiciones y 1e-10 en velocidades, relativas al valor máximo. También compara con la salida del `N_particulas.c` sin modificar tras 1000 pasos, con los 6 decimales que imprime, y repite 500 veces la fuerza paralela con tercera ley para comprobar que el resultado es idéntico.

## Cuándo compensa usar p hilos

```
OPENBLAS_NUM_THREADS=1 python planetas/bench.py umbral     # unos 50 s
```

### Modelo

Es el modelo habitual de coste de un bucle paralelo. En serie el tiempo por paso es $a N^2$. Con `p` hilos el trabajo se divide entre `p` y se añade el coste de arrancar y sincronizar los hilos, que crece con `p`:

$$T(N,p) = \frac{a N^2}{p} + b p$$

Usar `p` hilos gana a la versión en serie cuando $T(N,p) < a N^2$, es decir, para

$$N > N^{\ast}(p) = p \sqrt{\frac{b}{a (p-1)}}$$

Para un `N` dado, derivando respecto de `p` se obtiene el número de hilos óptimo:

$$p_{opt} = N \sqrt{\frac{a}{b}}$$

### Medida

Tiempos en µs por paso, con la fuerza completa (`numba` frente a `numba-prange`):

| N | serie | p=1 | p=2 | p=3 | p=4 |
|---:|---:|---:|---:|---:|---:|
| 8 | 0.65 | 2.66 | 4.59 | 7.74 | 10.4 |
| 16 | 2.55 | 4.40 | 7.25 | 10.6 | 11.8 |
| 32 | 10.1 | 11.8 | 14.1 | 15.6 | 17.2 |
| 48 | 22.4 | 24.1 | 20.8 | 21.8 | 21.8 |
| 64 | 39.7 | 41.9 | 29.9 | 28.3 | 28.4 |
| 96 | 89.3 | 91.7 | 55.0 | 45.9 | 43.0 |
| 128 | 160 | 160 | 91.2 | 71.0 | 63.1 |
| 256 | 645 | 641 | 340 | 242 | 199 |
| 1024 | 10100 | 10100 | 5230 | 3690 | 2900 |

Con tercera ley (`numba-n3` frente a `numba-prange-n3`):

| N | serie | p=1 | p=2 | p=3 | p=4 |
|---:|---:|---:|---:|---:|---:|
| 8 | 0.40 | 2.65 | 4.96 | 7.85 | 11.1 |
| 16 | 1.42 | 3.90 | 7.08 | 10.4 | 12.2 |
| 32 | 5.62 | 8.66 | 12.8 | 14.1 | 16.4 |
| 48 | 12.7 | 16.0 | 17.5 | 19.0 | 21.0 |
| 64 | 22.6 | 25.7 | 22.9 | 23.4 | 25.6 |
| 96 | 49.9 | 54.8 | 38.5 | 35.9 | 35.0 |
| 128 | 87.8 | 107 | 60.6 | 50.2 | 47.9 |
| 256 | 351 | 376 | 211 | 161 | 133 |
| 1024 | 5590 | 6210 | 3200 | 2320 | 1840 |

El ajuste da:

| fuerza | a (ns) | b (µs por hilo) |
|---|---:|---:|
| completa | 9.8 | 3.4 |
| tercera ley | 5.4 | 3.6 |

Número de cuerpos a partir del cual `p` hilos ganan a la versión en serie:

| p | completa: modelo simple | completa: medido | tercera ley: modelo simple | tercera ley: medido |
|---:|---:|---:|---:|---:|
| 2 | 37 | 45 | 51 | 65 |
| 3 | 40 | 47 | 54 | 67 |
| 4 | 43 | 47 | 59 | 71 |

El valor medido se interpola en log N entre los tamaños probados. En otra ejecución salió 44, 47 y 52 para la fuerza completa y 64, 72 y 72 con tercera ley: hay que leerlo con un margen de unos pocos cuerpos.

### Hasta dónde vale el modelo

- El orden de magnitud y la tendencia del umbral salen bien. El valor medido queda entre un 10 % y un 30 % por encima del modelo simple.
- El óptimo predicho para la fuerza completa es $p_{opt} \approx 2.6$ con N=48 y 3.4 con N=64. Las medidas dan el mínimo en 2 y en 3 hilos.
- La aceleración con N grande es menor que `p`: con 4 hilos el ajuste siguiente da $a/d_4$ = 3,3 (completa) y 2,8 (tercera ley), y con N=1024 se midió 3,5 y 3,0. Un ajuste mejor deja libres los dos coeficientes para cada `p`, $T = d_p N^2 + c_p$:

| p | completa: d_p (ns), c_p (µs) | tercera ley: d_p (ns), c_p (µs) |
|---:|---:|---:|
| 2 | 5.42, 5.4 | 3.36, 6.1 |
| 3 | 3.76, 9.4 | 2.42, 9.9 |
| 4 | 2.98, 12.0 | 1.92, 12.9 |

  Con él el umbral es 35, 40 y 42 (completa) y 54, 57 y 61 (tercera ley), casi igual que con el modelo simple. La diferencia con lo medido está cerca del cruce, donde las dos curvas son casi paralelas y el ruido mueve mucho el punto de corte.
- Con un solo hilo, `prange` ya cuesta unos 2 µs por paso (dos regiones paralelas).
- La tercera ley divide `a` casi por dos y deja `b` igual, así que el umbral sube en un factor cercano a $\sqrt{2}$.

### En la práctica

En este equipo, por debajo de unos 70 cuerpos conviene la versión en serie con tercera ley. Hacia 100 cuerpos los hilos ya ganan, y con 1000 cuerpos `numba-prange-n3` con 4 hilos es la versión más rápida de las medidas. Los valores de `a` y `b` dependen de la máquina, de la carga y de la capa de hilos: en otro equipo hay que repetir `bench.py umbral`. No se midió con más de 4 hilos.

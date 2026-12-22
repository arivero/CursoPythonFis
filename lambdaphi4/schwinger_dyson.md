# Ejercicio: una variable de control de Schwinger-Dyson

Texto sin revisar. La identidad de Schwinger-Dyson y su uso como variable de control son resultados conocidos ([Fernandez y Martin-Mayor, Phys. Rev. E 79, 051109 (2009)](https://arxiv.org/abs/0904.3415)); lo propio de este repositorio es su escritura en la normalización de `medidas.py`, las pruebas y las cifras medidas.

Código: `sd_control.py` (identidad y covarianzas), `sd_estudio.py` (simulaciones cortas), `test_sd_control.py` (pruebas).

## Acción e identidad

La razón de aceptación de `update.py` corresponde, en la red periódica de $V=L^3$ sitios y $d=3$, a

$$
S(\phi)=\sum_x\left(\phi_x^2+\lambda\phi_x^4\right)-\kappa\sum_{\langle x,y\rangle}\phi_x\phi_y ,
$$

con cada enlace contado una vez. La medida es normalizable si $\lambda>0$, o si $\lambda=0$ y la forma cuadrática es definida positiva (basta $\lvert\kappa\rvert<1/d$).

La integral de una derivada total se anula:

$$
0=\int d\phi\,\frac{\partial}{\partial\phi_x}\left(\phi_x e^{-S}\right)
=\int d\phi\,\left(1-\phi_x\frac{\partial S}{\partial\phi_x}\right)e^{-S},
$$

y como

$$
\frac{\partial S}{\partial\phi_x}=2\phi_x+4\lambda\phi_x^3-\kappa\sum_{y\sim x}\phi_y ,
$$

donde la suma recorre los $2d$ vecinos $y$ de $x$, resulta, para cada sitio,

$$
\left\langle 2\phi_x^2+4\lambda\phi_x^4-\kappa\,\phi_x\sum_{y\sim x}\phi_y\right\rangle=1 .
$$

Las medidas del programa son $E_c$ (suma sobre enlaces dividida por $dV$), $E_2$ y $E_4$ (promedios de $\phi^2$ y $\phi^4$). Al sumar sobre sitios cada enlace aparece dos veces, así que

$$
\frac1V\sum_x\phi_x\sum_{y\sim x}\phi_y=2d\,E_c .
$$

Promediando sobre los sitios,

$$
C=2E_2+4\lambda E_4-2d\kappa E_c-1,\qquad\langle C\rangle=0 .
$$

Para cualquier observable $A$ y un coeficiente fijo $\beta$, la combinación $A-\beta C$ tiene la misma esperanza que $A$.

La sexta medida, `SD`, es otra identidad exacta (cambio de signo de un solo campo): el promedio de $\exp(-2\kappa\phi_x\sum_{y\sim x}\phi_y)$ vale 1. Se conserva como diagnóstico independiente.

## Coeficiente óptimo con muestras correlacionadas

En una cadena de Markov estacionaria con teorema central del límite y covarianzas sumables, la varianza de la media de $N$ medidas es asintóticamente $\Gamma/N$, con

$$
\Gamma_{UV}=\sum_{k=-\infty}^{\infty}\mathrm{Cov}(U_0,V_k).
$$

$\Gamma_{AC}$ es simétrica por estacionariedad, de modo que la varianza de $A-\beta C$ es $\Gamma_{AA}-2\beta\Gamma_{AC}+\beta^2\Gamma_{CC}$. Si $\Gamma_{CC}>0$, el mínimo está en

$$
\beta_*=\frac{\Gamma_{AC}}{\Gamma_{CC}},\qquad\Gamma_{\min}=\Gamma_{AA}-\frac{\Gamma_{AC}^2}{\Gamma_{CC}} .
$$

La covarianza a tiempo igual da el óptimo de muestras independientes, que puede diferir de $\beta_*$.

Estimación usada: medias de bloques contiguos, $\Gamma_{UV}\approx b\,\mathrm{Cov}(\bar U_b,\bar V_b)$, con $b=100$ medidas. El bloque debe ser mucho mayor que el tiempo de autocorrelación, y el número de bloques grande; `sd_estudio.py` imprime el resultado para varios $b$.

$\beta$ se ajusta en una serie piloto (otra semilla, con su propia termalización) y queda fijo en la serie de producción. Ajustar y evaluar sobre la misma cadena finita introduce un sesgo, pequeño para cadenas largas. La semilla distinta y la termalización propia dan independencia en la práctica; la estacionariedad se comprueba comparando las dos mitades de la producción.

Una media de $C$ significativamente distinta de cero indica un problema (termalización, generador de números aleatorios, normalización) que hay que investigar.

## Casos de varianza cero

Con $\kappa=\lambda=0$ cada campo es gaussiano de varianza $1/2$, y con $\beta=1/2$

$$
E_2-\tfrac12\left(2E_2-1\right)=\tfrac12
$$

en cada configuración. Lo mismo ocurre con $\lambda=0$ y cualquier $\kappa$ para la densidad de acción $A=E_2-d\kappa E_c$.

Alcance de la primera prueba: comprueba el término $2E_2-1$. Como $\kappa$ y $\lambda$ son cero, un error en los coeficientes de $E_c$ o de $E_4$ pasa inadvertido, y la igualdad se cumple aunque el muestreador esté mal. Las pruebas añaden por ello, con acoplos no nulos:

1. la identidad de Euler configuración a configuración, $\sum_x\phi_x\,\partial S/\partial\phi_x=V(C+1)$, con $S$ programada aparte;
2. la integración numérica en la red $2^3$ (8 variables, cuadratura de Gauss-Legendre), con $\lambda>0$;
3. la solución gaussiana por suma sobre momentos ($\lambda=0$), comparada con la cuadratura y con el muestreador.

## Resultados de una ejecución corta

$L=8$, $\kappa=0.3$, $\lambda=0.5$, 5 barridos entre medidas, piloto de 2000 medidas y producción de 6000. `delta` es el salto de Metropolis (0.2 es el valor del fichero `input`).

| delta | observable | error sin control | error con control | Var(A)/Var(A - beta C), bloques | ídem, 24 cadenas de 400 |
| --- | --- | --- | --- | --- | --- |
| 0.2 | E_c | 0.00040 | 0.00038 | 1.10 | 1.15 |
| 0.2 | E2 | 0.00063 | 0.00019 | 10.6 | 17.5 |
| 0.2 | E4 | 0.00078 | 0.00022 | 12.5 | 13.1 |
| 2.0 | E_c | 0.00012 | 0.00012 | 0.99 | 0.99 |
| 2.0 | E2 | 0.00022 | 0.00008 | 7.5 | 8.9 |
| 2.0 | E4 | 0.00032 | 0.00008 | 17.2 | 10.6 |

Para $E_2$ y $E_4$ la barra de error se divide por un factor entre 2.7 y 4 en la estimación por bloques (3 a 4.2 con las 24 cadenas); para $E_c$ la ganancia es nula o muy pequeña. Los cocientes de varianzas tienen incertidumbres grandes (decenas de por ciento, con 60 bloques o 24 cadenas). Son valores de estos acoplos y este volumen; en otros hay que medirlos.

Coste por medida en la máquina de la prueba: unos 0.2 ms de barridos compilados con numba y 0.9 ms de `Medida()` en Python. $C$ sale de cantidades ya medidas, así que el coste añadido es despreciable y la ganancia en precisión por segundo coincide con la de la tabla. La columna final de `sd_estudio.py` da el error tras un segundo de cálculo, $\sqrt{\Gamma\,t}$, con $t$ el tiempo por medida.

Velocidad y precisión:

- El barrido interpretado (`py_func`) es unas 60 veces más lento que el compilado. Muestrea la misma distribución, así que numba cambia $t$ y deja $\Gamma$ igual. La primera llamada incluye además la compilación (unas décimas de segundo).
- Con `delta=0.2` y `delta=2.0` un barrido cuesta lo mismo, y el error de $E_2$ por segundo pasa de 0.0016 a 0.0006: el tiempo de autocorrelación baja de unas 4.5 medidas a unas 0.5. Más barridos por segundo pueden dar la misma física con menos precisión si cada barrido mueve poco los campos.

## Para hacer

```sh
cd lambdaphi4
python sd_estudio.py --cadenas 24   # tarda alrededor de un minuto
cd .. && pytest lambdaphi4
```

1. Deducir $C$ a partir de la acción y explicar el factor $2d$.
2. Cambiar `--kappa` y `--lam` y ver cómo varía la ganancia.
3. Cambiar `--bloque` y estudiar la estabilidad de $\beta_*$.
4. Explicar por qué $E_c$ apenas mejora: estimar la correlación entre $E_c$ y $C$.

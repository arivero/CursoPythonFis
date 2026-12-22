# CursoPythonFis

Este repositorio contiene materiales para el módulo de programacion en Python
del curso de [Métodos matemáticos y computacionales en cosmología, astrofísica y física de partículas](https://estudios.unizar.es/estudio/asignatura?anyo_academico=2021&asignatura_id=68351&estudio_id=20210719&centro_id=100&plan_id_nk=628).

Los cuadernos ejecutados cada dia se encuentran en la carpeta *sesiones*


## Ejercicio: variable de control de Schwinger-Dyson

[lambdaphi4/schwinger_dyson.md](lambdaphi4/schwinger_dyson.md) combina las medidas E_c, E2 y E4 del programa lambda phi^4 para reducir el error estadístico. El método es estándar; lo propio del repositorio es la identidad en la normalización del código, sus pruebas y las cifras de una ejecución corta. Texto sin revisar.

## Planetas: tiempos y paralelismo

[planetas/rendimiento.md](planetas/rendimiento.md) compara el problema de N cuerpos en C, numpy, numba y numba con `prange`, y estima a partir de cuántos cuerpos compensa usar varios hilos. Las pruebas se ejecutan con `pytest planetas`. Texto sin revisar.

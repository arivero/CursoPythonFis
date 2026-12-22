"""El problema de los planetas con numba: serie, prange y tercera ley de Newton.

Las condiciones iniciales y el Verlet (dos evaluaciones de la fuerza por paso)
son los de N_particulas.c. r, v y F tienen forma (3, n).

Todas las fuerzas tienen la firma (r, M, F, Fp). Fp, de forma (trozos, 3, n),
es memoria de trabajo que solo usa fuerza_n3_prange.

    python nbody.py --variante numba-prange --hilos 4 -n 1000 --pasos 1000
"""
from math import sin, sqrt

import numba
import numpy as np
from numba import njit, prange

G = 1000.0
EPS = 1.0
H = 1e-4


def estado_inicial(n):
    """M, r, v en el sistema del centro de masas, como en N_particulas.c."""
    M = 1.0 + np.arange(n)
    r = np.empty((3, n))
    v = np.empty((3, n))
    for i in range(n):
        r[:, i] = n * i + 10, 68 * sqrt(i) + 13, n * sin(6.28 * i / n) + 18
        v[:, i] = i / (10 * n)
        v[1, i] *= 2
    p = np.zeros(3)
    masa = 0.0
    for i in range(n):  # suma en el mismo orden que el C
        p += M[i] * v[:, i]
        masa += M[i]
    v -= (p / masa)[:, None]
    return M, r, v


@njit
def _fila(i, r, M, F):
    """Fuerza total sobre i. Solo escribe F[:, i]."""
    fx = fy = fz = 0.0
    for j in range(M.size):
        if i == j:
            continue
        dx = r[0, i] - r[0, j]
        dy = r[1, i] - r[1, j]
        dz = r[2, i] - r[2, j]
        r2 = EPS + dx * dx + dy * dy + dz * dz
        r3 = r2 * sqrt(r2)
        fx -= G * M[i] * M[j] * dx / r3
        fy -= G * M[i] * M[j] * dy / r3
        fz -= G * M[i] * M[j] * dz / r3
    F[0, i] = fx
    F[1, i] = fy
    F[2, i] = fz


@njit
def _pares(i, r, M, F):
    """Pares (i, j>i) con la tercera ley. Escribe F[:, i] y F[:, j]."""
    for j in range(i + 1, M.size):
        dx = r[0, i] - r[0, j]
        dy = r[1, i] - r[1, j]
        dz = r[2, i] - r[2, j]
        r2 = EPS + dx * dx + dy * dy + dz * dz
        r3 = r2 * sqrt(r2)
        fx = G * M[i] * M[j] * dx / r3
        fy = G * M[i] * M[j] * dy / r3
        fz = G * M[i] * M[j] * dz / r3
        F[0, i] -= fx
        F[1, i] -= fy
        F[2, i] -= fz
        F[0, j] += fx
        F[1, j] += fy
        F[2, j] += fz


@njit
def fuerza_serie(r, M, F, Fp):
    for i in range(M.size):
        _fila(i, r, M, F)


@njit(parallel=True)
def fuerza_prange(r, M, F, Fp):
    # sin carrera: cada iteracion escribe solo su columna F[:, i]
    for i in prange(M.size):
        _fila(i, r, M, F)


@njit
def fuerza_n3(r, M, F, Fp):
    F[:, :] = 0.0
    for i in range(M.size):
        _pares(i, r, M, F)


@njit(parallel=True)
def fuerza_n3_prange(r, M, F, Fp):
    # Un prange sobre i que escribiera en F[:, j] seria una carrera. Aqui cada
    # trozo t acumula en su copia Fp[t]; la suma final es en serie.
    trozos = Fp.shape[0]
    for t in prange(trozos):
        for c in range(3):
            for i in range(M.size):
                Fp[t, c, i] = 0.0
        # reparto ciclico: las filas cortas y largas quedan equilibradas
        for i in range(t, M.size, trozos):
            _pares(i, r, M, Fp[t])
    # bucles explicitos: con parallel=True una operacion de vectores abriria
    # otra region paralela
    for c in range(3):
        for i in range(M.size):
            suma = 0.0
            for t in range(trozos):
                suma += Fp[t, c, i]
            F[c, i] = suma


def _integrador(fuerza):
    @njit
    def avanza(r, v, M, Fp, pasos):
        F = np.empty_like(r)
        vm = np.empty_like(v)
        for _ in range(pasos):
            fuerza(r, M, F, Fp)
            for i in range(M.size):
                for c in range(3):
                    vm[c, i] = v[c, i] + 0.5 * F[c, i] * H / M[i]
                    r[c, i] += H * vm[c, i]
            fuerza(r, M, F, Fp)
            for i in range(M.size):
                for c in range(3):
                    v[c, i] = vm[c, i] + 0.5 * F[c, i] * H / M[i]

    return avanza


FUERZAS = {"numba": fuerza_serie, "numba-n3": fuerza_n3,
           "numba-prange": fuerza_prange, "numba-prange-n3": fuerza_n3_prange}
_AVANZA = {nombre: _integrador(f) for nombre, f in FUERZAS.items()}


def memoria_trabajo(n):
    return np.empty((numba.get_num_threads(), 3, n))


def avanza(variante, r, v, M, pasos):
    """Avanza r y v (in situ) con los hilos fijados por numba."""
    _AVANZA[variante](r, v, M, memoria_trabajo(M.size), pasos)


@njit
def energia(r, v, M):
    cinetica = potencial = 0.0
    for i in range(M.size):
        for j in range(M.size):
            if i == j:
                continue
            r2 = EPS
            for c in range(3):
                r2 += (r[c, i] - r[c, j]) * (r[c, i] - r[c, j])
            potencial -= G * M[i] * M[j] / sqrt(r2) / 2.0
        for c in range(3):
            cinetica += 0.5 * M[i] * v[c, i] * v[c, i]
    return cinetica, potencial


def main():
    import argparse
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--variante", choices=FUERZAS, default="numba")
    p.add_argument("--hilos", type=int, default=2)
    p.add_argument("-n", type=int, default=100)
    p.add_argument("--pasos", type=int, default=1000)
    a = p.parse_args()
    if a.n < 1 or a.pasos < 0:
        p.error("hace falta -n >= 1 y --pasos >= 0")
    if not 1 <= a.hilos <= numba.config.NUMBA_NUM_THREADS:
        p.error(f"--hilos va de 1 a {numba.config.NUMBA_NUM_THREADS}")
    numba.set_num_threads(a.hilos)
    M, r, v = estado_inicial(a.n)
    avanza(a.variante, r, v, M, a.pasos)
    cinetica, potencial = energia(r, v, M)
    print(f"t={a.pasos * H:g} T={cinetica:f} V={potencial:f} "
          f"E={cinetica + potencial:f}")


if __name__ == "__main__":
    main()

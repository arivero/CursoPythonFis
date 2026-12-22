"""Tiempos por paso de los ejemplos de planetas. Ver rendimiento.md.

    OPENBLAS_NUM_THREADS=1 python planetas/bench.py tabla     # alrededor de 1 min o menos
    OPENBLAS_NUM_THREADS=1 python planetas/bench.py umbral    # alrededor de 1 min o menos

Cada cifra es el minimo de varias repeticiones repartidas en varias tandas,
con la compilacion ya hecha.
"""
import argparse
import os
import shutil
import tempfile
from time import perf_counter

os.environ.setdefault("NUMBA_NUM_THREADS", str(min(4, os.cpu_count())))

import numba  # noqa: E402
import numpy as np  # noqa: E402

import ejemplos  # noqa: E402
import nbody  # noqa: E402


def mide(avanza, n, segundos, repeticiones=3):
    """Segundos por paso de avanza(r, v, M, pasos)."""
    M, r, v = nbody.estado_inicial(n)
    avanza(r.copy(), v.copy(), M, 1)  # compilacion

    def cronometra(pasos):
        r1, v1 = r.copy(), v.copy()
        t = perf_counter()
        avanza(r1, v1, M, pasos)
        return (perf_counter() - t) / pasos

    pasos = 1
    while (t1 := cronometra(pasos)) * pasos < segundos / 4:
        pasos *= 4
    pasos = max(1, round(segundos / t1))
    return min(cronometra(pasos) for _ in range(repeticiones))


def mide_c(exe, segundos, repeticiones=3):
    pasos = 16
    while (t1 := ejemplos.corre_c(exe, pasos)[0]) * pasos < segundos / 4:
        pasos *= 4
    pasos = max(1, round(segundos / t1))
    return min(ejemplos.corre_c(exe, pasos)[0] for _ in range(repeticiones))


def numba_de(variante):
    return lambda r, v, M, pasos: nbody.avanza(variante, r, v, M, pasos)


def cabecera():
    print(f"numpy {np.__version__}, numba {numba.__version__}, "
          f"hilos maximos {numba.config.NUMBA_NUM_THREADS}, "
          f"carga del sistema {os.getloadavg()[0]:.1f} "
          f"en {os.cpu_count()} CPU logicas")


def tabla(a, tmp):
    hilos = [p for p in (2, 4) if p <= numba.config.NUMBA_NUM_THREADS]
    res = {}

    def anota(clave, n, t):
        res[clave, n] = min(t, res.get((clave, n), t))

    # La tabla entera se repite: se anota el minimo de todas las tandas.
    for _ in range(a.tandas):
        for n in a.n:
            for nombre, opciones in (("C -O3", ("-O3",)),
                                     ("C -O0", ("-O0",)),
                                     ("C -O3 -march=native",
                                      ("-O3", "-march=native"))):
                anota(nombre, n, mide_c(ejemplos.compila_c(tmp, n, opciones),
                                        a.segundos, 2))
            for nombre in ejemplos.PYTHON:
                anota(nombre, n, mide(ejemplos.carga(nombre, n), n,
                                      a.segundos, 2))
            jit = ejemplos.carga("N_particulas_jit", n, paralelo=True)
            for p in hilos:
                numba.set_num_threads(p)
                anota(f"N_particulas_jit con prange, p={p}", n,
                      mide(jit, n, a.segundos, 2))
            for variante in nbody.FUERZAS:
                for p in (hilos if "prange" in variante else [1]):
                    numba.set_num_threads(p)
                    clave = (f"{variante}, p={p}" if "prange" in variante
                             else variante)
                    anota(clave, n,
                          mide(numba_de(variante), n, a.segundos, 2))
    cabecera()
    print(f"capa de hilos: {numba.threading_layer()}")
    print("| versión | " + " | ".join(
        f"N={n}: µs/paso | veces C" for n in a.n) + " |")
    print("|---|" + "---:|" * (2 * len(a.n)))
    for nombre in dict.fromkeys(k for k, _ in res):
        celdas = [f"{1e6 * res[nombre, n]:.3g} | "
                  f"{res[nombre, n] / res['C -O3', n]:.3g}" for n in a.n]
        print(f"| {nombre} | " + " | ".join(celdas) + " |")
    try:
        M, r, v = nbody.estado_inicial(100)
        ejemplos.carga("N_p_numpy_jit", 100, paralelo=True)(r, v, M, 1)
        print("N_p_numpy_jit con parallel=True: compila")
    except numba.errors.NumbaError as error:
        print("N_p_numpy_jit con parallel=True: no compila",
              f"({type(error).__name__})")
        print(str(error)[:1500])


def umbral_medido(ns, serie, paralelo):
    """N a partir del cual paralelo < serie (interpolado en log N)."""
    d = np.log(np.asarray(paralelo) / np.asarray(serie))
    for i in range(len(ns)):
        if np.all(d[i:] < 0):
            if i == 0:
                return f"< {ns[0]}"
            f = d[i - 1] / (d[i - 1] - d[i])
            return f"{ns[i - 1] * (ns[i] / ns[i - 1]) ** f:.0f}"
    return f"> {ns[-1]}"


def ajusta(ns, t):
    """t = c + d N^2 por minimos cuadrados en error relativo."""
    A = np.array([np.ones(len(ns)), np.square(ns, dtype=float)]).T / t[:, None]
    return np.linalg.lstsq(A, np.ones(len(ns)), rcond=None)[0]


def umbral(a, tmp):
    hilos = list(range(1, numba.config.NUMBA_NUM_THREADS + 1))
    ns = a.n
    variantes = ("numba-prange", "numba-prange-n3")
    base = {"numba-prange": "numba", "numba-prange-n3": "numba-n3"}
    t = {}
    # Las tandas se alternan: un cambio de carga afecta a todas por igual.
    for _ in range(a.tandas):
        for n in ns:
            for variante in (*base.values(), *variantes):
                for p in (hilos if "prange" in variante else [1]):
                    numba.set_num_threads(p)
                    x = mide(numba_de(variante), n, a.segundos, 2)
                    t[variante, p, n] = min(x, t.get((variante, p, n), x))
    cabecera()
    for variante in variantes:
        serie = np.array([t[base[variante], 1, n] for n in ns])
        par = {p: np.array([t[variante, p, n] for n in ns]) for p in hilos}
        print(f"\n### {variante} (µs por paso)\n")
        print("| N | serie | " + " | ".join(f"p={p}" for p in hilos) + " |")
        print("|---:|" + "---:|" * (len(hilos) + 1))
        for i, n in enumerate(ns):
            print(f"| {n} | {1e6 * serie[i]:.3g} | " + " | ".join(
                f"{1e6 * par[p][i]:.3g}" for p in hilos) + " |")
        cs, ds = ajusta(ns, serie)
        ajustes = {p: ajusta(ns, par[p]) for p in hilos}
        # sobrecoste c_p = b0 + b p, recta sobre los p medidos
        b, b0 = np.polyfit(hilos, [ajustes[p][0] for p in hilos], 1)
        print(f"\nserie: c={1e6 * cs:.2f} µs, a={1e9 * ds:.2f} ns; "
              f"sobrecoste por paso: {1e6 * b0:.2f} + {1e6 * b:.2f} p µs\n")
        print("| p | c_p (µs) | d_p (ns) | a/d_p | N* simple | N* ajustado "
              "| N* medido |")
        print("|---:|---:|---:|---:|---:|---:|---:|")
        for p in hilos[1:]:
            c, d = ajustes[p]
            simple = p * np.sqrt(b / (ds * (p - 1))) if b > 0 else np.nan
            ajustado = np.sqrt(max(c - cs, 0) / (ds - d)) if ds > d else np.inf
            print(f"| {p} | {1e6 * c:.2f} | {1e9 * d:.2f} | {ds / d:.2f} "
                  f"| {simple:.0f} | {ajustado:.0f} "
                  f"| {umbral_medido(ns, serie, par[p])} |")


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("modo", choices=("tabla", "umbral"))
    p.add_argument("-n", type=int, nargs="+")
    p.add_argument("--segundos", type=float, help="por repeticion")
    p.add_argument("--tandas", type=int)
    a = p.parse_args()
    if any(x is not None and x <= 0
           for x in (*(a.n or []), a.segundos, a.tandas)):
        p.error("-n, --segundos y --tandas tienen que ser positivos")
    if a.modo == "tabla":
        a.n, a.segundos = a.n or [100, 1000], a.segundos or 0.05
        a.tandas = a.tandas or 2
    else:
        a.n = a.n or [8, 16, 24, 32, 48, 64, 96, 128, 256, 512, 1024]
        a.segundos = a.segundos or 0.04
        a.tandas = a.tandas or 4
    if shutil.which("gcc") is None:
        p.error("hace falta gcc")
    with tempfile.TemporaryDirectory() as tmp:
        (tabla if a.modo == "tabla" else umbral)(a, tmp)


if __name__ == "__main__":
    main()

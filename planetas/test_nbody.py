"""Todas las versiones dan las mismas trayectorias. pytest planetas"""
import subprocess

import numba
import numpy as np
import pytest

import ejemplos
import nbody

HILOS = range(1, min(4, numba.config.NUMBA_NUM_THREADS) + 1)


def referencia(n, pasos):
    M, r, v = nbody.estado_inicial(n)
    nbody.avanza("numba", r, v, M, pasos)
    return M, r, v


def compara(r, v, r0, v0):
    np.testing.assert_allclose(r, r0, rtol=0, atol=1e-12 * np.abs(r0).max())
    np.testing.assert_allclose(v, v0, rtol=0, atol=1e-10 * np.abs(v0).max())


@pytest.mark.parametrize("hilos", HILOS)
@pytest.mark.parametrize("variante", nbody.FUERZAS)
@pytest.mark.parametrize("n", [7, 100])
def test_numba(variante, hilos, n):
    numba.set_num_threads(hilos)
    M, r0, v0 = referencia(n, 200)
    _, r, v = nbody.estado_inicial(n)
    nbody.avanza(variante, r, v, M, 200)
    compara(r, v, r0, v0)


@pytest.mark.parametrize("nombre", ejemplos.PYTHON)
def test_ejemplos_originales(nombre):
    M, r0, v0 = referencia(100, 50)
    _, r, v = nbody.estado_inicial(100)
    ejemplos.carga(nombre, 100)(r, v, M, 50)
    compara(r, v, r0, v0)


@pytest.mark.parametrize("hilos", HILOS)
def test_original_jit_con_prange(hilos):
    numba.set_num_threads(hilos)
    M, r0, v0 = referencia(100, 50)
    _, r, v = nbody.estado_inicial(100)
    ejemplos.carga("N_particulas_jit", 100, paralelo=True)(r, v, M, 50)
    compara(r, v, r0, v0)


def test_cargar_no_ejecuta_el_programa(capfd):
    for nombre in ejemplos.PYTHON:
        M, r, v = nbody.estado_inicial(7)
        ejemplos.carga(nombre, 7)(r, v, M, 1)
    assert capfd.readouterr().out == ""


@pytest.mark.parametrize("opciones", [("-O0",), ("-O3",),
                                      ("-O3", "-march=native")])
@pytest.mark.parametrize("n", [7, 100])
def test_c(tmp_path, n, opciones):
    _, r0, v0 = referencia(n, 200)
    exe = ejemplos.compila_c(tmp_path, n, opciones)
    _, r, v = ejemplos.corre_c(exe, 200)
    compara(r, v, r0, v0)


def test_c_original_sin_cambios(tmp_path):
    """La primera linea que imprime N_particulas.c (1000 pasos, 6 decimales)."""
    exe = tmp_path / "original"
    subprocess.run(["gcc", "-std=gnu89", "-O3", "-w",
                    str(ejemplos.AQUI / "N_particulas.c"), "-o", str(exe), "-lm"],
                   check=True)
    with subprocess.Popen(["stdbuf", "-oL", str(exe)], stdout=subprocess.PIPE,
                          text=True) as proceso:
        proceso.stdout.readline()
        linea = proceso.stdout.readline()
        while not linea.strip():
            linea = proceso.stdout.readline()
        proceso.kill()
    valores = np.array(linea.split(), float)
    M, r, v = referencia(100, 1000)
    cinetica, potencial = nbody.energia(r, v, M)
    np.testing.assert_allclose(valores[1:3], [cinetica, potencial], rtol=1e-6)
    np.testing.assert_allclose(valores[4:], r.T[:2].ravel(), rtol=0, atol=2e-6)


@pytest.mark.parametrize("hilos", HILOS)
def test_fuerza_n3_paralela_repetida(hilos):
    """Una carrera daria resultados distintos entre repeticiones."""
    numba.set_num_threads(hilos)
    n = 257
    M, r, _ = nbody.estado_inicial(n)
    r = np.random.default_rng(1).uniform(-50, 50, r.shape)
    F0, F = np.empty_like(r), np.empty_like(r)
    nbody.fuerza_serie(r, M, F0, None)
    Fp = nbody.memoria_trabajo(n)
    nbody.fuerza_n3_prange(r, M, F, Fp)
    primera = F.copy()
    np.testing.assert_allclose(primera, F0, rtol=0,
                               atol=1e-12 * np.abs(F0).max())
    for _ in range(500):
        nbody.fuerza_n3_prange(r, M, F, Fp)
        np.testing.assert_array_equal(F, primera)

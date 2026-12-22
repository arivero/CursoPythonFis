"""Carga los ejemplos originales, sin tocarlos, para medirlos y compararlos.

Se lee el fuente, se cambia el numero de cuerpos y se quita la llamada final a
main(); asi las funciones que se miden son las de los ficheros del curso.
"""
import re
import subprocess
import sys
import types
from pathlib import Path

import numpy as np
from numba import njit

AQUI = Path(__file__).resolve().parent

PYTHON = ("N_particulas", "N_particulas_jit", "N_p_numpy", "N_p_numpy_jit")


def _cambia(fuente, patron, nuevo):
    fuente, veces = re.subn(patron, nuevo, fuente, flags=re.M)
    if veces != 1:
        raise ValueError(f"{patron!r}: {veces} coincidencias")
    return fuente


def carga(nombre, n, paralelo=False):
    """Devuelve avanza(r, v, M, pasos) para planetas/<nombre>.py con n cuerpos.

    paralelo=True (solo los dos ejemplos _jit) compila Calcula_Fuerza con
    parallel=True: en N_p_numpy_jit es la opcion que el fuente trae comentada;
    en N_particulas_jit ademas el bucle exterior pasa a prange. M es el del
    propio ejemplo (1..n); el argumento solo mantiene la firma comun."""
    fichero = AQUI / f"{nombre}.py"
    fuente = fichero.read_text().replace("\r\n", "\n")
    fuente = _cambia(fuente, r"^N_par=100$", f"N_par={n}")
    fuente = _cambia(fuente, r"^main\(\)[ \t]*$", "")
    if paralelo and nombre == "N_p_numpy_jit":
        fuente = _cambia(fuente, r"^@njit\(\)#parallel=True\)$",
                         "@njit(parallel=True)")
    elif paralelo and nombre == "N_particulas_jit":
        fuente = _cambia(fuente, r"^@njit\(\)\ndef Calcula_Fuerza\(",
                         "@njit(parallel=True)\ndef Calcula_Fuerza(")
        fuente = _cambia(
            fuente, r"for i in range\(N_par\):(?=\n +Fx\[i\]=Fy\[i\]=Fz\[i\]=0\.0)",
            "for i in prange(N_par):")
        fuente = "from numba import prange\n" + fuente
    elif paralelo:
        raise ValueError(f"{nombre} no usa numba")
    # Numba importa el modulo llamado __name__: con el nombre del fichero se
    # ejecutaria el programa original completo. Se registra uno propio.
    modulo = types.ModuleType(f"_carga_{nombre}_{n}_{int(paralelo)}")
    sys.modules[modulo.__name__] = modulo
    ns = modulo.__dict__
    exec(compile(fuente, str(fichero), "exec"), ns)
    paso = ns["Evoluciona_dt"]

    if nombre == "N_particulas":
        def avanza(r, v, M, pasos):
            x, y, z, vx, vy, vz = (list(map(float, a)) for a in (*r, *v))
            for _ in range(pasos):
                paso(x, y, z, vx, vy, vz)
            r[:] = x, y, z
            v[:] = vx, vy, vz

    elif nombre == "N_particulas_jit":
        @njit  # como en su main(): el bucle de pasos va compilado
        def bucle(x, y, z, vx, vy, vz, pasos):
            for _ in range(pasos):
                paso(x, y, z, vx, vy, vz)

        def avanza(r, v, M, pasos):
            bucle(r[0], r[1], r[2], v[0], v[1], v[2], pasos)

    elif nombre == "N_p_numpy_jit":
        @njit
        def bucle(F, r, v, x, y, z, vx, vy, vz, pasos):
            for _ in range(pasos):
                paso(F, r, v, x, y, z, vx, vy, vz)

        def avanza(r, v, M, pasos):
            bucle(np.empty_like(r), r, v, *r, *v, pasos)

    else:
        def avanza(r, v, M, pasos):
            F = np.empty_like(r)
            for _ in range(pasos):
                paso(F, r, v, *r, *v, None)

    return avanza


def compila_c(destino, n, opciones=("-O3",)):
    """Compila las funciones de N_particulas.c para n cuerpos, con motor.c."""
    fuente = (AQUI / "N_particulas.c").read_text().replace("\r\n", "\n")
    fuente = _cambia(fuente, r"^#define N_par 100$", f"#define N_par {n}")
    fuente = _cambia(fuente, r"^main\(\)$", "int main_original()")
    fuente += (AQUI / "motor.c").read_text()
    nombre = f"c_{n}_" + "".join(opciones).replace("-", "_").replace("=", "_")
    c = Path(destino) / f"{nombre}.c"
    exe = c.with_suffix("")
    c.write_text(fuente)
    subprocess.run(["gcc", "-std=gnu17", *opciones, str(c), "-o", str(exe), "-lm"],
                   check=True, capture_output=True)
    return exe


def corre_c(exe, pasos):
    """(segundos por paso, r, v) tras pasos pasos desde el estado inicial."""
    salida = subprocess.run([str(exe), str(pasos)], check=True,
                            capture_output=True, text=True).stdout.split("\n")
    estado = np.array([linea.split() for linea in salida[1:] if linea], float).T
    return float(salida[0]), estado[:3].copy(), estado[3:].copy()

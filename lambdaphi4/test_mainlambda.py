"""Regresion de mainlambda.py: series guardadas y tasa de aceptacion."""
import os
import re
import shelve
import subprocess
import sys
from pathlib import Path

import mainlambda

AQUI = Path(__file__).resolve().parent
ENTRADA = """tirar/ dir
5 medidas
1 mesfr
2 bloques
0 itcut
0 flag
987654321 semilla
0.3 kappa
0.5 lambda
0.2 delta
"""


def test_cada_observable_tiene_su_lista():
    assert len({id(serie) for serie in mainlambda.v_dat}) == len(mainlambda.v_dat)


def test_series_guardadas_y_aceptacion(tmp_path):
    (tmp_path / "input").write_text(ENTRADA)
    (tmp_path / "tirar").mkdir()
    salida = subprocess.run(
        [sys.executable, str(AQUI / "mainlambda.py")], cwd=tmp_path,
        env=dict(os.environ, OPENBLAS_NUM_THREADS="1"),
        capture_output=True, text=True, timeout=60, check=True).stdout

    tasas = [float(a) for a in re.findall(r"A=\s*([0-9.]+)", salida)]
    assert len(tasas) == 2
    assert all(0.0 < a <= 1.0 for a in tasas)

    with shelve.open(str(tmp_path / "tirar" / "OUT000.DAT.shelf"), "r") as datos:
        series = [tuple(s[:5]) for s in datos["v_dat"]]
    assert len(set(series)) == len(series)

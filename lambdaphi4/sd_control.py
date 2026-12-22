"""Variable de control de Schwinger-Dyson para el modelo lambda phi^4.

Derivacion y ejercicio en schwinger_dyson.md. Accion:

    S = sum_x (phi_x^2 + lambda phi_x^4) - kappa sum_<xy> phi_x phi_y

con cada enlace contado una vez. Normalizacion de medidas.py:
obs[0] = E_c = enlaces/(d V), obs[1] = E2, obs[2] = E4.
"""
import numpy as np


def identidad_sd(ec, e2, e4, kappa, lam, dim=3):
    """C = 2 E2 + 4 lambda E4 - 2 d kappa E_c - 1, con <C> = 0."""
    ec, e2, e4 = np.asarray(ec), np.asarray(e2), np.asarray(e4)
    return 2.0 * e2 + 4.0 * lam * e4 - 2.0 * dim * kappa * ec - 1.0


def covarianza_larga(u, v, bloque):
    """Gamma_UV = sum_k Cov(U_0, V_k), estimada por medias de bloques.

    Se parte la serie en bloques contiguos de longitud `bloque` (se descarta el
    resto del final) y se devuelve bloque * Cov(media de U, media de V) entre
    bloques. bloque=1 da la covarianza a tiempo igual (formula iid).
    El bloque debe ser mucho mayor que el tiempo de autocorrelacion.
    """
    u, v = np.asarray(u, float), np.asarray(v, float)
    if u.shape != v.shape or u.ndim != 1:
        raise ValueError("u y v deben ser series de la misma longitud")
    if bloque < 1:
        raise ValueError("el bloque debe ser un entero positivo")
    n = len(u) // bloque
    if n < 2:
        raise ValueError("hacen falta al menos dos bloques")
    ub = u[:n * bloque].reshape(n, bloque).mean(axis=1)
    vb = v[:n * bloque].reshape(n, bloque).mean(axis=1)
    return bloque * np.dot(ub - ub.mean(), vb - vb.mean()) / (n - 1)


def beta_optimo(a, c, bloque):
    """beta* = Gamma_AC / Gamma_CC. Ajustar en una serie piloto independiente."""
    gcc = covarianza_larga(c, c, bloque)
    if not gcc > 0.0:
        raise ValueError("Gamma_CC no es positiva")
    return covarianza_larga(a, c, bloque) / gcc


def corrige(a, c, beta):
    """A_beta = A - beta C."""
    return np.asarray(a, float) - beta * np.asarray(c, float)


def media_y_error(a, bloque):
    """Media y error estandar sqrt(Gamma_AA / N) de una serie correlacionada."""
    a = np.asarray(a, float)
    return a.mean(), np.sqrt(covarianza_larga(a, a, bloque) / len(a))

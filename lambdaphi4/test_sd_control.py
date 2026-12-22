"""Pruebas de la variable de control. Desde la raiz: pytest lambdaphi4"""
import numpy as np
import pytest

import mainlambda
import sd_control as sd
import sd_estudio as est
from configlambda import L, V
from medidas import Medida


def accion(phi, kappa, lam):
    """S escrita aparte del programa; phi es un cubo, cada enlace una vez."""
    enlaces = sum((phi * np.roll(phi, -1, mu)).sum() for mu in range(3))
    return (phi**2 + lam * phi**4).sum() - kappa * enlaces


def mide(phi):
    est.prepara(0.0, 1.0, 0.2, 1)  # direccionamientos y tablas
    mainlambda.phi[:] = phi.ravel()
    Medida()
    return np.array(mainlambda.obs[:3])


@pytest.mark.parametrize("kappa,lam", [(0.3, 0.5), (-0.7, 1.3), (0.2, 0.0)])
def test_identidad_de_euler_por_configuracion(kappa, lam):
    # sum_x phi_x dS/dphi_x = dS(e^t phi)/dt en t=0 = V (C + 1)
    phi = np.random.default_rng(3).normal(size=(L, L, L))
    h = 1e-5
    euler = (accion(np.exp(h) * phi, kappa, lam)
             - accion(np.exp(-h) * phi, kappa, lam)) / (2 * h)
    c = sd.identidad_sd(*mide(phi), kappa, lam)
    assert c == pytest.approx(euler / V - 1.0, rel=1e-8)


def cubo_2x2x2(kappa, lam, n=48, radio=3.2):
    """<E_c>, <E2>, <E4> en el toro 2^3 por cuadratura de Gauss-Legendre.

    Con L=2 cada par de vecinos aparece en dos enlaces (acoplo 2 kappa en las
    12 aristas del cubo). El cubo es bipartito: con los 4 sitios impares
    fijos, los 4 pares son integrales independientes de una variable."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = radio * x, radio * w * np.exp(-(radio * x)**2
                                         - lam * (radio * x)**4)
    # campo h sobre un sitio par: 2 kappa * (suma de sus 3 vecinos)
    h = 2 * kappa * (x[:, None, None] + x[None, :, None] + x[None, None, :])
    m = np.zeros((5,) + h.shape)
    for xi, wi in zip(x, w):
        t = wi * np.exp(h * xi)
        for p in (0, 1, 2, 4):
            m[p] += t * xi**p
    r1, r2, r4 = m[1] / m[0], m[2] / m[0], m[4] / m[0]

    impar = np.ix_(x, x, x, x)
    peso = 1.0
    for wj in np.ix_(w, w, w, w):
        peso = peso * wj
    suma2 = sum(q**2 for q in impar)
    suma4 = sum(q**4 for q in impar)
    enlaces = 0.0
    for fuera in range(4):  # el par que no toca al impar `fuera`
        i, j, k = [a for a in range(4) if a != fuera]
        idx = np.ix_(*[np.arange(n) if a != fuera else np.arange(1)
                       for a in range(4)])
        ind = (idx[i], idx[j], idx[k])
        peso = peso * m[0][ind]
        suma2 = suma2 + r2[ind]
        suma4 = suma4 + r4[ind]
        enlaces = enlaces + 2 * r1[ind] * (impar[i] + impar[j] + impar[k])
    z = peso.sum()
    v, d = 8, 3
    return ((peso * enlaces).sum() / z / (d * v),
            (peso * suma2).sum() / z / v,
            (peso * suma4).sum() / z / v)


@pytest.mark.parametrize("kappa,lam", [(0.3, 0.5), (-0.2, 1.0)])
def test_red_minima_por_integracion_numerica(kappa, lam):
    ec, e2, e4 = cubo_2x2x2(kappa, lam)
    assert abs(sd.identidad_sd(ec, e2, e4, kappa, lam)) < 1e-10
    # normalizaciones erroneas: factor d en lugar de 2d, lambda sin el 4
    assert abs(sd.identidad_sd(ec, e2, e4, kappa / 2, lam)) > 1e-2
    assert abs(sd.identidad_sd(ec, e2, e4, kappa, lam / 4)) > 1e-2


def gauss_exacta(L_, kappa):
    """<E_c>, <E2> para lambda=0 por suma sobre momentos."""
    c = np.cos(2 * np.pi * np.arange(L_) / L_)
    suma = c[:, None, None] + c[None, :, None] + c[None, None, :]
    g = 1.0 / (2.0 - 2.0 * kappa * suma)
    return (suma * g).mean() / 3, g.mean()


@pytest.mark.parametrize("L_,kappa", [(2, 0.2), (4, -0.3), (8, 0.3)])
def test_identidad_gaussiana_exacta(L_, kappa):
    ec, e2 = gauss_exacta(L_, kappa)
    assert abs(sd.identidad_sd(ec, e2, 0.0, kappa, 0.0)) < 1e-13


def test_cuadratura_reproduce_la_gaussiana():
    ec, e2, _ = cubo_2x2x2(0.15, 0.0, n=48, radio=7.0)
    assert (ec, e2) == pytest.approx(gauss_exacta(2, 0.15), rel=1e-8)


@pytest.mark.parametrize("kappa", [0.0, 0.3])
def test_varianza_cero_sin_lambda(kappa):
    # lambda=0: S/V = E2 - 3 kappa E_c y S/V - C/2 = 1/2 exactamente
    rng = np.random.default_rng(5)
    for _ in range(3):
        ec, e2, e4 = mide(rng.normal(size=V))
        c = sd.identidad_sd(ec, e2, e4, kappa, 0.0)
        assert sd.corrige(e2 - 3 * kappa * ec, c, 0.5) == pytest.approx(0.5)


def ar1(phi, n, rng):
    ruido = rng.normal(size=n) * np.sqrt(1 - phi**2)
    x = np.empty(n)
    x[0] = rng.normal()
    for i in range(1, n):
        x[i] = phi * x[i - 1] + ruido[i]
    return x


def test_optimo_con_muestras_correlacionadas():
    # A = x (AR1, 0.9), C = x + y (y iid): Gamma_AC = 19, Gamma_CC = 20
    rng = np.random.default_rng(11)
    a = ar1(0.9, 400_000, rng)
    c = a + rng.normal(size=a.size)
    assert sd.covarianza_larga(a, a, 1000) == pytest.approx(19, rel=0.15)
    assert sd.beta_optimo(a, c, 1000) == pytest.approx(0.95, abs=0.02)
    assert sd.beta_optimo(a, c, 1) == pytest.approx(0.50, abs=0.01)


def test_covarianza_por_bloques_a_mano():
    u, v = [1, 3, 5, 7, 2], [0, 2, 2, 4, 9]
    # bloques de 2: medias (2, 6) y (1, 3); Cov = 4; por bloque = 8
    assert sd.covarianza_larga(u, v, 2) == pytest.approx(8.0)
    for bloque in (3, 0, -1):
        with pytest.raises(ValueError):
            sd.covarianza_larga(u, v, bloque)


def test_muestreador_gaussiano_con_acoplo():
    kappa = 0.2
    s, _, _ = est.simula(800, kappa, 0.0, delta=2.0, mesfr=2, term=500, seed=7)
    ec, e2 = gauss_exacta(L, kappa)
    for serie, exacto in ((s[:, 0], ec), (s[:, 1], e2),
                          (est.control(s, kappa, 0.0), 0.0)):
        media, error = sd.media_y_error(serie, 40)
        assert abs(media - exacto) < 4 * error


@pytest.mark.parametrize("kappa,lam", [(0.1, -0.1), (0.34, 0.0)])
def test_accion_no_normalizable(kappa, lam):
    with pytest.raises(ValueError):
        est.prepara(kappa, lam, 0.2, 1)


@pytest.mark.parametrize("kappa,lam,delta", [(np.nan, 0.5, 0.2),
                                             (0.3, np.inf, 0.2),
                                             (0.3, 0.5, 0.0)])
def test_parametros_invalidos(kappa, lam, delta):
    with pytest.raises(ValueError):
        est.prepara(kappa, lam, delta, 1)

"""Estudio corto de la variable de control de Schwinger-Dyson.

Usa la actualizacion (update.py) y las medidas (medidas.py) del programa.
Ejecutar desde lambdaphi4/:  python sd_estudio.py   (--help para opciones)
"""
import argparse
from time import perf_counter

import numpy as np

import aleatorio as alea
import mainlambda
from configlambda import L, V, Dim, nhit
from inici import Direccionamientos, Inicializa, table
from medidas import Medida
from update import MetropolisJIT, MetropolisUpdateAll
from sd_control import (beta_optimo, corrige, covarianza_larga, identidad_sd,
                        media_y_error)


def vecinos():
    """La misma tabla de vecinos que construye mainlambda.main()."""
    m = mainlambda
    neigh = np.zeros([V, 2 * Dim], dtype=np.dtype(int))
    site = 0
    for z in range(L):
        for y in range(L):
            for x in range(L):
                neigh[site] = (m.x_m[x], m.x_p[x], m.y_m[y], m.y_p[y],
                               m.z_m[z], m.z_p[z])
                site += 1
    return neigh


def prepara(kappa, lam, delta, seed):
    """Fija acoplos, semilla y configuracion inicial aleatoria."""
    if not (np.isfinite([kappa, lam, delta]).all() and delta > 0):
        raise ValueError("kappa, lambda y delta finitos, con delta>0")
    if lam < 0 or (lam == 0 and abs(kappa) >= 1.0 / Dim):
        raise ValueError("accion no normalizable: lambda>0, o lambda=0 "
                         "con |kappa|<1/d")
    d = mainlambda.datos
    d.Kappa, d.Lambda, d.delta = kappa, lam, delta
    Direccionamientos()
    table()
    Inicializa(seed, 0)
    alea.reseed(seed)
    return vecinos()


def simula(n, kappa, lam, delta=0.2, mesfr=5, term=2000, seed=1):
    """n medidas separadas por mesfr barridos, tras term barridos.

    Devuelve (serie n x 6, segundos de barridos, segundos de medida)."""
    neigh = prepara(kappa, lam, delta, seed)
    MetropolisUpdateAll(neigh, term)
    serie = np.empty((n, 6))
    t_barrido = t_medida = 0.0
    for i in range(n):
        t0 = perf_counter()
        MetropolisUpdateAll(neigh, mesfr)
        t1 = perf_counter()
        Medida()
        t2 = perf_counter()
        serie[i] = mainlambda.obs
        t_barrido += t1 - t0
        t_medida += t2 - t1
    return serie, t_barrido, t_medida


def control(serie, kappa, lam):
    return identidad_sd(serie[:, 0], serie[:, 1], serie[:, 2], kappa, lam, Dim)


def tiempo_barrido(neigh, barridos, jit=True):
    """Segundos por barrido, compilado o interpretado (py_func)."""
    d = mainlambda.datos
    t0 = perf_counter()
    if jit:
        MetropolisUpdateAll(neigh, barridos)
    else:
        for _ in range(barridos):
            for site in range(V):
                MetropolisJIT.py_func(mainlambda.phi, site, neigh[site],
                                      d.Kappa, d.Lambda, d.delta, 0, alea.irr)
    return (perf_counter() - t0) / barridos


def gaussiana(args):
    """kappa = lambda = 0: E2 - C/2 = 1/2 en cada configuracion."""
    s, _, _ = simula(200, 0.0, 0.0, delta=2.0, mesfr=args.mesfr, term=200,
                     seed=args.seed)
    ab = corrige(s[:, 1], control(s, 0.0, 0.0), 0.5)
    print(f"gaussiana kappa=lambda=0: std(E2)={s[:, 1].std():.2e}, "
          f"max|E2 - C/2 - 1/2|={np.abs(ab - 0.5).max():.1e}")


def estudia(args, delta):
    k, lam, b = args.kappa, args.lam, args.bloque
    comun = dict(delta=delta, mesfr=args.mesfr, term=args.term)
    piloto, _, _ = simula(args.piloto, k, lam, seed=args.seed, **comun)
    prod, tb, tm = simula(args.medidas, k, lam, seed=args.seed + 1, **comun)
    cp, c = control(piloto, k, lam), control(prod, k, lam)
    n = len(prod)
    coste = (tb + tm) / n
    print(f"\n== delta={delta}: piloto {len(piloto)}, produccion {n} medidas, "
          f"bloque {b}; {1e3 * tb / n:.3f} ms barridos + "
          f"{1e3 * tm / n:.3f} ms medida ==")
    m, e = media_y_error(c, b)
    print(f"<C> = {m:+.5f} +- {e:.5f}  ({m / e:+.1f} sigma)")
    for nombre, serie in (("primera", prod[:n // 2]), ("segunda", prod[n // 2:])):
        print(f"mitad {nombre}: E2 = %.5f +- %.5f" % media_y_error(serie[:, 1], b))
    m, e = media_y_error(prod[:, 5], b)
    print(f"identidad exponencial (SD) = {m:.4f} +- {e:.4f}  (exacto: 1)")
    print("obs  beta*   beta_iid  media A +- error      media A-beta*C +- error"
          "  Var(A)/Var(A_beta)  error*sqrt(s): A -> A_beta")
    for col, nombre in ((0, "E_c"), (1, "E2"), (2, "E4")):
        beta = beta_optimo(piloto[:, col], cp, b)
        beta_iid = beta_optimo(piloto[:, col], cp, 1)
        a = prod[:, col]
        ab = corrige(a, c, beta)
        g, gb = covarianza_larga(a, a, b), covarianza_larga(ab, ab, b)
        ma, ea = media_y_error(a, b)
        mb, eb = media_y_error(ab, b)
        print(f"{nombre:4s} {beta:+.4f} {beta_iid:+.4f}  {ma:.5f} +- {ea:.5f}"
              f"    {mb:.5f} +- {eb:.5f}    {g / gb:8.2f}"
              f"           {np.sqrt(g * coste):.2e} -> {np.sqrt(gb * coste):.2e}")
    print("Var(E2)/Var(E2-beta*C) segun el bloque:", end="")
    beta = beta_optimo(piloto[:, 1], cp, b)
    for bl in sorted({1, max(1, b // 4), max(1, b // 2), b, 2 * b}):
        a = prod[:, 1]
        ab = corrige(a, c, beta)
        print(f"  b={bl}: {covarianza_larga(a, a, bl) / covarianza_larga(ab, ab, bl):.2f}",
              end="")
    gam = covarianza_larga(prod[:, 1], prod[:, 1], b)
    print(f"\ntau_int(E2) ~ {gam / (2 * prod[:, 1].var(ddof=1)):.1f} medidas")


def cadenas(args, delta):
    """Comprobacion sin bloques: dispersion entre cadenas independientes."""
    k, lam = args.kappa, args.lam
    comun = dict(delta=delta, mesfr=args.mesfr, term=args.term)
    piloto, _, _ = simula(args.piloto, k, lam, seed=args.seed, **comun)
    cp = control(piloto, k, lam)
    betas = [beta_optimo(piloto[:, col], cp, args.bloque) for col in range(3)]
    medias, corregidas = [], []
    for j in range(args.cadenas):
        s, _, _ = simula(args.longitud, k, lam, seed=args.seed + 100 + j, **comun)
        c = control(s, k, lam)
        medias.append(s[:, :3].mean(axis=0))
        corregidas.append([corrige(s[:, i], c, betas[i]).mean() for i in range(3)])
    r = np.var(medias, axis=0, ddof=1) / np.var(corregidas, axis=0, ddof=1)
    print(f"\n{args.cadenas} cadenas de {args.longitud} medidas (delta={delta}): "
          f"Var(A)/Var(A_beta) para E_c, E2, E4 = "
          + ", ".join(f"{x:.2f}" for x in r))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kappa", type=float, default=0.3)
    p.add_argument("--lam", type=float, default=0.5)
    p.add_argument("--delta", type=float, nargs="+", default=[0.2, 2.0])
    p.add_argument("--mesfr", type=int, default=5)
    p.add_argument("--term", type=int, default=2000)
    p.add_argument("--piloto", type=int, default=2000)
    p.add_argument("--medidas", type=int, default=6000)
    p.add_argument("--bloque", type=int, default=100)
    p.add_argument("--cadenas", type=int, default=0)
    p.add_argument("--longitud", type=int, default=400)
    p.add_argument("--seed", type=int, default=987654321)
    p.add_argument("--sin-jit", action="store_true",
                   help="omite la comparacion con el barrido interpretado")
    args = p.parse_args()
    # dos bloques como minimo en el piloto, en cada mitad de la produccion
    # y en el barrido hasta 2b
    b = args.bloque
    if b < 1 or args.piloto < 2 * b or args.medidas < 4 * b:
        p.error("se necesita bloque >= 1, piloto >= 2*bloque y "
                "medidas >= 4*bloque")
    if args.cadenas < 0 or args.cadenas == 1:
        p.error("--cadenas: 0 (sin comprobacion) o al menos 2")

    print(f"L={L}, d={Dim}, kappa={args.kappa}, lambda={args.lam}, nhit={nhit}, "
          f"mesfr={args.mesfr}, termalizacion {args.term} barridos, "
          f"semillas {args.seed} (piloto) y {args.seed + 1} (produccion)")
    neigh = prepara(args.kappa, args.lam, args.delta[0], args.seed)
    t0 = perf_counter()
    MetropolisUpdateAll(neigh, 1)
    print(f"primera llamada (compilacion JIT): {perf_counter() - t0:.2f} s")
    if not args.sin_jit:
        rapido = tiempo_barrido(neigh, 200)
        lento = tiempo_barrido(neigh, 5, jit=False)
        print(f"barrido: JIT {1e3 * rapido:.3f} ms, interpretado "
              f"{1e3 * lento:.1f} ms (cociente {lento / rapido:.0f})")
    gaussiana(args)
    for delta in args.delta:
        estudia(args, delta)
        if args.cadenas:
            cadenas(args, delta)


if __name__ == "__main__":
    main()

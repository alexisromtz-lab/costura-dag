"""Prueba al azar de las cotas y de la descomposicion de la compresion:
   tau1*tau2 - tau_box = (tau1*tau2 - tau_fib) - D,   D = tau_box - tau_fib >= 0.
Conjetura a falsar:  D <= min(tau1,tau2) - 1."""
import itertools
import random
from fractions import Fraction

import sonda_producto_caja as s
from sonda_cota_hibrida import hibrida, tau_fib


def azar(rng, n=5):
    subs = [frozenset(c) for k in range(2, n + 1) for c in itertools.combinations(range(n), k)]
    for _ in range(60):
        E = rng.sample(subs, rng.randint(2, 8))
        yield s.hipergrafo(range(n), E)


def main():
    rng = random.Random(7)
    socios = [("K4", s.completo(4)), ("K5", s.completo(5)), ("C5", s.ciclo(5)), ("F7", s.fano())]
    malos = []
    filas = 0
    hist = {}
    peor = (0, None)
    for h in azar(rng):
        t1, l1 = s.tau(h)[0], s.tau_lp(h)
        for nombre, h2 in socios:
            t2, l2 = s.tau(h2)[0], s.tau_lp(h2)
            fib = max(tau_fib(h, t2), tau_fib(h2, t1))
            hb = hibrida(h, h, t1, t2, l1, l2) if h2 is h else hibrida(h, h2, t1, t2, l1, l2)
            tb = s.tau_ilp(s.producto_caja(h, h2))
            d = tb - fib
            filas += 1
            hist[d] = hist.get(d, 0) + 1
            if d > peor[0]:
                peor = (d, (nombre, [sorted(e) for e in h[1]], min(t1, t2)))
            if tb < fib or fib < hb or tb > t1 * t2:
                malos.append(("cadena", [sorted(e) for e in h[1]], nombre, fib, hb, tb, t1 * t2))
            if d > min(t1, t2) - 1:
                malos.append(("D", [sorted(e) for e in h[1]], nombre, d, fib, tb, min(t1, t2)))
    print("filas:", filas, "| violaciones:", len(malos), "| D:", dict(sorted(hist.items())))
    print("peor D:", peor)
    for m in malos[:6]:
        print("  ", m)


if __name__ == "__main__":
    main()

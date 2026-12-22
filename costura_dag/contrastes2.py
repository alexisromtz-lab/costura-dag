"""Pruebas por agotamiento de los dos saltos estrictos minimos y pares grandes."""
import itertools
import time
from fractions import Fraction

import sonda_producto_caja as s
from sonda_cota_hibrida import hibrida, tau_fib


def mascara(P):
    return {v: sum(1 << j for j, e in enumerate(P[1]) if v in e) for v in P[0]}, (1 << len(P[1])) - 1


def cuenta(P, k, tope=1):
    cub, full = mascara(P)
    sols = []
    for S in itertools.combinations(P[0], k):
        m = 0
        for v in S:
            m |= cub[v]
        if m == full:
            sols.append(S)
            if len(sols) >= tope:
                break
    return sols


def caso_minimo():
    K = s.completo(4)
    h2 = s.hipergrafo(range(4), [(0, 3), (1, 3), (2, 3), (0, 1, 2)])
    P = s.producto_caja(K, h2)
    t1, t2 = s.tau(K)[0], s.tau(h2)[0]
    l1, l2 = s.tau_lp(K), s.tau_lp(h2)
    print("K4 x {03,13,23,012}: tau1=%d tau2=%d tau_LP1=%s tau_LP2=%s" % (t1, t2, l1, l2))
    print("  hibrida=%d  fib=%d  tau1tau2=%d" %
          (hibrida(K, h2, t1, t2, l1, l2), max(tau_fib(K, t2), tau_fib(h2, t1)), t1 * t2))
    print("  ILP=%d  DFS=%d" % (s.tau_ilp(P), s.tau(P)[0]))
    for k in (5, 6):
        sols = cuenta(P, k)
        print("  transversales de tamano %d: %s %s" % (k, len(sols), sols[:1]))
    print("  cota por palomar: c_3 >= 2 y c_0+c_1+c_2 <= 3 exigen 3 filas para las columnas")
    print("  0,1,2 y 2 filas para la 3, pero solo hay 4 filas -> no hay transversal de 5")


def k4_cuatro():
    K = s.completo(4)
    P = s.producto_caja(K, K)
    print("K4 x K4:")
    for k in (6, 7):
        sols = cuenta(P, k)
        print("  transversales de tamano %d: %s %s" % (k, len(sols), sols[:1]))


def pares_grandes():
    casos = [("K4", s.completo(4), "F7", s.fano()),
             ("K5", s.completo(5), "F7", s.fano()),
             ("C5", s.ciclo(5), "F7", s.fano()),
             ("K4", s.completo(4), "C5", s.ciclo(5)),
             ("K4", s.completo(4), "K5", s.completo(5))]
    for n1, h1, n2, h2 in casos:
        t1, t2 = s.tau(h1)[0], s.tau(h2)[0]
        l1, l2 = s.tau_lp(h1), s.tau_lp(h2)
        hb = hibrida(h1, h2, t1, t2, l1, l2)
        fib = max(tau_fib(h1, t2), tau_fib(h2, t1))
        t0 = time.time()
        tb = s.tau_ilp(s.producto_caja(h1, h2))
        print("%-2s x %-2s |V|=%-3d |E|=%-3d  hibr=%-2d fib=%-2d tau_box=%-2d tau1tau2=%-2d  D=%-2d  g_box=%-6s g1g2=%-6s (%.1fs)"
              % (n1, n2, len(h1[0]) * len(h2[0]), len(h1[1]) * len(h2[1]), hb, fib, tb, t1 * t2,
                 tb - fib, str(Fraction(tb, 1) / (l1 * l2)), str(Fraction(t1, 1) / l1 * (Fraction(t2, 1) / l2)),
                 time.time() - t0))


if __name__ == "__main__":
    caso_minimo()
    print()
    k4_cuatro()
    print()
    pares_grandes()

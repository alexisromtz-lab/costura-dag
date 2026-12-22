"""Cota hibrida LP-entero y su refinamiento por fibras (relajacion fib).

tau(H1 boxtimes H2) >= max(tau_fib(H1,tau2), tau_fib(H2,tau1))
                    >= max(ceil(tau_LP1*tau2), ceil(tau1*tau_LP2))
                    >= ceil(tau_LP1*tau_LP2),

con tau_fib(h,t) = min{ sum n_a : n in Z_{>=0}^V, sum_{a in A} n_a >= t  para todo A in E }.
"""
from __future__ import annotations

import itertools
import math
import time
from fractions import Fraction

import sonda_producto_caja as s


def tau_fib(h, t: int) -> int:
    """min sum n_a con n entero >=0 y sum_{a in A} n_a >= t para cada arista A."""
    V, E = h
    t = int(t)
    if (t + 1) ** len(V) > 2_000_000:
        import numpy as np
        from scipy.optimize import Bounds, LinearConstraint, milp
        A = np.zeros((len(E), len(V)))
        for j, e in enumerate(E):
            for i, v in enumerate(V):
                if v in e:
                    A[j, i] = 1.0
        res = milp(np.ones(len(V)), integrality=np.ones(len(V)),
                   bounds=Bounds(0, t), constraints=LinearConstraint(A, t, np.inf),
                   options={"time_limit": 60})
        assert res.status == 0, res.message
        return int(round(res.fun))
    mejor = None
    for combo in itertools.product(range(t + 1), repeat=len(V)):
        if all(sum(combo[i] for i, v in enumerate(V) if v in A) >= t for A in E):
            total = sum(combo)
            if mejor is None or total < mejor:
                mejor = total
    return mejor


def hibrida(h1, h2, t1, t2, l1, l2) -> int:
    return int(max(math.ceil(l1 * t2), math.ceil(t1 * l2)))


def analiza_k4():
    K = s.completo(4)
    t1 = s.tau(K)[0]
    l1 = s.tau_lp(K)
    print("K4: tau=%d tau_LP=%s" % (t1, l1))
    factibles = [n for n in itertools.product(range(4), repeat=4)
                 if sum(n) == 6 and all(n[i] + n[j] >= t1 for i in range(4) for j in range(i + 1, 4))]
    print("  n con sum=6 y sumas por par >= 3:", len(factibles))
    print("  razon fraccionaria: n_a = 3/2 satura las 6 restricciones con total 6, pero no es entero")
    W = [(0, 0), (0, 2), (1, 0), (1, 3), (2, 2), (2, 3), (3, 1)]
    P = s.producto_caja(K, K)
    print("  testigo de 7:", W, "cubre todo:", s.cubre_todo(P, W))
    filas = {}
    for a, b in W:
        filas.setdefault(a, set()).add(b)
    print("  tamanos de fibra por vertice:", [len(filas.get(a, ())) for a in K[0]],
          "| sumas por par:", sorted({len(filas.get(i, set()) | filas.get(j, set()))
                                      for i in range(4) for j in range(i + 1, 4)}))
    print("  tau_fib(K4,3)=", tau_fib(K, t1), " hibrida=", hibrida(K, K, t1, t1, l1, l1),
          " ILP=", s.tau_ilp(P))


def analiza_pg(q: int):
    """PG(2,q) sobre F_q (q primo): puntos y lineas del plano proyectivo."""
    puntos = [p for p in itertools.product(range(q), repeat=3) if any(p)]
    puntos = [p for p in puntos if next(c for c in p if c) == 1]
    idx = {p: i for i, p in enumerate(puntos)}

    def norm(v):
        c = next(x for x in v if x)
        inv = pow(c, q - 2, q)
        return tuple((x * inv) % q for x in v)

    lineas = set()
    for a, b in itertools.combinations(puntos, 2):
        v = ((a[1] * b[2] - a[2] * b[1]) % q,
             (a[2] * b[0] - a[0] * b[2]) % q,
             (a[0] * b[1] - a[1] * b[0]) % q)
        lineas.add(norm(v))
    E = []
    for L in lineas:
        pts = [idx[p] for p in puntos if sum(x * y for x, y in zip(L, p)) % q == 0]
        E.append(pts)
    H = s.hipergrafo(range(len(puntos)), E)
    t = s.tau(H)[0]
    l = s.tau_lp(H)
    fib = tau_fib(H, t)
    hb = hibrida(H, H, t, t, l, l)
    print("PG(2,%d): |V|=|E|=%d  tau=%d tau_LP=%s | tau_fib=%d hibrida=%d |V|=%d"
          % (q, len(H[0]), t, l, fib, hb, len(H[0])))
    P = s.producto_caja(H, H)
    if q == 3:
        M = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]

        def col(p):
            v = tuple(sum(M[i][j] * p[j] for j in range(3)) % q for i in range(3))
            return norm(v)
        graf = [(idx[p], idx[col(p)]) for p in puntos]
        print("  grafica de una colineacion cubre todo:", s.cubre_todo(P, graf))
        print("  diagonal cubre todo:", s.cubre_todo(P, [(i, i) for i in range(len(H[0]))]))
        print("  |PGL(3,3)| =", (q ** 3 * (q ** 3 - 1) * (q ** 2 - 1)) // math.gcd(3, q - 1))
        print("  sandwich: hibrida=%d <= tau_box <= |V|=%d  => tau_box = %d (sin ILP)"
              % (hb, len(H[0]), hb))
    return H


def barrido(n: int = 4):
    clases = s.enumerar(n)
    datos = []
    for h in clases:
        t = s.tau(h)[0]
        l = s.tau_lp(h)
        datos.append((h, t, l, tau_fib(h, t)))
    print("clases <%d vertices: %d" % (n, len(datos)))

    total = hb_exacta = fib_exacta = 0
    viol = viol_g = viol_gmax = 0
    usos_ilp = 0
    slack_h = {}
    slack_f = {}
    strict_h = []
    strict_f = []
    t0 = time.time()
    for i, (h1, t1, l1, f1) in enumerate(datos):
        for h2, t2, l2, f2 in datos[i:]:
            total += 1
            if total % 4000 == 0:
                print("   ... %d pares, %d ILP, %.0fs" % (total, usos_ilp, time.time() - t0))
            hbx = hibrida(h1, h2, t1, t2, l1, l2)
            fib = max(tau_fib(h1, t2), tau_fib(h2, t1))
            if fib >= t1 * t2:
                tb = t1 * t2
            else:
                tb = s.tau_ilp(s.producto_caja(h1, h2))
                usos_ilp += 1
            if tb < hbx or tb < fib:
                viol += 1
            if tb == hbx:
                hb_exacta += 1
            else:
                slack_h[tb - hbx] = slack_h.get(tb - hbx, 0) + 1
                strict_h.append((len(h1[0]) * len(h2[0]), len(h1[1]) * len(h2[1]), h1, h2, hbx, tb))
            if tb == fib:
                fib_exacta += 1
            else:
                slack_f[tb - fib] = slack_f.get(tb - fib, 0) + 1
                strict_f.append((len(h1[0]) * len(h2[0]), len(h1[1]) * len(h2[1]), h1, h2, fib, tb))
            g_box = Fraction(tb, 1) / (l1 * l2)
            if g_box > Fraction(t1, 1) / l1 * (Fraction(t2, 1) / l2):
                viol_g += 1
            if g_box < max(Fraction(t1, 1) / l1, Fraction(t2, 1) / l2):
                viol_gmax += 1
    print("pares: %d  (%.1fs)" % (total, time.time() - t0))
    print("hibrida exacta: %d  estricta: %d  holguras: %s" % (hb_exacta, total - hb_exacta, slack_h))
    print("fib exacta:     %d  estricta: %d  holguras: %s" % (fib_exacta, total - fib_exacta, slack_f))
    print("violaciones de la cota:", viol, "| g_box > g1g2:", viol_g, "| g_box < max(g1,g2):", viol_gmax)
    strict_h.sort(key=lambda z: (z[0], z[1]))
    strict_f.sort(key=lambda z: (z[0], z[1]))
    print("primeros saltos estrictos de la hibrida:")
    for z in strict_h[:4]:
        print("   |V|=%-3d |E|=%-4d H1=%s H2=%s  cota=%d real=%d"
              % (z[0], z[1], [sorted(e) for e in z[2][1]], [sorted(e) for e in z[3][1]], z[4], z[5]))
    print("primeros saltos estrictos de la relajacion fib:")
    for z in strict_f[:4]:
        print("   |V|=%-3d |E|=%-4d H1=%s H2=%s  cota=%d real=%d"
              % (z[0], z[1], [sorted(e) for e in z[2][1]], [sorted(e) for e in z[3][1]], z[4], z[5]))


def main():
    import sys
    parte = sys.argv[1] if len(sys.argv) > 1 else "todo"
    if parte in ("todo", "bases"):
        for nombre, h in [("C3", s.ciclo(3)), ("C5", s.ciclo(5)), ("F7", s.fano()),
                          ("K4", s.completo(4)), ("K5", s.completo(5))]:
            t = s.tau(h)[0]
            l = s.tau_lp(h)
            print("%-3s tau=%d tau_LP=%-5s tau_fib=%d hibrida=%d"
                  % (nombre, t, l, tau_fib(h, t), hibrida(h, h, t, t, l, l)))
        print()
    if parte in ("todo", "k4"):
        analiza_k4()
        print()
    if parte in ("todo", "pg2"):
        analiza_pg(2)
    if parte in ("todo", "pg3"):
        analiza_pg(3)
        print()
    if parte in ("todo", "barrido"):
        barrido(4)


if __name__ == "__main__":
    main()

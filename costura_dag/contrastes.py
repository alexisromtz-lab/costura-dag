"""Contrastes puntuales de la sonda principal (F7, C5, lado positivo)."""
from fractions import Fraction
from itertools import combinations

import sonda_producto_caja as s


def cubierto(P, S):
    S = set(S)
    return all(any(p in S for p in rect) for rect in P[1])


def main():
    F = s.fano()
    P = s.producto_caja(F, F)
    diagonales = [(v, v) for v in F[0]]
    print("F7 diagonal cubre todo:", cubierto(P, diagonales))

    k, sols = s.transversales(P, k_min=7, max_k=7, tope=10 ** 6)
    lineas = set(F[1])
    resumen = {"total": len(sols), "permutacion": 0, "lineas_a_lineas": 0,
               "una_por_fila_y_columna": 0, "tam_T_L_3": 0}
    for S in sols:
        filas = [a for a, _ in S]
        cols = [b for _, b in S]
        perm = sorted(filas) == list(range(7)) and sorted(cols) == list(range(7))
        resumen["permutacion"] += perm
        resumen["una_por_fila_y_columna"] += (len(set(filas)) == 7 and len(set(cols)) == 7)
        T_L = [frozenset(b for a, b in S if a in L) for L in lineas]
        resumen["tam_T_L_3"] += all(len(t) == 3 for t in T_L)
        resumen["lineas_a_lineas"] += all(t in lineas for t in T_L)
    print("F7 min transversales:", resumen)
    print("autos F7 (PGL(3,2)):", len(s.automorfismos_fano()))

    import random
    rng = random.Random(0)
    for S in [tuple(rng.sample(list(P[0]), 7)) for _ in range(5)]:
        T = {L: frozenset(b for a, b in S if a in L) for L in lineas}
        print("  7-subconjunto al azar: min |T_L| =", min(len(t) for t in T.values()),
              "es transversal:", cubierto(P, S))

    C = s.ciclo(5)
    P5 = s.producto_caja(C, C)
    k5, w5 = s.transversales(P5, k_min=8, max_k=8, tope=1)
    print("C5 tau_box:", k5, "testigo cubre todo:", cubierto(P5, w5[0]))
    print("C5 testigo:", w5[0])
    print("C5 existe 7:", bool(s.transversales(P5, k_min=7, max_k=7, tope=1)[1]),
          "| ILP:", s.tau_ilp(P5))

    h2 = s.hipergrafo(range(4), [(0, 3), (1, 3), (2, 3), (0, 1, 2)])
    print("H2 tau:", s.tau(h2)[0], "tau_LP:", s.tau_lp(h2),
          "g:", Fraction(s.tau(h2)[0], 1) / s.tau_lp(h2))
    E = s.ciclo(3)
    Pc = s.producto_caja(E, h2)
    tp, wp = s.transversales(Pc, tope=1)
    print("C3 x H2: tau_box(DFS)=", tp, "ILP=", s.tau_ilp(Pc), "tau1tau2=", s.tau(E)[0] * s.tau(h2)[0])
    print("  testigo:", wp[0])
    proj = {a for a, _ in wp[0]}
    proj2 = {b for _, b in wp[0]}
    print("  rectangular con |S1|=|S2|=2:", len(proj) == 2 and len(proj2) == 2,
          "cubre:", cubierto(Pc, wp[0]))

    base = s.enumerar(4)
    datos = [(h, s.tau(h)[0], s.tau_lp(h)) for h in base]
    violaciones = 0
    pares = 0
    for i, (a, t1, l1) in enumerate(datos):
        if t1 <= l1:
            continue
        for b, t2, l2 in datos[i:]:
            if t2 <= l2:
                continue
            pares += 1
            g = Fraction(s.tau_ilp(s.producto_caja(a, b)), 1) / (l1 * l2)
            if g > (Fraction(t1, 1) / l1) * (Fraction(t2, 1) / l2):
                violaciones += 1
    print("pares comprobados:", pares, "violaciones g_box <= g1g2:", violaciones)


if __name__ == "__main__":
    main()

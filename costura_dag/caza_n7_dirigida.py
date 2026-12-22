"""Busqueda dirigida n=7: 3-uniformes tau=2 via par transversal {a,b}, y mixtos.

Estructura: W = 5 vertices. A' y B' son familias de 2-subsets de W
cross-intersecantes (ningun S en A' disjunto de T en B'). C opcional con
aristas {a,b,w}. Se muestrea y luego se intenta barrido estructurado.
"""
from __future__ import annotations

import itertools
import random
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

W = list(range(5))
PAIRS = list(itertools.combinations(W, 2))
PAIR_BITS = {p: 1 << i for i, p in enumerate(PAIRS)}


def tau_h_peq(E, V):
    # E edges as tuples on V (small)
    for v in V:
        if all(v in e for e in E):
            return 1
    for a, b in itertools.combinations(V, 2):
        if all(a in e or b in e for e in E):
            return 2
    for T in itertools.combinations(V, 3):
        Ts = set(T)
        if all(Ts & set(e) for e in E):
            return 3
    return len(V)


def tau_fib(E, n, t):
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, t, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def tau_box(E, n):
    Vv = [(i, j) for i in range(n) for j in range(n)]
    idx = {x: k for k, x in enumerate(Vv)}
    rows = []
    for e1 in E:
        for e2 in E:
            row = np.zeros(len(Vv))
            for i in e1:
                for j in e2:
                    row[idx[(i, j)]] = 1.0
            rows.append(row)
    A = np.array(rows)
    res = milp(c=np.ones(len(Vv)), integrality=np.ones(len(Vv)), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, 1, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def cross_ok(A, B):
    return all(set(s) & set(t) for s in A for t in B)


def build_from(Ap, Bp, Cp, n=7):
    a, b = 5, 6
    E = []
    for S in Ap:
        E.append(tuple(sorted((a, *S))))
    for T in Bp:
        E.append(tuple(sorted((b, *T))))
    for w in Cp:
        E.append(tuple(sorted((a, b, w))))
    return E


def eval_fam(E, n):
    V = list(range(n))
    act = sorted(set().union(*map(set, E)))
    remap = {v: i for i, v in enumerate(act)}
    Er = [tuple(sorted(remap[v] for v in e)) for e in E]
    k = len(act)
    t = tau_h_peq(Er, list(range(k)))
    tt = tau_fib(Er, k, t)
    tb = tau_box(Er, k)
    return t, tt, tb, tb - tt, k, Er


def random_cross(rng):
    # genera A' al azar, luego B' = subconjunto de pares que cortan a todo A'
    Ap = []
    for p in PAIRS:
        if rng.random() < rng.choice([0.15, 0.3, 0.5]):
            Ap.append(p)
    if not Ap:
        return None
    valid = [q for q in PAIRS if all(set(q) & set(p) for p in Ap)]
    rng.shuffle(valid)
    Bp = [q for q in valid if rng.random() < rng.choice([0.2, 0.4, 0.7])]
    if not Bp:
        return None
    Cp = [w for w in W if rng.random() < 0.3]
    return Ap, Bp, Cp


def main():
    rng = random.Random(20261218)
    t0 = time.time()
    hallados = []
    n_eval = 0
    for trial in range(1200):
        x = random_cross(rng)
        if x is None:
            continue
        Ap, Bp, Cp = x
        E = build_from(Ap, Bp, Cp)
        t, tt, tb, D, k, Er = eval_fam(E, 7)
        if t != 2:
            continue
        n_eval += 1
        if D > 0:
            hallados.append((Ap, Bp, Cp, t, tt, tb, D, Er))
            print("HALLADO:", hallados[-1])
            break
    print(f"n=7 3-uniforme tau=2: eval={n_eval}, hallados={len(hallados)}, t={time.time()-t0:.1f}s")

    # Tambien: perturbaciones de Fano + aristas pequenas (mixto)
    print("\n== Fano + aristas de tamano 2")
    F = [(0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2)]
    # pares que intersecan a todas las lineas? Probamos agregar pares/quitando lineas
    hall2 = []
    eval2 = 0
    for r in range(4, 8):
        for lines in itertools.combinations(F, r):
            for p in itertools.combinations(range(7), 2):
                E = list(lines) + [p]
                # chequeo intersecante
                if not all(set(e) & set(f) for i, e in enumerate(E) for f in E[i + 1:]):
                    continue
                t, tt, tb, D, k, Er = eval_fam(E, 7)
                eval2 += 1
                if D > 0:
                    hall2.append((r, p, t, tt, tb, D, Er))
                    print("HALLADO2:", hall2[-1])
                    break
            if hall2:
                break
        if hall2:
            break
    print(f"Fano subfamilias + 1 par: eval={eval2}, hallados={len(hall2)}")


if __name__ == "__main__":
    main()

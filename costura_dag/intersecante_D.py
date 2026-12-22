"""Busca H intersecante con D(H,H) = tau(H boxtimes H) - tau_{tau(H)}(H) > 0.

Uso: generacion aleatoria de familias intersecantes en n=5,6 y tambien
familias estructuradas (subfamilias de Fano, completas k-uniformes, etc.).
"""
from __future__ import annotations

import itertools
import random
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def tau_h(E, V):
    n = len(V)
    m = len(E)
    if m == 0:
        return 0
    A = np.zeros((m, n))
    for i, e in enumerate(E):
        for v in e:
            A[i, V.index(v)] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, 1, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def tau_fib(E, V, t):
    """min sum n_a entero, n_a>=0, sum_{a in A} n_a >= t."""
    n = len(V)
    m = len(E)
    A = np.zeros((m, n))
    for i, e in enumerate(E):
        for v in e:
            A[i, V.index(v)] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n),
               bounds=Bounds(0, t),
               constraints=LinearConstraint(A, t, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def tau_box(E1, V1, E2, V2):
    """tau(H1 boxtimes H2) por ILP sobre (u,v)."""
    V = [(u, v) for u in V1 for v in V2]
    idx = {x: i for i, x in enumerate(V)}
    a_list = []
    for e1 in E1:
        for e2 in E2:
            row = np.zeros(len(V))
            for u in e1:
                for v in e2:
                    row[idx[(u, v)]] = 1.0
            a_list.append(row)
    A = np.array(a_list)
    res = milp(c=np.ones(len(V)), integrality=np.ones(len(V)),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, 1, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def es_intersecante(edges):
    E = [set(e) for e in edges]
    return all(E[i] & E[j] for i in range(len(E)) for j in range(i + 1, len(E)))


def analiza(n, edges, verbose=False):
    V = list(range(n))
    E = [tuple(sorted(e)) for e in edges]
    t = tau_h(E, V)
    tt = tau_fib(E, V, t)
    tb = tau_box(E, V, E, V)
    D = tb - tt
    if verbose or D > 0:
        print(f"n={n} edges={E} t={t} tau_t={tt} tau_box={tb} D={D}")
    return D, t, tt, tb


def familia_aleatoria(n, rng, p):
    subs = [tuple(sorted(c)) for k in range(1, n + 1) for c in itertools.combinations(range(n), k)]
    rng.shuffle(subs)
    chosen = []
    for s in subs:
        if rng.random() < p and all(set(s) & set(c) for c in chosen):
            chosen.append(s)
    return chosen


def main():
    rng = random.Random(20261218)
    hallados = []
    # 1) n=5 aleatorio
    for trial in range(3000):
        p = rng.choice([0.15, 0.3, 0.5, 0.8])
        E = familia_aleatoria(5, rng, p)
        if len(E) < 2 or not es_intersecante(E):
            continue
        D, t, tt, tb = analiza(5, E)
        if D > 0:
            hallados.append((5, sorted(E), t, tt, tb, D))
            print("HALLADO", hallados[-1])
            break
    print("n=5 aleatorio: hallados =", len(hallados), "| trials=3000")
    # 2) n=6 aleatorio, mas trials chico porque ILP es mas caro
    hallados6 = []
    for trial in range(400):
        p = rng.choice([0.1, 0.2, 0.4])
        E = familia_aleatoria(6, rng, p)
        if len(E) < 2 or len(E) > 10 or not es_intersecante(E):
            continue
        D, t, tt, tb = analiza(6, E)
        if D > 0:
            hallados6.append((6, sorted(E), t, tt, tb, D))
            print("HALLADO6", hallados6[-1])
            break
    print("n=6 aleatorio: hallados =", len(hallados6), "| trials=400")

    # 3) familias estructuradas conocidas
    print("\n== estructuradas")
    casos = []
    # Fano menos una linea
    F = [(0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2)]
    for i in range(7):
        casos.append((7, [e for j, e in enumerate(F) if j != i]))
    # todos los k-subsets de m (intersecante si 2k>m)
    for m, k in [(4, 3), (5, 3), (5, 4), (6, 4), (7, 4)]:
        casos.append((m, list(itertools.combinations(range(m), k))))
    # 3-subsets de 5 menos uno
    base = list(itertools.combinations(range(5), 3))
    for i in range(len(base)):
        e2 = [e for j, e in enumerate(base) if j != i]
        if es_intersecante(e2):
            casos.append((5, e2))
    for n, E in casos:
        if es_intersecante(E):
            analiza(n, E, verbose=True)


if __name__ == "__main__":
    main()

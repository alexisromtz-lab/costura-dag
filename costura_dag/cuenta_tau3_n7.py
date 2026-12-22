"""Cuenta familias 3-uniformes intersecantes n=7 con tau=3 y prepara
candidatas (tau_3 < 7). Genera por recursion sobre Kneser KG(7,3).
"""
from __future__ import annotations

import itertools
import sys
from collections import Counter
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

T = list(itertools.combinations(range(7), 3))
N = len(T)
ADJ = [0] * N
for i, t in enumerate(T):
    s = set(t)
    for j, u in enumerate(T):
        if i != j and s.isdisjoint(u):
            ADJ[i] |= 1 << j

# masks de triples disjuntos de cada par
AVOID = []
for a in range(7):
    for b in range(a + 1, 7):
        m = 0
        for i, t in enumerate(T):
            if a not in t and b not in t:
                m |= 1 << i
        AVOID.append(m)

PC = lambda x: bin(x).count("1")


def tau_es_3(mask):
    return all(mask & m for m in AVOID)


def active_vertices(mask):
    s = 0
    x = mask
    while x:
        b = x & -x
        i = b.bit_length() - 1
        x ^= b
        for v in T[i]:
            s |= 1 << v
    return PC(s)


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
    V = [(i, j) for i in range(n) for j in range(n)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e1 in E:
        for e2 in E:
            row = np.zeros(len(V))
            for i in e1:
                for j in e2:
                    row[idx[(i, j)]] = 1.0
            rows.append(row)
    A = np.array(rows)
    res = milp(c=np.ones(len(V)), integrality=np.ones(len(V)), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, 1, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def main():
    total = 0
    tau3 = 0
    dist = Counter()
    ejemplos = []
    # recursion enumerate independent sets; accumulate mask
    def rec(avail, mask):
        nonlocal total, tau3
        if avail == 0:
            if mask == 0:
                return
            total += 1
            if tau_es_3(mask):
                tau3 += 1
                k = active_vertices(mask)
                dist[k] += 1
                if len(ejemplos) < 20:
                    E = [T[i] for i in range(N) if (mask >> i) & 1]
                    ejemplos.append((k, len(E), E))
            return
        # elegir vertice de mayor grado en avail
        best = -1
        bd = -1
        x = avail
        while x:
            b = x & -x
            v = b.bit_length() - 1
            x ^= b
            d = PC(ADJ[v] & avail)
            if d > bd:
                bd = d
                best = v
        v = best
        # excluir v
        rec(avail & ~(1 << v), mask)
        # incluir v
        rec(avail & ~(1 << v) & ~ADJ[v], mask | (1 << v))

    rec((1 << N) - 1, 0)
    print("total no vacias:", total)
    print("tau=3:", tau3)
    print("por vertices activos:", dict(sorted(dist.items())))
    for e in ejemplos[:10]:
        print("ejemplo k=%d m=%d: %s" % e)
    # Nota: solo las de k<=6 ya cubiertas; guardar k=7 pendientes.


if __name__ == "__main__":
    main()

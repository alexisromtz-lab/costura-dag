"""Evalua las 3390 familias 3-uniformes intersecantes n=7 con tau=3 y
todos los 7 vertices activos (k=6 y k=5 ya cubiertos por barrido n<=6).
Busca D>0.
"""
from __future__ import annotations

import itertools
import json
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


def gen_k7():
    out = []

    def rec(avail, mask):
        if avail == 0:
            if mask and tau_es_3(mask) and active_vertices(mask) == 7:
                out.append(mask)
            return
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
        rec(avail & ~(1 << v), mask)
        rec(avail & ~(1 << v) & ~ADJ[v], mask | (1 << v))

    rec((1 << N) - 1, 0)
    return out


def main():
    masks = gen_k7()
    print("k=7 tau=3 familias etiquetadas:", len(masks))
    tt_hist = Counter()
    cand = []
    for idx, mask in enumerate(masks):
        E = [T[i] for i in range(N) if (mask >> i) & 1]
        tt = tau_fib(E, 7, 3)
        tt_hist[tt] += 1
        if tt < 7:
            cand.append((mask, E, tt))
        if (idx + 1) % 500 == 0:
            print(f"  tt procesadas {idx+1}/{len(masks)}; tt_hist={dict(sorted(tt_hist.items()))}; cand={len(cand)}", flush=True)
    print("tau_3 hist:", dict(sorted(tt_hist.items())))
    print("candidatas tau_3<7:", len(cand))
    hallados = []
    D_hist = Counter()
    for mask, E, tt in cand:
        tb = tau_box(E, 7)
        D = tb - tt
        D_hist[(tt, tb, D)] += 1
        if D > 0:
            hallados.append({"E": E, "t": 3, "tau_t": tt, "tau_box": tb, "D": D})
            print("HALLADO:", hallados[-1])
            break
    print("D hist:", dict(D_hist), "hallados:", len(hallados))
    with open("barrido_3uniforme_n7_tau3_k7.json", "w", encoding="utf-8") as f:
        json.dump({"n_familias_etiquetadas": len(masks), "tau3_hist": dict(tt_hist),
                   "candidatas": len(cand), "D_hist": {str(k): v for k, v in D_hist.items()},
                   "hallados": hallados}, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

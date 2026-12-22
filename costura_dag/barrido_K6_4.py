"""Barrido de todas las subfamilias de K_6^(4) (aristas de tamano 4),
deduplicadas bajo S6, buscando D>0. K_6^(4) es intersecante, tau=3, tau_3=5.
"""
from __future__ import annotations

import itertools
import json
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

N = 6
EDGES = list(itertools.combinations(range(N), 4))
M = len(EDGES)  # 15


def build_tables():
    perms = list(itertools.permutations(range(N)))
    # split 15 bits into chunks 5,5,5 -> tables 120*3*32
    maps = []
    for p in perms:
        m = [0] * M
        for i, e in enumerate(EDGES):
            im = tuple(sorted(p[x] for x in e))
            j = EDGES.index(im)
            m[i] = 1 << j
        maps.append(m)
    tabs = []
    for m in maps:
        tt = []
        for c in range(3):
            tab = [0] * 32
            for mask in range(32):
                v = 0
                for j in range(5):
                    if (mask >> j) & 1:
                        v |= m[5 * c + j]
                tab[mask] = v
            tt.append(tab)
        tabs.append(tt)
    return perms, tabs


def canon(mask, tabs):
    best = None
    c0 = mask & 31
    c1 = (mask >> 5) & 31
    c2 = (mask >> 10) & 31
    for tm in tabs:
        v = tm[0][c0] | tm[1][c1] | tm[2][c2]
        if best is None or v < best:
            best = v
    return best


def tau_h(E, n=6):
    for r in range(1, n + 1):
        for T in itertools.combinations(range(n), r):
            Ts = set(T)
            if all(Ts & set(e) for e in E):
                return r


def tau_fib(E, n, t):
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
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
                    row[idx[(i, j)]] = 1
            rows.append(row)
    A = np.array(rows)
    res = milp(c=np.ones(len(V)), integrality=np.ones(len(V)), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, 1, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def main():
    perms, tabs = build_tables()
    classes = set()
    for mask in range(1, 1 << M):
        classes.add(canon(mask, tabs))
    print("subfamilias K6^4 no vacias (orbits S6):", len(classes))
    dist = Counter()
    hallados = []
    cand = 0
    for mask in sorted(classes):
        E = [EDGES[i] for i in range(M) if (mask >> i) & 1]
        act = sorted(set().union(*map(set, E)))
        k = len(act)
        if k < 4 or k > 6:
            pass
        t = tau_h(E, 6)
        if t != 3:
            continue
        tt = tau_fib(E, 6, t)
        if tt >= 6:
            continue
        cand += 1
        tb = tau_box(E, 6)
        D = tb - tt
        dist[(len(E), k, t, tt, tb, D)] += 1
        if D > 0:
            hallados.append({"E": E, "len": len(E), "t": t, "tau_t": tt, "tau_box": tb, "D": D})
            print("HALLADO:", hallados[-1])
    print("candidatas t=3 tt<6:", cand)
    print("dist:", dict(sorted(dist.items())))
    with open("barrido_subfamilias_K6_4.json", "w", encoding="utf-8") as f:
        json.dump({"clases": len(classes), "hallados": hallados,
                   "dist": [{"key": list(k), "n": v} for k, v in sorted(dist.items())]}, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

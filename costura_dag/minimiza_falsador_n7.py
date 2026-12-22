"""Minimiza el falsador n=7 (intersecante general, tau=3, tau_t=6, tau_box=7)
por eliminiacion de aristas, manteniendo D>0. Guarda resultado.
"""
from __future__ import annotations

import itertools
import json
import random

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

FOUND = [(0, 1, 2, 3), (1, 2, 4), (0, 1, 4, 5, 6), (0, 2, 3, 5), (0, 2, 3, 5, 6), (0, 4, 6), (1, 3, 4, 6), (0, 1, 3, 4), (0, 2, 3, 4, 5), (3, 4, 5, 6), (0, 1, 5, 6), (1, 3, 4), (0, 1, 2, 5, 6), (0, 1, 4, 5), (0, 3, 4, 5, 6), (2, 3, 4, 5), (0, 3, 4, 6), (1, 2, 3, 5, 6), (0, 1, 4, 6), (0, 1, 2, 4, 6), (1, 2, 3, 4, 6), (0, 2, 3, 4, 6), (0, 4, 5), (2, 4, 5), (0, 1, 2, 6), (2, 4, 6), (2, 3, 4, 5, 6), (1, 4, 5, 6)]


def tau_h(E, n):
    for r in range(1, n + 1):
        for T in itertools.combinations(range(n), r):
            Ts = set(T)
            if all(Ts & set(e) for e in E):
                return r
    return n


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


def eval_E(E):
    act = sorted(set().union(*map(set, E)))
    remap = {v: i for i, v in enumerate(act)}
    Er = sorted(set(tuple(sorted(remap[v] for v in e)) for e in E))
    k = len(act)
    # intersecante
    for i, e in enumerate(Er):
        for f in Er[i + 1:]:
            if not (set(e) & set(f)):
                return None
    t = tau_h(Er, k)
    tt = tau_fib(Er, k, t)
    if tt >= k + 5:  # no
        pass
    tb = tau_box(Er, k)
    return {"E": Er, "k": k, "t": t, "tt": tt, "tb": tb, "D": tb - tt}


def main():
    base = eval_E(FOUND)
    print("base:", base)
    assert base["D"] > 0
    best = base
    rng = random.Random(1)
    # intentos de minimizacion con ordenes aleatorios
    for attempt in range(6):
        E = list(best["E"])
        changed = True
        while changed:
            changed = False
            order = list(range(len(E)))
            rng.shuffle(order)
            for idx in order:
                if idx >= len(E):
                    continue
                cand = E[:idx] + E[idx + 1:]
                if not cand:
                    continue
                r = eval_E(cand)
                if r is not None and r["D"] > 0:
                    E = r["E"]
                    best = r
                    changed = True
                    print(f"  attempt {attempt} reducido a {len(E)} aristas: {r}")
                    break
            if not changed:
                break
        print("attempt", attempt, "len", len(E), "D", best["D"], "t", best["t"], "tt", best["tt"], "tb", best["tb"])
    print("BEST:", json.dumps(best, ensure_ascii=False))
    with open("falsador_intersecante_n7.json", "w", encoding="utf-8") as f:
        json.dump(best, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

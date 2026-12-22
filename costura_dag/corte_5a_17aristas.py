"""Fase 5a: test de 17 aristas -> D=3?

Sobre las dos realizaciones extremales de 18 aristas (n=14 y n=15), se elimina
uno de los 18 triples del soporte A3 y se re-pega con ceros minimos (un cero
distinto por cada pareja complementaria completa restante). Se mide exacto
tau, tau_3, tau_box y D.
"""
from __future__ import annotations

import itertools
import json
import os
import time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
FULL = list(itertools.combinations(range(6), 3))


def build(A3):
    S = set(A3)
    pairs = []
    for t in sorted(FULL):
        if t not in S:
            continue
        c = tuple(sorted(set(range(6)) - set(t)))
        if c in S and t < c:
            pairs.append((t, c))
    zmap = {}
    for idx, (a, b) in enumerate(pairs):
        zmap[a] = zmap[b] = 6 + idx
    E = []
    for t in sorted(A3):
        e = list(t)
        if t in zmap:
            e.append(zmap[t])
        E.append(tuple(sorted(set(e))))
    return 6 + len(pairs), E, len(pairs)


def tau_h(N, E):
    for k in range(1, 4):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc.intersection(e) for e in E):
                return k
    return 4


def tau_fib(N, E, t):
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    res = milp(
        np.ones(N),
        integrality=np.ones(N),
        bounds=Bounds(np.zeros(N), np.full(N, t)),
        constraints=LinearConstraint(A, np.full(len(E), t), np.full(len(E), np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(res.fun))


def tau_box(N, E):
    n = N * N
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(n)
            for i in e:
                for j in f:
                    row[i * N + j] = 1
            rows.append(row)
    res = milp(
        np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(np.array(rows), np.ones(len(rows)), np.full(len(rows), np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(res.fun))


def main():
    bases = {
        "n14_18aristas": [t for t in FULL if t not in [(0, 1, 2), (0, 1, 3)]],
        "n15_18aristas": [t for t in FULL if t not in [(0, 1, 2), (3, 4, 5)]],
    }
    seen = {}
    results = []
    for bname, A3 in bases.items():
        for rem in A3:
            A17 = tuple(sorted(t for t in A3 if t != rem))
            if A17 in seen:
                continue
            seen[A17] = (bname, rem)
            N, E, z = build(A17)
            th = tau_h(N, E)
            tt = tau_fib(N, E, th) if th else None
            tb = tau_box(N, E) if th == 3 else None
            D = (tb - tt) if tb is not None else None
            rec = {"base": bname, "triple_eliminado": list(rem), "A3_size": len(A17),
                   "N": N, "m": len(E), "zeros": z, "tau": th, "tau_t": tt,
                   "tau_box": tb, "D": D}
            results.append(rec)
            print(len(results), bname, rem, "N", N, "t", th, "tt", tt, "tb", tb, "D", D, flush=True)
    summary = {
        "total_A3_unicos": len(results),
        "D3_alcanzados": sum(1 for r in results if r["D"] == 3),
        "D2_alcanzados": sum(1 for r in results if r["D"] == 2),
        "D1_alcanzados": sum(1 for r in results if r["D"] == 1),
        "D0": sum(1 for r in results if r["D"] == 0),
        "resultados": results,
    }
    out = os.path.join(HERE, "corte_5a_17aristas.json")
    with open(out, "w") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print("escrito", out, {k: summary[k] for k in ["total_A3_unicos", "D3_alcanzados", "D2_alcanzados", "D1_alcanzados", "D0"]})


if __name__ == "__main__":
    main()

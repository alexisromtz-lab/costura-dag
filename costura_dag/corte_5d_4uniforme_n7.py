"""Fase 5d: 4-uniforme en n=7 con 17 aristas (mejora sobre 19).

Certifica exacto el testigo de 17 aristas obtenido por minimizacion greedy
aleatoria sobre A(v), v=(2,1,1,1,1,0,0). No se afirma minimo absoluto.
"""
from __future__ import annotations

import itertools
import json
import os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
E17 = [
    (0, 1, 2, 4), (0, 1, 2, 5), (0, 1, 3, 4), (0, 1, 3, 6),
    (0, 1, 5, 6), (0, 2, 3, 6), (0, 2, 4, 5), (0, 2, 5, 6),
    (0, 3, 4, 6), (0, 3, 5, 6), (0, 4, 5, 6), (1, 2, 3, 5),
    (1, 2, 4, 5), (1, 2, 4, 6), (1, 3, 4, 5), (1, 3, 4, 6),
    (2, 3, 4, 6),
]


def tau_h(E):
    for k in range(1, N + 1):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc.intersection(e) for e in E):
                return k
    return N


def tau_fib(E, t):
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    res = milp(
        np.ones(N), integrality=np.ones(N), bounds=Bounds(np.zeros(N), np.full(N, t)),
        constraints=LinearConstraint(A, np.full(len(E), t), np.full(len(E), np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(res.fun))


def tau_box(E):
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
        np.ones(n), integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(np.array(rows), np.ones(len(rows)), np.full(len(rows), np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(res.fun))


def main():
    E = [tuple(sorted(e)) for e in E17]
    th = tau_h(E)
    tt = tau_fib(E, th)
    tb = tau_box(E)
    out = {
        "n": N, "m": len(E), "uniformidad": 4, "edges": [list(e) for e in E],
        "tau": th, "tau_3": tt, "tau_box": tb, "D": tb - tt,
        "umbral_anterior": 19, "umbral_observado": len(E),
        "nota": "mejora por minimizacion greedy aleatoria; no se afirma minimo absoluto",
    }
    path = os.path.join(HERE, "corte_5d_4uniforme_n7.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path, "t", th, "tt", tt, "tb", tb, "D", tb - tt)


if __name__ == "__main__":
    main()

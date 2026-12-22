"""Barrido de subfamilias de F7 (quitar 1,2,3 o mas lineas) buscando D>0.

Todas las lineas de Fano se cortan dos a dos, asi que toda subfamilia es
intersecante. Se calcula tau, tau_t con t=tau y tau_box por ILP exacto.
"""
from __future__ import annotations

import itertools
import json
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

FANO = [(0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2)]
N = 7


def tau_h(E, n):
    if not E:
        return 0
    # exacto por fuerza bruta sobre vertices (n<=7)
    for k in range(1, n + 1):
        for T in itertools.combinations(range(n), k):
            Ts = set(T)
            if all(Ts & set(e) for e in E):
                return k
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


def tau_box(E1, n1, E2, n2):
    V = [(i, j) for i in range(n1) for j in range(n2)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e1 in E1:
        for e2 in E2:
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
    resumen = {}
    por_tam = Counter()
    D_dist = Counter()
    ejemplos_Dpos = []
    detalle = []
    for r in range(1, 8):
        for idx in itertools.combinations(range(7), r):
            E = [FANO[i] for i in idx]
            if len(E) == 0:
                continue
            t = tau_h(E, N)
            tt = tau_fib(E, N, t)
            tb = tau_box(E, N, E, N)
            D = tb - tt
            D_dist[(r, D)] += 1
            if D > 0:
                ejemplos_Dpos.append({"lineas": [FANO[i] for i in idx], "t": t, "tau_t": tt, "tau_box": tb, "D": D})
            detalle.append({"idx": list(idx), "t": t, "tau_t": tt, "tau_box": tb, "D": D})
    print("Subfamilias de F7 (todas 127): distribucion (tamano, D) -> conteo")
    for k in sorted(D_dist):
        print("  ", k, D_dist[k])
    print("D>0 ejemplos:", len(ejemplos_Dpos))
    for x in ejemplos_Dpos[:10]:
        print("  ", x)
    # resumen por tamano
    print("\nPor tamano: min/max tau_t, D")
    for r in range(1, 8):
        vals = [d for d in detalle if len(d["idx"]) == r]
        print(f"  r={r}: n={len(vals)}, D={sorted(set(d['D'] for d in vals))}, "
              f"tau_t={sorted(set(d['tau_t'] for d in vals))}, t={sorted(set(d['t'] for d in vals))}")
    out = {"D_dist": {f"{k[0]},{k[1]}": v for k, v in D_dist.items()}, "ejemplos_Dpos": ejemplos_Dpos}
    with open("barrido_f7_subfamilias.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

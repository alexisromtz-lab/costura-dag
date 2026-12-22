"""Fase 5b: existencia de tau_3 = 8 con D = 1.

Parte del testigo certificado tau_3=7 (15 aristas, n=11). Su unico cubrimiento
3-fold de suma 7 es w=(2,1,1,1,1,1,0,0,0,0,0). Se buscan aristas nuevas S que:
  - intersecten todas las aristas y un transversal de tamano 3 (mantienen tau=3),
  - tengan w(S)<=2 (matan el unico 7-cover).
Hay 37 aristas asi. Anadiendo S*=(0,6,7,8,9) se obtiene:
  tau=3, tau_3=8, tau_box=9, D=1 (16 aristas, n=11), saturando la cota de capa.
"""
from __future__ import annotations

import itertools
import json
import os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))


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


def covers_of_sum(N, E, t, s):
    out = []

    def rec(i, rem, cur):
        if i == N - 1:
            cur.append(rem)
            if all(sum(cur[v] for v in e) >= t for e in E):
                out.append(tuple(cur))
            cur.pop()
            return
        for x in range(rem + 1):
            cur.append(x)
            rec(i + 1, rem - x, cur)
            cur.pop()

    rec(0, s, [])
    return out


def main():
    base = json.load(open(os.path.join(HERE, "corte_3_limite_D.json")))["extra_tau3_7_D2_n11_m15"]
    E = [tuple(e) for e in base["E"]]
    N = base["n"]
    t = base["t"]
    covers7 = covers_of_sum(N, E, t, 7)
    T3 = [T for T in itertools.combinations(range(N), 3) if all(set(T).intersection(e) for e in E)]
    T0 = T3[0]
    killers = []
    for sz in range(3, 7):
        for S in itertools.combinations(range(N), sz):
            ss = set(S)
            if not all(ss.intersection(e) for e in E):
                continue
            if not ss.intersection(T0):
                continue
            if all(sum(w[v] for v in S) <= 2 for w in covers7):
                killers.append(S)
    new_edge = killers[0]  # primer asesino lexicografico
    E2 = E + [tuple(new_edge)]
    th = tau_h(N, E2)
    tt = tau_fib(N, E2, th)
    tb = tau_box(N, E2)
    covers8 = covers_of_sum(N, E2, th, tt)
    out = {
        "base_tau3_7": {"n": N, "m": len(E), "tau": t, "E": [list(e) for e in E]},
        "covers7_count": len(covers7),
        "covers7": [list(c) for c in covers7],
        "transversales3_base": [list(T) for T in T3],
        "asesinos_single_edge_count": len(killers),
        "asesinos": [list(s) for s in killers],
        "arista_anadida": list(new_edge),
        "resultado": {
            "n": N, "m": len(E2), "tau": th, "tau_3": tt, "tau_box": tb,
            "D": tb - tt, "optimal_covers_sum8_count": len(covers8),
            "optimal_covers_sum8_examples": [list(c) for c in covers8[:10]],
            "E": [list(e) for e in E2],
        },
    }
    path = os.path.join(HERE, "corte_5b_tau3_8.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path)
    print("covers7", len(covers7), "asesinos", len(killers), "nuevo", new_edge)
    print("resultado", {k: out["resultado"][k] for k in ["n", "m", "tau", "tau_3", "tau_box", "D", "optimal_covers_sum8_count"]})


if __name__ == "__main__":
    main()

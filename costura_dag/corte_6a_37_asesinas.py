"""Fase 6a: anatomia de las 37 aristas asesinas sobre el testigo tau_3=7.

Cada arista S de las 37 mata el unico 7-cover y preserva interseccion y tau=3.
Se calcula exacto tau, tau_3, tau_box y D para E_base + {S}; se agrupan por
(delta_tau3, delta_tau_box, delta_D) respecto de (tau_3=7, tau_box=9, D=2).
"""
from __future__ import annotations

import itertools
import json
import os
from collections import defaultdict
from multiprocessing import Pool

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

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
        np.ones(N), integrality=np.ones(N), bounds=Bounds(np.zeros(N), np.full(N, t)),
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
        np.ones(n), integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(np.array(rows), np.ones(len(rows)), np.full(len(rows), np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(res.fun))


def eval_one(args):
    S, N, E = args
    E2 = list(E) + [tuple(S)]
    th = tau_h(N, E2)
    tt = tau_fib(N, E2, th)
    tb = tau_box(N, E2)
    return {"S": list(S), "tau": th, "tau_3": tt, "tau_box": tb, "D": tb - tt}


def main():
    base = json.load(open(os.path.join(HERE, "corte_3_limite_D.json")))["extra_tau3_7_D2_n11_m15"]
    E = [tuple(e) for e in base["E"]]
    N = base["n"]
    t0, tt0, tb0, D0 = base["t"], base["tau_t"], base["tau_box"], base["D"]
    killers = [tuple(s) for s in json.load(open(os.path.join(HERE, "corte_5b_tau3_8.json")))["asesinos"]]
    jobs = [(S, N, E) for S in killers]
    with Pool(4) as pool:
        recs = pool.map(eval_one, jobs)
    groups = defaultdict(list)
    for r in recs:
        r["d_tau3"] = r["tau_3"] - tt0
        r["d_tau_box"] = r["tau_box"] - tb0
        r["d_D"] = r["D"] - D0
        key = (r["d_tau3"], r["d_tau_box"], r["d_D"], r["tau_3"], r["tau_box"], r["D"])
        groups[key].append(r["S"])
    recs.sort(key=lambda r: (r["tau_3"], r["tau_box"], r["S"]))
    summary = {
        "N": N, "base_stats": {"tau": t0, "tau_3": tt0, "tau_box": tb0, "D": D0},
        "total_asesinas": len(killers),
        "grupos": [
            {"clave_deltas_stats": list(k), "count": len(v), "ejemplos": v[:6]}
            for k, v in sorted(groups.items())
        ],
        "grupos_counts": {"(" + ",".join(map(str, k)) + ")": len(v) for k, v in sorted(groups.items())},
        "resultados": recs,
        "nota_S_estrella": "S*=(0,6,7,8,9) preserva tau_box=9: el bloque 3x3 permanece; tau_3 sube 7->8 porque el unico 7-cover (2,1,1,1,1,1,0,0,0,0,0) da peso 2 sobre S* y debe invertir +1 en un cero (o +1 en el soporte) para cubrir S*, sin reducir tau_box.",
    }
    path = os.path.join(HERE, "corte_6a_37_asesinas.json")
    with open(path, "w") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print("escrito", path)
    print("grupos_counts", summary["grupos_counts"])
    first = next((r for r in recs if r["S"] == [0, 6, 7, 8, 9]), None)
    print("S*", first)


if __name__ == "__main__":
    main()

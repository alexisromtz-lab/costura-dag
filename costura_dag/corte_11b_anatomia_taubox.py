"""Fase 11b: anatomia de tau_box en no-intersecantes y falsacion de 2*tau+3.

Observaciones a explicar/romper:
  - En los 10 complementos 3-uniformes n=7: tau^c=3 => tau_box=9 = (tau^c)^2
    (transversal x transversal, cota trivial ajustada); tau^c=4 => tau_box=11
    < 16 (se gana 5 sobre la cota trivial).
  - Ajuste: tau_box = 2*tau + 3 (9, 11). Solo 2 puntos.

Casos extremos no intersecantes en n=7:
  - K_7^3 (35 triples): tau=5, tau_3=7, no intersecante. Si tau_box=13
    respalda 2*tau+3; si no, lo falsa.
  - K_7^4 (35 4-conjuntos, complemento de K_7^3): tau=4, tau_3=6. Como dos
    4-conjuntos en 7 siempre se cortan, la diagonal completa (7 pares) es
    box transversal => tau_box <= 7. Se calcula exacto.
Tambien coleccion de casos con tau=5 en n=8? (pesado; se deja como abierto
si los 49-var MILP tardan).

Uso:
  python3 corte_11b_anatomia_taubox.py --caso K7_3
  python3 corte_11b_anatomia_taubox.py --caso K7_4
  python3 corte_11b_anatomia_taubox.py      (fusion)
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7


def tau_h(E):
    for k in range(1, N + 1):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc & set(e) for e in E):
                return k
    return N


def tau3(E):
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    r = milp(np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 3),
             constraints=LinearConstraint(A, 3, np.inf),
             options={"time_limit": 120})
    return int(round(r.fun)) if r.success else None


def tau_box(E, limit=240):
    n = N * N
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(n)
            for i in e:
                for j in f:
                    row[i * N + j] = 1
            rows.append(row)
    A = np.array(rows)
    r = milp(np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, 1, np.inf),
             options={"time_limit": limit, "mip_rel_gap": 0.0})
    if r.success and r.status == 0:
        return int(round(r.fun)), "optimo"
    if r.success:
        return int(round(r.fun)), f"cota_superior_status_{r.status}"
    return None, f"status_{r.status}"


CASOS = {
    "K7_3": [tuple(c) for c in itertools.combinations(range(N), 3)],
    "K7_4": [tuple(c) for c in itertools.combinations(range(N), 4)],
}


def do_caso(name):
    E = CASOS[name]
    t0 = time.time()
    tb, st = tau_box(E)
    out = {
        "caso": name, "m": len(E),
        "tau": tau_h(E), "tau_3": tau3(E),
        "tau_box": tb, "estado": st,
        "D": (tb - tau3(E)) if tb is not None else None,
        "sol_2tau_mas_3": 2 * tau_h(E) + 3,
        "tau_cuadrado": tau_h(E) ** 2,
        "tiempo_s": round(time.time() - t0, 1),
    }
    with open(os.path.join(HERE, f"_11b_parcial_{name}.json"), "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(name, out)


def merge():
    recs = []
    for name in CASOS:
        p = os.path.join(HERE, f"_11b_parcial_{name}.json")
        if os.path.exists(p):
            recs.append(json.load(open(p)))
    out = {"casos": recs,
           "test_2tau_mas_3": {r["caso"]: (r["tau_box"] == r["sol_2tau_mas_3"]) for r in recs}}
    path = os.path.join(HERE, "corte_11b_anatomia_taubox.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("merge", out["test_2tau_mas_3"], path)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--caso":
        do_caso(sys.argv[2])
    else:
        merge()

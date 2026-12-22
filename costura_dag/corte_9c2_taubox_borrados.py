"""Fase 9c (suplemento): valor exacto de tau_box en los 140 borrados con tau=3
de las 10 clases 4-uniformes (m=17 -> m=16).

Se sabe tau_box <= 6 para todos; aqui se decide 5 vs 6 (y posible menor) via
MILP de minimizacion del transversal de caja.

Uso:
  python3 corte_9c2_taubox_borrados.py --clase i
  python3 corte_9c2_taubox_borrados.py    (fusiona)
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time
from collections import Counter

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
    r = milp(np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
             constraints=LinearConstraint(np.array(rows), 1, np.inf),
             options={"time_limit": 120})
    if not r.success:
        raise RuntimeError(r.message)
    return int(round(r.fun))


def do_clase(ci):
    d7 = json.load(open(os.path.join(HERE, "corte_7c_4uniforme_clases.json")))
    cl = [c for c in d7["clases"] if c["clase"] == ci][0]
    E = [tuple(sorted(e)) for e in cl["E_canonica"]]
    recs = []
    t0 = time.time()
    for ei in range(len(E)):
        F = E[:ei] + E[ei + 1:]
        if tau_h(F) != 3:
            continue
        tb = tau_box(F)
        recs.append({"edge_deleted": list(E[ei]), "tau_box": tb, "D": tb - 6})
    out = {"clase": ci, "deleciones_tau3": recs,
           "conteo_tau_box": dict(Counter(r["tau_box"] for r in recs)),
           "tiempo_s": round(time.time() - t0, 1)}
    path = os.path.join(HERE, f"_9c2_parcial_{ci}.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("clase", ci, "tau_box", out["conteo_tau_box"], "tiempo", out["tiempo_s"])


def merge():
    recs = [json.load(open(os.path.join(HERE, f"_9c2_parcial_{ci}.json")))
            for ci in range(10)]
    recs.sort(key=lambda r: r["clase"])
    tot = Counter()
    for r in recs:
        for k, v in r["conteo_tau_box"].items():
            tot[int(k)] += v
    out = {
        "n": N, "m_borrado": 16,
        "clases": recs,
        "conteo_global_tau_box": {str(k): v for k, v in sorted(tot.items())},
        "D_valores": {str(k - 6): v for k, v in sorted(tot.items())},
        "nota": "todo borrado con tau=3 mantiene tau_3=6; tau_box <= 6",
    }
    path = os.path.join(HERE, "corte_9c2_taubox_borrados.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("global tau_box:", dict(tot), "D:", out["D_valores"])
    print("escrito", path)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--clase":
        do_clase(int(sys.argv[2]))
    else:
        merge()

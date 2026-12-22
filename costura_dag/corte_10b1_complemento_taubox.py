"""Fase 10b1: tau_box de los complementos 3-uniformes de las 10 clases S7
(17 triples en n=7). Se sabe tau_3=7 (constante) y no intersecantes.
Se busca si D^c = tau_box - 7 > 0: extenderia D>0 fuera de lo intersecante
(el teorema cerrado 3-uniforme n<=7 pedía intersecante).

Uso:
  python3 corte_10b1_complemento_taubox.py --clase i
  python3 corte_10b1_complemento_taubox.py    (fusiona)
"""
from __future__ import annotations

import json
import os
import sys
import time
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7


def complemento(E):
    return [tuple(sorted(set(range(N)) - set(e))) for e in E]


def tau_box(E, limit=120):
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
             options={"time_limit": limit})
    if r.success:
        return int(round(r.fun)), "ok"
    return None, f"status_{r.status}"


def do_clase(ci):
    d7 = json.load(open(os.path.join(HERE, "corte_7c_4uniforme_clases.json")))
    cl = [c for c in d7["clases"] if c["clase"] == ci][0]
    E = [tuple(sorted(e)) for e in cl["E_canonica"]]
    C = complemento(E)
    t0 = time.time()
    tb, st = tau_box(C)
    out = {"clase": ci, "tau_3_complemento": 7, "tau_box_complemento": tb,
           "D_complemento": (tb - 7) if tb is not None else None,
           "estado": st, "tiempo_s": round(time.time() - t0, 1)}
    with open(os.path.join(HERE, f"_10b1_parcial_{ci}.json"), "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(ci, out)


def merge():
    recs = [json.load(open(os.path.join(HERE, f"_10b1_parcial_{ci}.json")))
            for ci in range(10)]
    recs.sort(key=lambda r: r["clase"])
    dist = Counter((r["tau_box_complemento"], r["D_complemento"]) for r in recs)
    out = {
        "clases": recs,
        "dist_tau_box_D": {f"tau_box={k[0]},D={k[1]}": v for k, v in sorted(dist.items(), key=lambda x: str(x[0]))},
        "n_con_D_positivo": sum(1 for r in recs if (r["D_complemento"] or 0) > 0),
    }
    path = os.path.join(HERE, "corte_10b1_complemento_taubox.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("dist", out["dist_tau_box_D"], "D>0:", out["n_con_D_positivo"])
    print("escrito", path)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--clase":
        do_clase(int(sys.argv[2]))
    else:
        merge()

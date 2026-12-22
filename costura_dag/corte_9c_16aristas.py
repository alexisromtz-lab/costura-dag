"""Fase 9c: busqueda dirigida de falsador 4-uniforme de 16 aristas (n=7) y
dualidad por complemento 3-uniforme de las 10 clases S7.

Para cada clase canonica (17 aristas) y cada arista borrada F = E \\ {e}:
  - tau_h(F), tau_3(F) (MILP n=7),
  - si tau_h(F)=3: decidir si existe transversal de caja de tamano <=6
    (MILP de factibilidad con sum x <= 6).
        factible  -> tau_box(F) <= 6 -> D = tau_box - 6 <= 0, no falsador;
        infactible-> tau_box(F) = 7 (pues F subconjunto de E con tau_box=7)
                     -> FALSADOR 4-uniforme de 16 aristas con (3,6,7,1).
  - ADEMAS se registran invariantes del complemento 3-uniforme E^c
    (17 triples en 7 vertices): tau, tau_3, pares disjuntos, grados.

Uso:
  python3 corte_9c_16aristas.py --clase i
  python3 corte_9c_16aristas.py            (fusiona parciales)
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
             options={"time_limit": 60})
    if not r.success:
        raise RuntimeError(r.message)
    return int(round(r.fun))


def box_rows(E):
    n = N * N
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(n)
            for i in e:
                for j in f:
                    row[i * N + j] = 1
            rows.append(row)
    return np.array(rows)


def box_feasible_le6(E, limit=45):
    n = N * N
    A = box_rows(E)
    r = milp(
        np.zeros(n), integrality=np.ones(n), bounds=Bounds(0, 1),
        constraints=[LinearConstraint(A, 1, np.inf),
                     LinearConstraint(np.ones((1, n)), 0, 6)],
        options={"time_limit": limit},
    )
    if r.status == 0:
        return "factible_le6"
    if r.status == 2:
        return "infactible_le6"
    return f"indeterminado_status_{r.status}"


def tau_box_exact(E, limit=120):
    n = N * N
    A = box_rows(E)
    r = milp(np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, 1, np.inf),
             options={"time_limit": limit})
    if r.success:
        return int(round(r.fun))
    return None


def do_clase(ci):
    d7 = json.load(open(os.path.join(HERE, "corte_7c_4uniforme_clases.json")))
    cl = [c for c in d7["clases"] if c["clase"] == ci][0]
    E = [tuple(sorted(e)) for e in cl["E_canonica"]]
    t0 = time.time()
    del_recs = []
    for ei in range(len(E)):
        F = E[:ei] + E[ei + 1:]
        th = tau_h(F)
        t3 = tau3(F)
        rec = {"edge_deleted": list(E[ei]), "tau": th, "tau_3": t3}
        if th == 3 and t3 == 6:
            st = box_feasible_le6(F)
            rec["box_le6"] = st
            rec["es_falsador_16"] = (st == "infactible_le6")
            if st == "infactible_le6":
                tb = tau_box_exact(F)
                rec["tau_box_exacto"] = tb
                rec["D"] = (tb - t3) if tb is not None else None
        else:
            rec["box_le6"] = None
            rec["es_falsador_16"] = False
            rec["motivo"] = f"tau={th}, tau_3={t3}"
        del_recs.append(rec)
    # complemento 3-uniforme
    C = [tuple(sorted(set(range(N)) - set(e))) for e in E]
    comp = {
        "tau": tau_h(C),
        "tau_3": tau3(C),
        "pares_disjuntos": sum(1 for a, b in itertools.combinations(C, 2)
                               if not (set(a) & set(b))),
        "intersecante": all(set(a) & set(b) for a, b in itertools.combinations(C, 2)),
        "secuencia_grados": sorted([sum(1 for e in C if v in e) for v in range(N)]),
    }
    out = {
        "clase": ci,
        "semillas": cl["semillas"],
        "es_E17": cl["es_E17"],
        "deleciones": del_recs,
        "complemento_3uniforme": comp,
        "tiempo_s": round(time.time() - t0, 1),
    }
    path = os.path.join(HERE, f"_9c_parcial_{ci}.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    nfound = sum(1 for r in del_recs if r["es_falsador_16"])
    nunk = sum(1 for r in del_recs if r.get("box_le6") == "indeterminado" or str(r.get("box_le6", "")).startswith("indeterminado"))
    print(f"clase {ci}: borrados={len(del_recs)} falsadores16={nfound} indeterminados={nunk} "
          f"comp_tau={comp['tau']} comp_tau3={comp['tau_3']} tiempo={out['tiempo_s']}")


def merge():
    recs = []
    for ci in range(10):
        recs.append(json.load(open(os.path.join(HERE, f"_9c_parcial_{ci}.json"))))
    recs.sort(key=lambda r: r["clase"])
    fals = []
    unk = []
    for r in recs:
        for d in r["deleciones"]:
            if d["es_falsador_16"]:
                fals.append({"clase": r["clase"], "edge_deleted": d["edge_deleted"],
                             "tau": d["tau"], "tau_3": d["tau_3"],
                             "tau_box": d.get("tau_box_exacto"), "D": d.get("D")})
            if str(d.get("box_le6", "")).startswith("indeterminado"):
                unk.append({"clase": r["clase"], "edge_deleted": d["edge_deleted"],
                            "box_le6": d["box_le6"]})
    out = {
        "n": N, "m_borrado": 16, "uniformidad": 4,
        "clases": recs,
        "falsadores_16_encontrados": fals,
        "n_falsadores_16": len(fals),
        "indeterminados": unk,
        "n_indeterminados": len(unk),
        "resumen_complementos": [
            {"clase": r["clase"], **r["complemento_3uniforme"]} for r in recs
        ],
        "nota_complemento": "E^c 3-uniforme, 17 triples en n=7: tau_3=7 constante en las 10 clases",
    }
    path = os.path.join(HERE, "corte_9c_16aristas.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("FALSADORES 16:", len(fals), "| indeterminados:", len(unk))
    for f in fals:
        print("  ", f)
    print("escrito", path)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--clase":
        do_clase(int(sys.argv[2]))
    else:
        merge()

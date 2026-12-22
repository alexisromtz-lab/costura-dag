"""Fase 8d: firma de familia de las 10 clases S7 4-uniformes (n=7, m=17).

Para cada clase canonica de Fase 7c se calcula:
  - orden de Aut(E) dentro de S7 (5040 permutaciones),
  - invariantes base (tau, tau_3, tau_box, D),
  - espectro de delecion para tau y tau_3 (17 borrados).

La firma (orden de Aut, secuencia de grados, histogramas de delecion de tau y
tau_3) agrupa las 10 clases en familias de invariantes.

Uso:
  python3 corte_8d_firmas_4uniforme.py --clase i   (escribe parcial)
  python3 corte_8d_firmas_4uniforme.py             (fusiona parciales -> JSON)
"""
from __future__ import annotations

import itertools
import json
import os
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
ALL4 = list(itertools.combinations(range(N), 4))
IDX4 = {e: i for i, e in enumerate(ALL4)}
PERMS = list(itertools.permutations(range(N)))
PMAPS = []
for p in PERMS:
    row = []
    for e in ALL4:
        im = tuple(sorted(p[x] for x in e))
        row.append(1 << IDX4[im])
    PMAPS.append(row)


def aut_order(mask):
    bits = [i for i in range(len(ALL4)) if (mask >> i) & 1]
    cnt = 0
    for row in PMAPS:
        nm = 0
        for i in bits:
            nm |= row[i]
        if nm == mask:
            cnt += 1
    return cnt


def tau_h(E):
    for k in range(1, N + 1):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc.intersection(e) for e in E):
                return k
    return N


def tau3(E):
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    r = milp(np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 3),
             constraints=LinearConstraint(A, 3, np.inf),
             options={"time_limit": 300})
    if not r.success:
        raise RuntimeError(r.message)
    return int(round(r.fun))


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
             options={"time_limit": 300})
    if not r.success:
        raise RuntimeError(r.message)
    return int(round(r.fun))


def do_clase(ci):
    d7 = json.load(open(os.path.join(HERE, "corte_7c_4uniforme_clases.json")))
    cl = [c for c in d7["clases"] if c["clase"] == ci][0]
    E = [tuple(sorted(e)) for e in cl["E_canonica"]]
    m = 0
    for e in E:
        m |= 1 << IDX4[e]
    bth, btt, btb = tau_h(E), tau3(E), tau_box(E)
    spec_h = Counter()
    spec_3 = Counter()
    for ei in range(len(E)):
        F = E[:ei] + E[ei + 1:]
        spec_h[tau_h(F)] += 1
        spec_3[tau3(F)] += 1
    rec = {
        "clase": ci,
        "tamano_orbita_semillas": cl["tamano"],
        "semillas": cl["semillas"],
        "es_E17": cl["es_E17"],
        "secuencia_grados": cl["secuencia_grados"],
        "aut_order": aut_order(m),
        "base_invariantes": [bth, btt, btb, btb - btt],
        "delecion_tau_hist": [{"tau": k, "cuenta": v} for k, v in sorted(spec_h.items())],
        "delecion_tau3_hist": [{"tau_3": k, "cuenta": v} for k, v in sorted(spec_3.items())],
    }
    path = os.path.join(HERE, f"_8d_parcial_{ci}.json")
    with open(path, "w") as f:
        json.dump(rec, f, ensure_ascii=False, indent=2)
    print("clase", ci, "listo", rec["base_invariantes"],
          rec["delecion_tau_hist"], rec["delecion_tau3_hist"])


def merge():
    recs = []
    for ci in range(10):
        recs.append(json.load(open(os.path.join(HERE, f"_8d_parcial_{ci}.json"))))
    recs.sort(key=lambda r: r["clase"])
    fam = defaultdict(list)
    for r in recs:
        sig = (r["aut_order"], tuple(r["secuencia_grados"]),
               tuple((d["tau"], d["cuenta"]) for d in r["delecion_tau_hist"]),
               tuple((d["tau_3"], d["cuenta"]) for d in r["delecion_tau3_hist"]))
        fam[sig].append(r["clase"])
    out = {
        "n": N, "m": 17, "uniformidad": 4,
        "nota": "espectro de delecion para tau y tau_3; tau_box solo base",
        "clases": recs,
        "familias_por_firma": [
            {"clases": sorted(v), "aut_order": k[0],
             "secuencia_grados": list(k[1]),
             "delecion_tau": [list(x) for x in k[2]],
             "delecion_tau3": [list(x) for x in k[3]]}
            for k, v in sorted(fam.items(), key=lambda kv: -len(kv[1]))
        ],
        "numero_familias_por_firma": len(fam),
    }
    path = os.path.join(HERE, "corte_8d_firmas_4uniforme.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    for r in recs:
        print(f"clase {r['clase']:2d} seeds {r['semillas']} E17={r['es_E17']} "
              f"Aut={r['aut_order']} base={r['base_invariantes']} "
              f"del_tau={[(d['tau'],d['cuenta']) for d in r['delecion_tau_hist']]} "
              f"del_tau3={[(d['tau_3'],d['cuenta']) for d in r['delecion_tau3_hist']]}")
    print("familias por firma:", len(fam), "| escrito", path)


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "--clase":
        do_clase(int(sys.argv[2]))
    else:
        merge()

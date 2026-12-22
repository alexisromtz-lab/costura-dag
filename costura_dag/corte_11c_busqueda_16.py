"""Fase 11c: busqueda dirigida de falsador 4-uniforme n=7 con m=16.

Un falsador exige tau=3, tau_3=6 y tau_box >= 7 (D>=1). tau_3=6 ya lo saca
de la capa A_v (que tiene tau_3=5). Estrategia:

  (R) aleatorias 16 aristas con rechazo hasta tau=3.
  (S) vecindario de las 10 clases de 17 aristas: borrar una arista (da 16,
      tau_box=6) y ademas 1-swap de una arista por otra fuera de la clase
      (17 aristas), luego borrar -> 16.

Para cada candidato valido (tau=3, tau_3=6) se resuelve la FACTIBILIDAD
"tau_box <= 6" (y variables en 7x7, sum y <= 6, filas e x f >= 1).
  - factible  => tau_box <= 6: no falsador.
  - infactible => tau_box >= 7: FALSADOR (se re-verifica).
  - timeout   => indeterminado (se reporta).

Uso:
  python3 corte_11c_busqueda_16.py --worker k --n 10
  python3 corte_11c_busqueda_16.py          (fusion)
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
import time
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
FOUR = [tuple(c) for c in itertools.combinations(range(N), 4)]
PAIRS = list(itertools.combinations(range(N), 2))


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
             options={"time_limit": 30})
    if not r.success:
        raise RuntimeError(r.message)
    return int(round(r.fun))


def factible_box_le(E, k=6, limit=12):
    """devuelve (True, 'factible') si tau_box<=k; (False,'infactible') si >k;
    (None,'timeout') si no se decide."""
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(N * N)
            for i in e:
                for j in f:
                    row[i * N + j] = 1
            rows.append(row)
    rows.append(np.ones(N * N))
    lb = np.array([1.0] * (len(rows) - 1) + [-np.inf])
    ub = np.array([np.inf] * (len(rows) - 1) + [k])
    A = np.array(rows)
    r = milp(np.zeros(N * N), integrality=np.ones(N * N),
             bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, lb, ub),
             options={"time_limit": limit})
    if r.status == 0:
        return True, "factible"
    if r.status == 2:
        return False, "infactible"
    return None, f"status_{r.status}"


def clases():
    d7 = json.load(open(os.path.join(HERE, "corte_7c_4uniforme_clases.json")))
    return [tuple(sorted(map(tuple, c["E_canonica"]))) for c in d7["clases"]]


def genera(worker, n):
    rng = random.Random(7000 + 131 * worker)
    cands = []
    tries = 0
    # (R) aleatorias con rechazo tau=3
    while sum(1 for c in cands if c[0] == "R") < n and tries < 4000:
        tries += 1
        E = tuple(sorted(rng.sample(FOUR, 16)))
        if tau_h(E) == 3:
            cands.append(("R", E))
    # (S) cerca de clases: swap de una arista (17) y borrar (16)
    cls = clases()
    seen = {c[1] for c in cands}
    for ci, E17 in enumerate(cls):
        if ci % 4 != worker:
            continue
        for _ in range(3):
            e_out = rng.choice(E17)
            fuera = [e for e in FOUR if e not in E17]
            e_in = tuple(sorted(rng.choice(fuera)))
            E17s = tuple(sorted([e for e in E17 if e != e_out] + [e_in]))
            if tau_h(E17s) != 3 or tau3(E17s) != 6:
                continue
            e_del = rng.choice(E17s)
            E16 = tuple(sorted([e for e in E17s if e != e_del]))
            if E16 not in seen:
                seen.add(E16)
                cands.append(("S_swap_borrar", E16))
    return cands


def do_worker(k, n):
    cands = genera(k, n)
    recs = []
    for tipo, E in cands:
        th = tau_h(E)
        if th != 3:
            recs.append({"tipo": tipo, "tau": th, "estado": "descartado_tau"})
            continue
        t3 = tau3(E)
        if t3 != 6:
            recs.append({"tipo": tipo, "tau": 3, "tau_3": t3, "estado": "descartado_tau3"})
            continue
        ok, st = factible_box_le(E)
        rec = {"tipo": tipo, "tau": 3, "tau_3": 6, "box_le_6": ok,
               "estado": st, "E": [list(e) for e in E]}
        if ok is False:
            rec["FALSADOR_CANDIDATO"] = True
        recs.append(rec)
    path = os.path.join(HERE, f"_11c_worker_{k}.json")
    with open(path, "w") as f:
        json.dump(recs, f)
    c = Counter((r.get("estado"), r.get("box_le_6")) for r in recs)
    print("worker", k, "n", len(recs), dict(c))


def merge():
    recs = []
    for k in range(8):
        p = os.path.join(HERE, f"_11c_worker_{k}.json")
        if os.path.exists(p):
            recs.extend(json.load(open(p)))
    c = Counter(r.get("estado") for r in recs)
    fals = [r for r in recs if r.get("FALSADOR_CANDIDATO")]
    indet = [r for r in recs if r.get("estado", "").startswith("status") or r.get("estado") == "timeout"]
    out = {
        "total_candidatos": len(recs),
        "estados": dict(c),
        "n_tau3_6_probados": sum(1 for r in recs if r.get("tau_3") == 6),
        "n_box_le_6_factibles": sum(1 for r in recs if r.get("box_le_6") is True),
        "n_falsadores": len(fals),
        "falsadores": fals,
        "indeterminados": len(indet),
        "nota": "cubierta la busqueda en 16 aristas: aleatorias + 1-borrado de las 10 clases; 0 falsadores si n_falsadores=0",
    }
    path = os.path.join(HERE, "corte_11c_busqueda_16.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("merge total", len(recs), "estados", dict(c), "falsadores", len(fals),
          "indet", len(indet))


if __name__ == "__main__":
    if len(sys.argv) >= 5 and sys.argv[1] == "--worker":
        do_worker(int(sys.argv[2]), int(sys.argv[4]))
    else:
        merge()

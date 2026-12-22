"""Fase 10b2: dualidad por complemento 4-uniforme <-> 3-uniforme en n=7.

Para familias aleatorias 4-uniformes E de m aristas en 7 vertices se calculan
  tau(E), tau_3(E), tau(E^c), tau_3(E^c)
y se busca que ley/inegualdad relaciona tau_3(E) y tau_3(E^c) (en las 10
clases S7 de m=17 se vio tau_3(E)=6, tau_3(E^c)=7, suma 13 = 2n-1).
"""
from __future__ import annotations

import itertools
import json
import os
import random
from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
FOUR = [tuple(c) for c in itertools.combinations(range(N), 4)]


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


def complemento(E):
    return [tuple(sorted(set(range(N)) - set(e))) for e in E]


def main():
    random.seed(20261220)
    recs = []
    for m in [12, 14, 15, 16, 17, 18, 20, 22, 24]:
        for _ in range(25):
            E = sorted(random.sample(FOUR, m))
            C = complemento(E)
            recs.append({
                "m": m,
                "tau": tau_h(E), "tau_3": tau3(E),
                "tau_c": tau_h(C), "tau_3_c": tau3(C),
            })
    # distribuciones
    grp = defaultdict(Counter)
    for r in recs:
        grp[(r["m"], r["tau"], r["tau_3"])][(r["tau_3_c"], r["tau_c"])] += 1
    tabla = {f"m={k[0]},tau={k[1]},tau3={k[2]}":
             {f"tau3c={a},tauc={b}": v for (a, b), v in sorted(c.items())}
             for k, c in sorted(grp.items())}
    sumas = Counter(r["tau_3"] + r["tau_3_c"] for r in recs)
    # subconjunto con tau=3, m in 15..18 (territorio de las clases)
    sub = [r for r in recs if r["tau"] == 3 and 15 <= r["m"] <= 18]
    sumas_sub = Counter(r["tau_3"] + r["tau_3_c"] for r in sub)
    tau3c_sub = Counter(r["tau_3_c"] for r in sub)
    # casos tau=3,tau3=6,m=16/17/18
    casos = [r for r in recs if r["tau"] == 3 and r["tau_3"] == 6 and r["m"] in (16, 17, 18)]
    out = {
        "n": N, "muestras": len(recs),
        "recuento": recs,
        "suma_tau3_mas_tau3c": {str(k): v for k, v in sorted(sumas.items())},
        "sub_tau3_m15_18": {
            "n": len(sub),
            "suma_tau3_mas_tau3c": {str(k): v for k, v in sorted(sumas_sub.items())},
            "tau3c": {str(k): v for k, v in sorted(tau3c_sub.items())},
        },
        "casos_tau3_tau3_6_m16_17_18": {
            "n": len(casos),
            "tau3c": {str(k): v for k, v in sorted(Counter(r["tau_3_c"] for r in casos).items())},
            "suma": {str(k): v for k, v in sorted(Counter(r["tau_3"] + r["tau_3_c"] for r in casos).items())},
            "tauc": {str(k): v for k, v in sorted(Counter(r["tau_c"] for r in casos).items())},
        },
        "tabla_por_m_tau_tau3": tabla,
    }
    path = os.path.join(HERE, "corte_10b2_complemento_ley.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("muestras", len(recs), "suma tau3+tau3c:", dict(sumas))
    print("sub tau=3 m15-18:", out["sub_tau3_m15_18"])
    print("casos tau=3,tau3=6,m16-18:", out["casos_tau3_tau3_6_m16_17_18"])
    print("escrito", path)


if __name__ == "__main__":
    main()

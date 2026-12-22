"""Fase 8c: ley de saturacion del cubrimiento 3-fold.

Conjetura unificada (verificada exhaustivamente aqui):
  Sea W*(E) el conjunto de cubrimientos 3-fold optimos (suma tau_3(E)).
  Para cualquier S subset V, sea m(S) = max_{w in W*(E)} w(S).
  Entonces
      tau_3(E U {S}) = min(9, tau_3(E) + max(0, 3 - m(S))).
El tope 9 es la cota universal tau_3 <= 9 (transversal T de tamano
tau=3, pesos 3 en T, suma 9).

Se verifica sobre TODOS los subconjuntos S (no vacios) de V para:
  - E7  : tau_3=7, cubrimiento optimo unico (n=11, 2047 S)
  - E8  : tau_3=8, 5 cubrimientos optimos    (n=11, 2047 S)
  - D3 n14: tau_3=6, cubrimiento unico       (n=14, 16383 S)
  - D3 n15: tau_3=6, cubrimiento unico       (n=15, 32767 S)
"""
from __future__ import annotations

import itertools
import json
import os
from collections import Counter
from multiprocessing import Pool

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))


def tau3(N, E):
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    r = milp(
        np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 3),
        constraints=LinearConstraint(A, 3, np.inf),
        options={"time_limit": 30},
    )
    if not r.success:
        raise RuntimeError(r.message)
    return int(round(r.fun))


def _worker(args):
    N, E, mask = args
    S = tuple(v for v in range(N) if (mask >> v) & 1)
    return mask, tau3(N, list(E) + [S])


def check_ley(name, N, E, covers, base_tau3):
    covers = [list(c) for c in covers]
    masks = list(range(1, 1 << N))
    jobs = [(N, [tuple(e) for e in E], mask) for mask in masks]
    with Pool(4) as pool:
        res = pool.map(_worker, jobs, chunksize=64)
    dist = Counter()
    viol = []
    for mask, tt in res:
        S = [v for v in range(N) if (mask >> v) & 1]
        m = max(sum(c[v] for v in S) for c in covers)
        pred = min(9, base_tau3 + max(0, 3 - m))
        dist[(m, tt)] += 1
        if tt != pred:
            viol.append({"S": S, "m": m, "tau3": tt, "pred": pred})
    return {
        "nombre": name, "N": N, "m_aristas": len(E),
        "tau_3_base": base_tau3, "cubrimientos_optimos": covers,
        "subconjuntos_probados": len(masks),
        "violaciones": len(viol), "ejemplos_violacion": viol[:10],
        "distribucion_por_m": sorted(
            [{"m": k[0], "tau3": k[1], "cuenta": v} for k, v in dist.items()],
            key=lambda x: (x["m"], x["tau3"]),
        ),
    }


def main():
    base = json.load(open(os.path.join(HERE, "corte_3_limite_D.json")))
    e7 = base["extra_tau3_7_D2_n11_m15"]
    e8 = json.load(open(os.path.join(HERE, "corte_5b_tau3_8.json")))["resultado"]
    d3 = json.load(open(os.path.join(HERE, "corte_4_cota_exacta_D.json")))["extremales_D3"]

    w7 = [[2, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0]]
    w8 = e8["optimal_covers_sum8_examples"]
    w6_14 = [[1] * 6 + [0] * 8]
    w6_15 = [[1] * 6 + [0] * 9]

    out = {
        "conjetura": "tau_3(E U {S}) = min(9, tau_3(E) + max(0, 3 - m(S))), m(S)=max_{w in W*(E)} w(S)",
        "cota_universal": "tau_3 <= 9 cuando tau = 3 (transversal T de tamano 3, pesos 3 en T)",
        "testigos": [
            check_ley("E7_tau3_7_unico", 11, e7["E"], w7, 7),
            check_ley("E8_tau3_8_cinco", 11, e8["E"], w8, 8),
            check_ley("D3_n14_tau3_6_unico", 14, d3["18_aristas_n14"]["edges"], w6_14, 6),
            check_ley("D3_n15_tau3_6_unico", 15, d3["18_aristas_n15"]["edges"], w6_15, 6),
        ],
    }
    path = os.path.join(HERE, "corte_8c_ley_saturacion.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    for t in out["testigos"]:
        print(t["nombre"], "S probados", t["subconjuntos_probados"],
              "violaciones", t["violaciones"])
    print("escrito", path)


if __name__ == "__main__":
    main()

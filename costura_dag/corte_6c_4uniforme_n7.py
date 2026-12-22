"""Fase 6c: busqueda acotada de 4-uniforme en n=7 con <=16 aristas.

Minimizacion greedy aleatoria desde A(v) (29 aristas, v=(2,1^4,0,0)) con
muchas semillas en paralelo. Cada paso elimina una arista si la familia
resultante mantiene D>0 (chequeo exacto por marginales de corte_2a).
Se certifica exacto el mejor testigo y se compara con E17.
"""
from __future__ import annotations

import itertools
import json
import os
import random
from multiprocessing import Pool

from corte_2a_4uniforme_n7 import fast_eval, N
from corte_5d_4uniforme_n7 import tau_h, tau_fib, tau_box

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = range(0, 32)


def base_family():
    v = (2, 1, 1, 1, 1, 0, 0)
    return [tuple(sorted(e)) for e in itertools.combinations(range(N), 4) if sum(v[x] for x in e) >= 3]


def run_seed(seed):
    base = base_family()
    cur = list(base)
    rng = random.Random(seed)
    while True:
        order = list(range(len(cur)))
        rng.shuffle(order)
        changed = False
        for idx in order:
            if idx >= len(cur):
                continue
            cand = cur[:idx] + cur[idx + 1:]
            ev = fast_eval(cand)
            if ev and ev.get("D_pos") and ev.get("tt", 6) == 6:
                cur = cand
                changed = True
                break
        if not changed:
            break
    return seed, len(cur), cur


def main():
    with Pool(4) as pool:
        results = list(pool.map(run_seed, list(SEEDS)))
    results.sort(key=lambda x: (x[1], x[0]))
    best_seed, best_m, best_E = results[0]
    E = [tuple(sorted(e)) for e in best_E]
    th = tau_h(E)
    tt = tau_fib(E, th)
    tb = tau_box(E)
    counts = {}
    for seed, m, _ in results:
        counts[str(m)] = counts.get(str(m), 0) + 1
    out = {
        "semillas": list(SEEDS),
        "distribucion_tamanos": counts,
        "mejor_semilla": best_seed,
        "mejor_m": best_m,
        "mejor_E": [list(e) for e in E],
        "exacto": {"tau": th, "tau_3": tt, "tau_box": tb, "D": tb - tt},
        "E17_previo_m": 17,
        "mejora_sobre_E17": best_m < 17,
        "encontrado_le16": best_m <= 16,
        "nota": "busqueda acotada (32 semillas); no es prueba de minimo absoluto si no aparece <=16",
        "todos": [{"seed": s, "m": m, "E": [list(e) for e in E0]} for s, m, E0 in results if m <= 17],
    }
    path = os.path.join(HERE, "corte_6c_4uniforme_n7.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path)
    print("distribucion", counts, "mejor", best_m, "exacto", out["exacto"])
    print("mejor_E", E)


if __name__ == "__main__":
    main()

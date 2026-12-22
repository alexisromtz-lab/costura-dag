"""Fase 7a: transicion 17 -> 18 en K_6^3.

Un soporte de 18 triples es A3 = K_6^3 menos 2 triples.
Hay C(20,2)=190 pares, que bajo S_6 forman 3 orbitas segun la interseccion
del par omitido (0, 1 o 2 vertices en comun).  Para cada representante se
realiza con el pegado minimo de ceros (mismo build de corte_6b) y se mide
exacto (tau, tau_3, tau_box, D).
"""
from __future__ import annotations

import itertools
import json
import os
from collections import defaultdict

from corte_6b_17_d3 import (
    FULLMASK, TRIPLES, build, tau_box, tau_fib, tau_h, all_perms,
)

HERE = os.path.dirname(os.path.abspath(__file__))


def pair_intersection(a, b):
    return len(set(a).intersection(b))


def main():
    perms, img = all_perms()
    # Clasificar los 190 pares omitidos en orbitas S6 por |interseccion|.
    orbit_map = defaultdict(list)
    for i, j in itertools.combinations(range(20), 2):
        k = pair_intersection(TRIPLES[i], TRIPLES[j])
        orbit_map[k].append((i, j))

    # Verificacion de que |interseccion| es invariante y completa las orbitas:
    # cada par con la misma interseccion es S6-equivalente (orbitas exactas).
    orbit_sizes = {k: len(v) for k, v in sorted(orbit_map.items())}
    orbit_computed = {}
    for k, pairs in sorted(orbit_map.items()):
        i, j = pairs[0]
        rep = {TRIPLES[i], TRIPLES[j]}
        imgs = set()
        for row in img:
            imgs.add(frozenset({row[TRIPLES.index(TRIPLES[i])], row[TRIPLES.index(TRIPLES[j])]}))
        orbit_computed[k] = len(imgs)
    orbit_transitivo = {k: (orbit_computed[k] == orbit_sizes[k]) for k in orbit_sizes}

    recs = []
    for k, pairs in sorted(orbit_map.items()):
        i, j = pairs[0]
        missing = [list(TRIPLES[i]), list(TRIPLES[j])]
        missing_mask = (1 << i) | (1 << j)
        A3 = FULLMASK ^ missing_mask
        N, E, z = build(A3)
        th = tau_h(N, E)
        tt = tau_fib(N, E, th) if th in (2, 3) else None
        tb = tau_box(N, E) if th == 3 else None
        D = (tb - tt) if (tb is not None and tt is not None) else None
        rec = {
            "orbit_intersection": k,
            "orbit_size": len(pairs),
            "missing_pair": missing,
            "N": N, "zeros": z, "m": len(E),
            "tau": th, "tau_3": tt, "tau_box": tb, "D": D,
            "all_pairs_sample": [list(map(list, (TRIPLES[a], TRIPLES[b]))) for a, b in pairs[:4]],
        }
        recs.append(rec)
        print("inter", k, "orbit_size", len(pairs), "missing", missing,
              "N", N, "z", z, "m", len(E),
              "tau", th, "tau_3", tt, "tau_box", tb, "D", D, flush=True)

    out = {
        "total_18_subsets": 190,
        "clasificacion": "orbita S6 del par omitido = |interseccion| (0,1,2)",
        "orbitas_S6": orbit_sizes,
        "orbitas_S6_computadas": orbit_computed,
        "cada_clase_es_una_orbita": orbit_transitivo,
        "suma_orbita": sum(orbit_sizes.values()),
        "resumen": [
            {kk: r[kk] for kk in ("orbit_intersection", "orbit_size", "missing_pair",
                                  "N", "zeros", "m", "tau", "tau_3", "tau_box", "D")}
            for r in recs
        ],
        "D3_alcanzados": sum(1 for r in recs if r["D"] == 3),
        "D2_alcanzados": sum(1 for r in recs if r["D"] == 2),
        "orbitas": recs,
    }
    path = os.path.join(HERE, "corte_7a_18_k6.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path, "D3", out["D3_alcanzados"], "D2", out["D2_alcanzados"])


if __name__ == "__main__":
    main()

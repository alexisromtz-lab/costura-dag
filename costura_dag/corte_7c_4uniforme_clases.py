"""Fase 7c: clases de isomorfismo S_7 de los 11 testigos 4-uniformes de
tamano 17 en n=7, comparados con E17.

El grupo de isomorfismo de una familia 4-uniforme sobre 7 vertices es S_7
(solo permutaciones de vertices).  Se representa cada familia como mascara
de 35 bits sobre C(7,4) y se canonicaliza por minimo sobre las 5040
permutaciones.  Se agrupan los 11 testigos de corte_6c y se compara con
el testigo E17 de corte_5d.
"""
from __future__ import annotations

import itertools
import json
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
EDGES = list(itertools.combinations(range(N), 4))
EIDX = {e: i for i, e in enumerate(EDGES)}
NE = len(EDGES)
PERMS = list(itertools.permutations(range(N)))
MAPS = [[EIDX[tuple(sorted(p[x] for x in e))] for e in EDGES] for p in PERMS]


def mask_of(E):
    m = 0
    for e in E:
        m |= 1 << EIDX[tuple(sorted(e))]
    return m


def canonical_mask(m):
    best = None
    for row in MAPS:
        x = m
        cm = 0
        while x:
            b = x & -x
            i = b.bit_length() - 1
            x ^= b
            cm |= 1 << row[i]
        if best is None or cm < best:
            best = cm
    return best


def edges_of(m):
    return [list(EDGES[i]) for i in range(NE) if (m >> i) & 1]


def degree_seq(E):
    deg = [0] * N
    for e in E:
        for v in e:
            deg[v] += 1
    return sorted(deg)


def main():
    d6 = json.load(open(os.path.join(HERE, "corte_6c_4uniforme_n7.json")))
    todos = d6["todos"]
    E17 = json.load(open(os.path.join(HERE, "corte_5d_4uniforme_n7.json")))["edges"]

    classes = defaultdict(list)
    seed_masks = []
    for t in todos:
        cm = canonical_mask(mask_of(t["E"]))
        classes[cm].append(t["seed"])
        seed_masks.append((t["seed"], cm))

    e17_c = canonical_mask(mask_of(E17))
    e17_in_classes = e17_c in classes

    class_recs = []
    seed_to_clase = {}
    for idx, (cm, seeds) in enumerate(sorted(classes.items(), key=lambda kv: (-len(kv[1]), kv[1]))):
        E = edges_of(cm)
        class_recs.append({
            "clase": idx,
            "tamano": len(seeds),
            "semillas": sorted(seeds),
            "es_E17": cm == e17_c,
            "m": len(E),
            "secuencia_grados": degree_seq(E),
            "E_canonica": E,
        })
        for s in seeds:
            seed_to_clase[s] = idx
    out = {
        "n": N, "m": 17, "uniformidad": 4,
        "grupo_isomorfismo": "S_7 (5040 permutaciones)",
        "total_testigos": len(todos),
        "testigos_por_clase": [
            {"seed": s, "clase": seed_to_clase[s]} for s, _ in sorted(seed_masks)
        ],
        "clases_distintas": len(classes),
        "tamanos_clases": sorted([len(v) for v in classes.values()], reverse=True),
        "E17_en_clases": e17_in_classes,
        "E17_secuencia_grados": degree_seq(E17),
        "E17_canonica": edges_of(e17_c),
        "clases": class_recs,
        "nota": (
            "Los 11 testigos NO colapsan en una orbita: se reparten en 10 clases "
            "S_7 (una aparece 2 veces, semillas 29 y 30; las otras 9 una vez). "
            "E17 coincide con una de ellas (semilla 10), luego E17 no aporta una "
            "clase nueva. Contrasta con la orbita unica de 90 familias en 8 aristas."
        ),
    }
    path = os.path.join(HERE, "corte_7c_4uniforme_clases.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path)
    print("clases", len(classes), "tamanos", out["tamanos_clases"], "E17 en clases", e17_in_classes)
    for c in class_recs:
        print("  clase", c["clase"], "size", c["tamano"], "semillas", c["semillas"],
              "E17" if c["es_E17"] else "", "deg", c["secuencia_grados"])


if __name__ == "__main__":
    main()

"""Fase 8b: grupo de automorfismos del testigo tau_3=7 y sus orbitas sobre
las 37 aristas asesinas.

Pregunta: ?la particion 26 (tau_3=8) vs 11 (tau_3=9) se explica por simetria?
Se calcula Aut(E) exacto por fuerza bruta restringida al perfil de incidencia
por tamano de arista (mismo perfil -> candidatos), y se descompone en orbitas
la familia de 37 aristas asesinas, comprobando si cada orbita es homogenea
en tau_3.
"""
from __future__ import annotations

import itertools
import json
import os
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))


def edge_profile(N, E):
    prof = {}
    for v in range(N):
        prof[v] = tuple(sorted(Counter(len(e) for e in E if v in e).items()))
    return prof


def automorphisms(N, E):
    Eset = {frozenset(e) for e in E}
    prof = edge_profile(N, E)
    groups = defaultdict(list)
    for v in range(N):
        groups[prof[v]].append(v)
    class_list = list(groups.values())
    autos = []
    for perm_choices in itertools.product(*[list(itertools.permutations(c)) for c in class_list]):
        p = {}
        for src, dst in zip(class_list, perm_choices):
            for a, b in zip(src, dst):
                p[a] = b
        im = {frozenset(p[x] for x in e) for e in E}
        if im == Eset:
            autos.append(tuple(p[v] for v in range(N)))
    return autos


def orbits_on_sets(autos, sets):
    sets = [frozenset(s) for s in sets]
    idx = {s: i for i, s in enumerate(sets)}
    seen = set()
    orbits = []
    for i, s in enumerate(sets):
        if i in seen:
            continue
        orb = set()
        for p in autos:
            img = frozenset(p[x] for x in s)
            if img in idx:
                orb.add(idx[img])
        seen |= orb
        orbits.append(sorted(orb))
    return orbits


def main():
    base = json.load(open(os.path.join(HERE, "corte_3_limite_D.json")))["extra_tau3_7_D2_n11_m15"]
    E = [tuple(e) for e in base["E"]]
    N = base["n"]
    killers_rec = json.load(open(os.path.join(HERE, "corte_6a_37_asesinas.json")))["resultados"]
    killers = [tuple(r["S"]) for r in killers_rec]
    tau3 = {tuple(r["S"]): r["tau_3"] for r in killers_rec}

    autos = automorphisms(N, E)
    orbits = orbits_on_sets(autos, killers)

    orb_recs = []
    for k, orb in enumerate(sorted(orbits, key=lambda o: (len(o), o))):
        sets = [tuple(sorted(killers[i])) for i in orb]
        t3s = sorted({tau3[tuple(sorted(killers[i]))] for i in orb})
        # parte soporte (interseccion con {0..5}) comun y peso del 7-cover
        w = {0: 2, 1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 6: 0, 7: 0, 8: 0, 9: 0, 10: 0}
        ws = sorted({sum(w[v] for v in s) for s in sets})
        sizes = sorted({len(s) for s in sets})
        orb_recs.append({
            "orbita": k,
            "tamano": len(orb),
            "tau_3_valores": t3s,
            "homogenea_en_tau3": len(t3s) == 1,
            "w_S_valores": ws,
            "tamanos_arista": sizes,
            "ejemplo": list(sets[0]),
            "todas": [list(s) for s in sets],
        })

    n8 = sum(o["tamano"] for o in orb_recs if o["tau_3_valores"] == [8])
    n9 = sum(o["tamano"] for o in orb_recs if o["tau_3_valores"] == [9])
    out = {
        "base_n": N, "base_m": len(E),
        "grupo_aut_deteccion": "fuerza bruta por perfil de incidencia por tamano",
        "aut_order": len(autos),
        "aut_ejemplo": list(autos[0]) if autos else None,
        "numero_orbitas_asesinas": len(orb_recs),
        "tamanos_orbitas": sorted([o["tamano"] for o in orb_recs], reverse=True),
        "todas_homogeneas_en_tau3": all(o["homogenea_en_tau3"] for o in orb_recs),
        "orbita_26_es_union_de": [o["orbita"] for o in orb_recs if o["tau_3_valores"] == [8]],
        "orbita_11_es_union_de": [o["orbita"] for o in orb_recs if o["tau_3_valores"] == [9]],
        "conteo_tau3": {"8": n8, "9": n9},
        "orbitas": orb_recs,
        "autos": [list(a) for a in autos],
    }
    path = os.path.join(HERE, "corte_8b_aut_asesinas.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("Aut orden:", len(autos), "| orbitas:", len(orb_recs),
          "| tamanos:", sorted([o["tamano"] for o in orb_recs], reverse=True),
          "| homogeneas:", out["todas_homogeneas_en_tau3"])
    for o in orb_recs:
        print("  orb", o["orbita"], "tam", o["tamano"], "tau3", o["tau_3_valores"],
              "w", o["w_S_valores"], "|S|", o["tamanos_arista"], "ej", o["ejemplo"])
    print("escrito", path)


if __name__ == "__main__":
    main()

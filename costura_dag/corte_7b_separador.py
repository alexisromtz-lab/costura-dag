"""Fase 7b: separador exacto 26 vs 11 de las 37 aristas asesinas.

Base: testigo tau_3=7 (15 aristas, n=11, tau=3, tau_box=9, D=2) con unico
7-cover w=(2,1,1,1,1,1,0,0,0,0,0) y 5 transversales de tamano 3
T_j={0,j,6+j} (j=1..5).  Las 37 aristas S asesinas (w(S)<=2, intersecan
todas las aristas y T_1) se parten en:
  - 26 con tau_3=8, D=1,
  - 11 con tau_3=9, D=0.
Se compara la estructura de incidencia de ambos grupos respecto de w y T_j
y se extrae un separador exacto.
"""
from __future__ import annotations

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    b5 = json.load(open(os.path.join(HERE, "corte_5b_tau3_8.json")))
    base = b5["base_tau3_7"]
    E = [tuple(e) for e in base["E"]]
    w = b5["covers7"][0]
    T3 = [tuple(t) for t in b5["transversales3_base"]]
    supp = [i for i, x in enumerate(w) if x > 0]
    zeros = [i for i, x in enumerate(w) if x == 0]

    res6 = json.load(open(os.path.join(HERE, "corte_6a_37_asesinas.json")))["resultados"]
    rows = []
    for r in res6:
        S = tuple(r["S"])
        s = set(S)
        sup_part = tuple(v for v in S if v in supp)
        c_support = sum(1 for T in T3 if s.intersection(T) and s.intersection(T).intersection(supp))
        rows.append({
            "S": list(S),
            "m": len(S),
            "tau": r["tau"], "tau_3": r["tau_3"], "tau_box": r["tau_box"], "D": r["D"],
            "w_S": sum(w[v] for v in S),
            "support_part": list(sup_part),
            "support_weight": sum(w[v] for v in sup_part),
            "zeros_hit": len(s.intersection(zeros)),
            "hits_all_15_base_edges": all(s.intersection(e) for e in E),
            "hits_all_5_transversals": all(s.intersection(T) for T in T3),
            "transversals_hit_via_support_count": c_support,
            "transversal_support_profile": [
                sorted(s.intersection(T).intersection(supp)) for T in T3
            ],
        })

    g26 = [r for r in rows if r["tau_3"] == 8]
    g11 = [r for r in rows if r["tau_3"] == 9]

    def profile(group):
        return {
            "count": len(group),
            "w_S": sorted(set(r["w_S"] for r in group)),
            "support_weight": sorted(set(r["support_weight"] for r in group)),
            "m": sorted(set(r["m"] for r in group)),
            "support_part_sizes": sorted(set(len(r["support_part"]) for r in group)),
            "transversals_hit_via_support_count": sorted(
                set(r["transversals_hit_via_support_count"] for r in group)),
            "hits_all_15_base_edges": sorted(set(r["hits_all_15_base_edges"] for r in group)),
            "hits_all_5_transversals": sorted(set(r["hits_all_5_transversals"] for r in group)),
        }

    pred_w = all((r["tau_3"] == 8) == (r["w_S"] == 2) for r in rows)
    pred_c = all(
        (r["tau_3"] == 8) == (r["transversals_hit_via_support_count"] >= 2) for r in rows
    )
    pred_struct = all(
        (r["tau_3"] == 8) == (
            (0 in r["support_part"]) or
            (len(r["support_part"]) >= 2 and 0 not in r["support_part"])
        )
        for r in rows
    )

    out = {
        "base": {"n": base["n"], "m": len(E), "tau": base["tau"], "E": [list(e) for e in E]},
        "covers7_unico": w,
        "support_vertices": supp,
        "zero_vertices": zeros,
        "transversales3": [list(T) for T in T3],
        "total": len(rows),
        "separador": {
            "enunciado": (
                "tau_3(S)=8 (D=1) <=> w(S)=2 (el soporte de S en el 7-cover tiene "
                "peso 2: contiene el 0 de peso 2 o >=2 vertices de {1..5}); "
                "tau_3(S)=9 (D=0) <=> w(S)<=1 (soporte de peso <=1: a lo sumo un "
                "vertice de {1..5}, o ningun vertice soporte)."
            ),
            "predicado_w_S_igual_2": pred_w,
            "predicado_c_support_mayor_igual_2": pred_c,
            "predicado_estructura_soporte": pred_struct,
            "c_support_definicion": (
                "c(S)=#{j in 1..5 : S intersecta T_j en un vertice de soporte}; "
                "equivale a 5 si 0 en S, a |S∩{1..5}| si 0 no en S."
            ),
            "no_separan": {
                "hits_all_15_base_edges": "las 37 intersecan todas las aristas base",
                "hits_all_5_transversals": "las 37 intersectan los 5 transversales T_j",
                "m": "ambos grupos tienen |S| en {5,6}",
            },
        },
        "grupos": {
            "tau3_8_D1": {"count": len(g26), "resumen": profile(g26)},
            "tau3_9_D0": {"count": len(g11), "resumen": profile(g11)},
        },
        "excepcion_w0": {
            "S": [6, 7, 8, 9, 10],
            "w_S": 0,
            "tau_3": 9,
            "cover_optimo": [3, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3],
            "explicacion": (
                "el unico S de peso 0 (arista toda de ceros) sube tau_3 solo en +2 "
                "(7->9), no +3, porque existe un cover de suma 9 redistribuido en "
                "{0,5,10} (pesos 3,3,3) que cubre E_base y ademas S."
            ),
        },
        "tabla_37": sorted(rows, key=lambda r: (r["tau_3"], r["S"])),
    }
    path = os.path.join(HERE, "corte_7b_separador.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path)
    print("26:", profile(g26))
    print("11:", profile(g11))
    print("predicados exactos: wS==2:", pred_w, "c_support>=2:", pred_c, "estructura:", pred_struct)


if __name__ == "__main__":
    main()

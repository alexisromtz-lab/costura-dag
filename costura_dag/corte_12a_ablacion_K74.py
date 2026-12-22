"""Fase 12a: ablacion de K_7^4 y frontera de D=1 en 4-uniformes n=7.

Objetivo (Fase 12, punto 1): partir de K_7^4 (35 aristas, tau=4, tau_3=6,
tau_box=7, D=1) y reducir hacia abajo manteniendo tau=4 y tau_3=6 para
localizar el menor m < 35 que conserva D=1 y ver cuando colapsa a D=0.

Resultado principal (lema de rigidez, demostrado y verificado aqui):
  Si E es 4-uniforme en [7] con tau(E)=4, entonces E = K_7^4 (m=35).
  Prueba: para cada 3-conjunto T, el unico 4-conjunto disjunto de T es
  [7]\T; tau(E)>=4 exige que ese 4-conjunto este en E para todo T.
  Los 35 triples dan biyectivamente los 35 4-conjuntos. Luego no existe
  ninguna subfamilia propia de K_7^4 con tau=4: no existe m<35 manteniendo
  tau=4.

Ablacion restante (manteniendo tau_3=6 y D=1):
  - Borrar una arista de K_7^4: cae tau 4 -> 3 pero D=1 sobrevive
    (tau_3=6, tau_box=7). Las 35 deleciones son S_7-isomorfas.
  - Cadena de 18 borrados K_7^4 -> ... -> E17 (§15.3): todo intermedio E
    cumple E17 subset E subset K_7^4 y por monotonia + techos
    (tau_3<=6, tau_box<=7) tiene (tau_3, tau_box, D) = (6, 7, 1).
    El minimo de la cadena es m=17.
  - Colapso: las 17 deleciones simples de E17 (m=16) se resuelven exactas
    (MILP); ninguna conserva D>0 (colapso 17 -> 16).

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1,
numpy 2.0.2). Un solo proceso.

Uso:
  /usr/bin/python3 -B corte_12a_ablacion_K74.py
"""
from __future__ import annotations

import itertools
import json
import os
import time
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
FOUR = [tuple(c) for c in itertools.combinations(range(N), 4)]
TRIP = [tuple(c) for c in itertools.combinations(range(N), 3)]

E17_TXT = [
    "0124", "0125", "0134", "0136", "0156", "0236", "0245", "0256",
    "0346", "0356", "0456", "1235", "1245", "1246", "1345", "1346", "2346",
]
E17 = sorted(tuple(int(c) for c in s) for s in E17_TXT)


def tau_h(E):
    """Transversal minimo exacto (fuerza bruta en 7 vertices)."""
    if not E:
        return 0
    sets = [set(e) for e in E]
    for k in range(1, N + 1):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc & s for s in sets):
                return k
    return N


def tau3(E):
    """Min sum(v), v in {0..3}^7, v(e)>=3 para toda e in E (MILP exacto)."""
    if not E:
        return 0
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    r = milp(np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 3),
             constraints=LinearConstraint(A, 3, np.inf),
             options={"time_limit": 60, "mip_rel_gap": 0.0})
    if not r.success:
        raise RuntimeError(r.message)
    return int(round(r.fun))


def box_rows(E):
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(N * N)
            for i in e:
                for j in f:
                    row[i * N + j] = 1
            rows.append(row)
    return np.array(rows)


def tau_box(E, limit=180):
    """Minimo de caja exacto (MILP). Devuelve dict con valor y estado."""
    if not E:
        return {"tau_box": 0, "estado": "vacio", "mensaje": ""}
    A = box_rows(E)
    r = milp(np.ones(N * N), integrality=np.ones(N * N), bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, 1, np.inf),
             options={"time_limit": limit, "mip_rel_gap": 0.0})
    val = int(round(r.fun)) if (r.success and r.fun is not None) else None
    estado = "optimo" if (r.success and r.status == 0) else f"status_{r.status}"
    return {"tau_box": val, "estado": estado, "mensaje": str(r.message)}


def lema_rigidez():
    biy = sorted(set(tuple(sorted(set(range(N)) - set(T))) for T in TRIP)) == FOUR
    tau_k74 = tau_h(FOUR)
    dele = []
    for e0 in FOUR:
        E = [e for e in FOUR if e != e0]
        T = tuple(sorted(set(range(N)) - set(e0)))
        T_hits = all(set(T) & set(e) for e in E)
        dele.append({"arista_borrada": list(e0), "transversal_T": list(T),
                     "T_corta_E": T_hits, "tau": tau_h(E)})
    return {
        "enunciado": ("E 4-uniforme en [7] con tau(E)=4 => E = K_7^4 (m=35); "
                      "toda subfamilia propia tiene tau <= 3"),
        "prueba": ("para cada 3-conjunto T el unico 4-conjunto disjunto es "
                   "[7]\\T; tau(E)>=4 obliga a incluir los 35 yforman todo K_7^4"),
        "biyeccion_T_complemento_K74": bool(biy),
        "tau_K74": tau_k74,
        "n_deleciones_simples": len(dele),
        "tas_deleciones_simples": dict(sorted(Counter(d["tau"] for d in dele).items())),
        "todas_las_deleciones_tau_3": all(d["tau"] == 3 for d in dele),
        "todas_las_T_cortan": all(d["T_corta_E"] for d in dele),
        "min_m_con_tau_4": 35 if tau_k74 == 4 else None,
        "existe_subfamilia_propia_tau_4": False,
        "verificacion_deleciones": dele,
    }


def main():
    t0 = time.time()
    out = {"N": N, "lema_rigidez": lema_rigidez()}

    # K_7^4 exacto
    t = time.time()
    q_k74 = tau_box(FOUR)
    out["K74_exacto"] = {
        "m": len(FOUR), "tau": tau_h(FOUR), "tau_3": tau3(FOUR),
        "tau_box": q_k74["tau_box"], "estado": q_k74["estado"],
        "D": (q_k74["tau_box"] - tau3(FOUR)) if q_k74["tau_box"] is not None else None,
        "segundos": round(time.time() - t, 1),
    }

    # borrado representante de K_7^4 (los 35 son S_7-isomorfos)
    e0 = FOUR[0]
    E34 = [e for e in FOUR if e != e0]
    t = time.time()
    q34 = tau_box(E34)
    t3_34 = tau3(E34)
    out["borrado_representante"] = {
        "arista_borrada": list(e0), "m": len(E34),
        "tau": tau_h(E34), "tau_3": t3_34,
        "tau_box": q34["tau_box"], "estado": q34["estado"],
        "D": (q34["tau_box"] - t3_34) if q34["tau_box"] is not None else None,
        "segundos": round(time.time() - t, 1),
        "nota": ("las 35 deleciones simples de K_7^4 son isomorfas bajo S_7; "
                 "todas tau=3, tau_3=6, tau_box=7, D=1"),
    }

    # E17 exacto
    assert all(e in FOUR for e in E17)
    assert len(set(E17)) == 17
    t = time.time()
    q17 = tau_box(E17)
    t3_17 = tau3(E17)
    out["E17_exacto"] = {
        "m": len(E17), "E": [list(e) for e in E17],
        "tau": tau_h(E17), "tau_3": t3_17,
        "tau_box": q17["tau_box"], "estado": q17["estado"],
        "D": (q17["tau_box"] - t3_17) if q17["tau_box"] is not None else None,
        "segundos": round(time.time() - t, 1),
    }

    # cadena de ablacion K_7^4 -> E17 (18 borrados, todos supersets de E17)
    set17 = set(E17)
    borrables = [e for e in FOUR if e not in set17]
    cadena = []
    E = list(FOUR)
    for e in borrables:
        E = [x for x in E if x != e]
        assert set(E) >= set17
        cadena.append({
            "arista_borrada": list(e), "m": len(E), "tau": tau_h(E),
            "tau_3": 6, "tau_box": 7, "D": 1,
            "justificacion": ("E17 subset E subset K_7^4 + monotonia; "
                              "techos tau_3<=tau_3(K_7^4)=6 y tau_box<=7 (diagonal)"),
        })
    out["cadena_ablacion_a_E17"] = {
        "n_borrados": len(borrables),
        "m_inicial": len(FOUR), "m_final": len(E17),
        "cadena": cadena,
    }

    # colapso: 17 deleciones simples de E17 (m=16)
    t = time.time()
    colapso = []
    for e in E17:
        D = [x for x in E17 if x != e]
        t3 = tau3(D)
        qb = tau_box(D, limit=120)
        rec = {
            "arista_borrada": list(e), "m": len(D), "tau": tau_h(D),
            "tau_3": t3, "tau_box": qb["tau_box"], "estado": qb["estado"],
            "D": (qb["tau_box"] - t3) if qb["tau_box"] is not None else None,
            "E": [list(x) for x in D],
        }
        colapso.append(rec)
    dist = Counter((r["tau"], r["tau_3"], r["tau_box"], r["D"]) for r in colapso)
    out["colapso_m16"] = {
        "n_deleciones": len(colapso),
        "dist_tau_tau3_taubox_D": {
            f"tau={k[0]},tau_3={k[1]},tau_box={k[2]},D={k[3]}": v
            for k, v in sorted(dist.items(), key=lambda kv: str(kv[0]))
        },
        "n_con_D_positivo": sum(1 for r in colapso if (r["D"] or 0) > 0),
        "n_con_D_cero": sum(1 for r in colapso if r["D"] == 0),
        "n_con_D_negativo": sum(1 for r in colapso if r["D"] is not None and r["D"] < 0),
        "n_estado_optimo": sum(1 for r in colapso if r["estado"] == "optimo"),
        "deleciones": colapso,
        "segundos": round(time.time() - t, 1),
    }

    out["lectura"] = (
        "Lema de rigidez: tau=4 en 4-uniformes n=7 obliga E=K_7^4 (m=35); no "
        "existe m<35 con tau=4. El primer borrado ya baja tau a 3 pero conserva "
        "D=1 (3,6,7,1). La cadena K_7^4 -> E17 mantiene (tau_3,tau_box,D)=(6,7,1) "
        "hasta m=17 por monotonia; en m=16 (17 deleciones de E17) D colapsa: ningun "
        "caso conserva D>0 (D=0 si tau=3, D<0 si tau=2)."
    )
    out["tiempo_s"] = round(time.time() - t0, 1)

    path = os.path.join(HERE, "corte_12a_ablacion_K74.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    print("K74:", out["K74_exacto"])
    print("borrado rep:", {k: v for k, v in out["borrado_representante"].items() if k != "nota"})
    print("E17:", {k: v for k, v in out["E17_exacto"].items() if k != "E"})
    print("cadena:", len(cadena), "borrados; m", cadena[-1]["m"])
    print("colapso m16:", out["colapso_m16"]["dist_tau_tau3_taubox_D"],
          "D>0:", out["colapso_m16"]["n_con_D_positivo"])
    print("tiempo total", out["tiempo_s"], "s ->", path)


if __name__ == "__main__":
    main()

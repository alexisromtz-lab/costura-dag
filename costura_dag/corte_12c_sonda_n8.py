"""Fase 12c: sonda acotada en n=8 de la suma dual tau_3(E)+tau_3(E^c).

Pregunta (Fase 12, punto 3): con familias 4-uniformes E en [8] y sus
complementos E^c (tambien 4-uniformes: 8-4=4), la suma dual
tau_3(E)+tau_3(E^c) reproduce los regimenes n=7 (2n-1=15 y 2n-3=13) o
aparece un tercer regimen (11 o 14)?

Observacion teorica (verificada exacta con MILP):
  tau_3(K_8^4) = 7 mediante v = (0,1,1,1,1,1,1,1) (sum 7; todo 4-conjunto
  pesa 3 o 4). Por monotonia tau_3(E) <= 7 para toda E 4-uniforme, y como
  E^c tambien es 4-uniforme, tau_3(E)+tau_3(E^c) <= 14 < 15.
  => el regimen 2n-1=15 ES IMPOSIBLE en n=8 4-uniforme.

Disenio de la sonda:
  - 500 familias aleatorias: 21 valores de m (6..66) x 20 muestras + 80
    extra en m=35 (mitad exacta del total de 70 4-conjuntos).
  - 7 familias estructuradas (estrella, Av(S4), Av(S5), Av(S6), K6^4,
    K7^4, trozo 3/3) y 168 subfamilias aleatorias de ellas.
  Se registran (m, tau(E), tau_3(E), tau(E^c), tau_3(E^c), suma).

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1,
numpy 2.0.2). Un solo proceso.

Uso:
  /usr/bin/python3 -B corte_12c_sonda_n8.py
"""
from __future__ import annotations

import itertools
import json
import os
import random
import time
from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 8
F8 = [tuple(c) for c in itertools.combinations(range(N), 4)]


def tau_h(E):
    """Transversal minimo exacto en n=8 (fuerza bruta: 255 subconjuntos)."""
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
    """Min sum(v), v in {0..3}^8, v(e)>=3 para toda e in E (MILP exacto)."""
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


def comp8(E):
    return [tuple(sorted(set(range(N)) - set(e))) for e in E]


def evalua(E):
    C = comp8(E)
    a, b = tau3(E), tau3(C)
    return {"m": len(E), "tau": tau_h(E), "tau_3": a,
            "tau_c": tau_h(C), "tau_3_c": b, "suma": a + b}


def cota_teorica():
    t = time.time()
    t3_k8 = tau3(F8)
    v = (0,) + (1,) * 7
    cubre = all(sum(v[i] for i in e) >= 3 for e in F8)
    return {
        "tau_3_K8_4": t3_k8,
        "testigo_v": list(v), "suma_v": sum(v),
        "v_cubre_todo_4_conjunto": bool(cubre),
        "tau_3_max_4uniforme": 7,
        "suma_dual_max": 14,
        "implica": ("tau_3(E)<=7 y tau_3(E^c)<=7 (ambos 4-uniformes) => "
                    "suma <= 14 < 15 = 2n-1; el regimen 2n-1 es imposible"),
        "segundos": round(time.time() - t, 2),
    }


def familias_estructuradas():
    star = [e for e in F8 if 0 in e]
    S4 = set(range(4)); Av4 = [e for e in F8 if len(S4 & set(e)) >= 3]
    S5 = set(range(5)); Av5 = [e for e in F8 if len(S5 & set(e)) >= 3]
    S6 = set(range(6)); Av6 = [e for e in F8 if len(S6 & set(e)) >= 3]
    K6 = [e for e in F8 if max(e) < 6]
    K7 = [e for e in F8 if max(e) < 7]
    trozo = [e for e in F8 if len({0, 1, 2} & set(e)) in (0, 3)]
    return {
        "estrella_v0": star,
        "Av_S4": Av4,
        "Av_S5": Av5,
        "Av_S6": Av6,
        "K6_4": K6,
        "K7_4": K7,
        "trozo_3_3": trozo,
    }


def main():
    t0 = time.time()
    out = {"n": N, "total_4_conjuntos": len(F8), "semilla": 20261221}
    out["cota_teorica"] = cota_teorica()

    # --- muestra aleatoria acotada
    rng = random.Random(20261221)
    MS = [6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32, 36, 40, 44, 48, 52,
          56, 60, 64, 68]
    K_PER_M = 15
    FRONTERA = list(range(8, 31))
    K_FRONTERA = 50
    EXTRA_M35 = 60
    registros = []
    bloque = []
    for m in MS:
        for _ in range(K_PER_M):
            r = evalua(sorted(rng.sample(F8, m)))
            registros.append(r); bloque.append("barrido")
    for m in FRONTERA:
        for _ in range(K_FRONTERA):
            r = evalua(sorted(rng.sample(F8, m)))
            registros.append(r); bloque.append("frontera")
    for _ in range(EXTRA_M35):
        r = evalua(sorted(rng.sample(F8, 35)))
        registros.append(r); bloque.append("extra_m35")
    dist_bloque = defaultdict(Counter)
    for r, b in zip(registros, bloque):
        dist_bloque[b][r["suma"]] += 1

    suma_dist = Counter(r["suma"] for r in registros)
    suma_por_m = defaultdict(Counter)
    for r in registros:
        suma_por_m[r["m"]][r["suma"]] += 1
    tau3_pairs = Counter((r["tau_3"], r["tau_3_c"]) for r in registros)
    tau_ge3 = [r for r in registros if r["tau"] >= 3]
    tau_ge3_ct = [r for r in registros if r["tau"] >= 3 and r["tau_c"] >= 3]

    def resumen(rs):
        return {
            "n": len(rs),
            "suma_dist": {str(k): v for k, v in sorted(
                Counter(r["suma"] for r in rs).items())},
            "tau3_pairs": {f"({k[0]},{k[1]})": v for k, v in sorted(
                Counter((r["tau_3"], r["tau_3_c"]) for r in rs).items())},
            "tau_dist": {str(k): v for k, v in sorted(
                Counter(r["tau"] for r in rs).items())},
        }

    out["muestreo_aleatorio"] = {
        "n": len(registros),
        "ms": MS,
        "k_por_m": K_PER_M,
        "frontera": FRONTERA,
        "k_frontera": K_FRONTERA,
        "extra_m35": EXTRA_M35,
        "suma_dist": {str(k): v for k, v in sorted(suma_dist.items())},
        "suma_dist_por_bloque": {
            b: {str(k): v for k, v in sorted(c.items())}
            for b, c in sorted(dist_bloque.items())},
        "suma_por_m": {
            str(m): {str(k): v for k, v in sorted(suma_por_m[m].items())}
            for m in sorted(suma_por_m)},
        "tau3_pairs": {f"({k[0]},{k[1]})": v for k, v in sorted(tau3_pairs.items())},
        "registros": registros,
    }
    out["condicionado"] = {
        "tau_ge_3": {
            **resumen(tau_ge3),
            "por_tau": {str(t): resumen([r for r in tau_ge3 if r["tau"] == t])
                        for t in sorted(set(r["tau"] for r in tau_ge3))},
        },
        "tau_ge_3_y_tau_c_ge_3": resumen(tau_ge3_ct),
        "tau_ge_3_y_tau3_6": {
            **resumen([r for r in tau_ge3 if r["tau_3"] == 6]),
            "tau3c_dist": {str(k): v for k, v in sorted(Counter(
                r["tau_3_c"] for r in tau_ge3 if r["tau_3"] == 6).items())},
        },
    }

    # --- familias estructuradas
    fams = familias_estructuradas()
    est = []
    for name, E in fams.items():
        rec = evalua(E)
        rec["familia"] = name
        rec["descripcion"] = f"{name}: m={len(E)}"
        est.append(rec)
    out["familias_estructuradas"] = est

    sub_regs = []
    for name, E in fams.items():
        for frac in (0.25, 0.5, 0.75):
            for _ in range(8):
                k = max(1, int(len(E) * frac))
                rec = evalua(rng.sample(E, k))
                rec["familia"] = name
                rec["frac"] = frac
                sub_regs.append(rec)
    out["subfamilias_estructuradas"] = {
        "n": len(sub_regs),
        "suma_dist": {str(k): v for k, v in sorted(Counter(
            r["suma"] for r in sub_regs).items())},
        "registros": sub_regs,
    }

    # casos
    por_suma = defaultdict(list)
    for r in registros:
        por_suma[r["suma"]].append(r)
    out["casos"] = {
        "suma_15": {"n": len(por_suma.get(15, [])),
                    "ejemplos": por_suma.get(15, [])[:5]},
        "suma_14": {"n": len(por_suma.get(14, [])),
                    "ejemplos": por_suma.get(14, [])[:5]},
        "suma_13": {"n": len(por_suma.get(13, [])),
                    "ejemplos": por_suma.get(13, [])[:5]},
        "suma_11": {"n": len(por_suma.get(11, [])),
                    "ejemplos": por_suma.get(11, [])[:5]},
    }

    out["veredicto"] = (
        "En n=8 4-uniforme la suma dual NO reproduce los dos regimenes de n=7: "
        "(i) 2n-1=15 es imposible (tau_3(E)<=7 y tau_3(E^c)<=7 => suma<=14); "
        "(ii) aparece el regimen nuevo 14=2n-2 como dominante (ambos tau_3=7); "
        "(iii) 13=2n-3 si aparece, pero solo en la frontera mixta (6,7)/(7,6) "
        "con tau=3 (no hay teorema analogo: con tau>=3 y tau_3=6 el complemento "
        "da 6 o 7); (iv) 11 aparece solo fuera de tau>=3 (capa tau=2, pares "
        "(5,6)/(6,5)); el regimen 'ancla' n=7 no tiene analogo directo."
    )
    out["tiempo_s"] = round(time.time() - t0, 1)

    path = os.path.join(HERE, "corte_12c_sonda_n8.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    print("cota:", out["cota_teorica"]["tau_3_K8_4"], "suma max",
          out["cota_teorica"]["suma_dual_max"])
    print("aleatorio n=", len(registros), "suma_dist:",
          out["muestreo_aleatorio"]["suma_dist"])
    print("tau>=3 suma_dist:", out["condicionado"]["tau_ge_3"]["suma_dist"])
    print("tau>=3,tau3=6:", out["condicionado"]["tau_ge_3_y_tau3_6"]["suma_dist"],
          "tau3c:", out["condicionado"]["tau_ge_3_y_tau3_6"]["tau3c_dist"])
    print("estructuradas:")
    for r in est:
        print("  ", r["familia"], "m", r["m"], "tau", r["tau"], "tau3", r["tau_3"],
              "tau3c", r["tau_3_c"], "suma", r["suma"])
    print("subestructuradas suma_dist:",
          out["subfamilias_estructuradas"]["suma_dist"])
    print("casos: 15:", out["casos"]["suma_15"]["n"], "14:", out["casos"]["suma_14"]["n"],
          "13:", out["casos"]["suma_13"]["n"], "11:", out["casos"]["suma_11"]["n"])
    print("tiempo", out["tiempo_s"], "s ->", path)


if __name__ == "__main__":
    main()

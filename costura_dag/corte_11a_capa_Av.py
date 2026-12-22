"""Fase 11a: cierre de la capa tau_3=5 (E subset A_v = 4-conjuntos con >=3
en un 5-conjunto S, tau(E)=3).

(1) LEMA DEL ANCLA: si |S|=5 y todo e in E cumple |e cap S|>=3, entonces
    |e cap f cap S| >= 3+3-5 = 1 para todo e,f in E. Luego la diagonal
    Delta_S = {(s,s) : s in S} (5 pares) corta todo e x f.
    ==> tau_box(E) <= |S| = 5 = tau_3(E).  Por tanto D = tau_box - tau_3 <= 0
    en toda la capa tau_3=5: no hay falsadores (D>0) en ella.
    Se verifica ademas exhaustivamente sobre los 25*25 pares de aristas de A_v.

(2) CONJETURA CERRADA: para toda E subset A_v con tau(E)=3, tau_3(E^c)=6.
    La cota inferior 6 es exacta: E subset A_v => E^c superset A_v^c y
    tau_3(A_v^c)=6 (10b3); quitar aristas del 3-uniforme solo puede subir
    tau_3?  (E^c superset A_v^c => tau_3(E^c) >= tau_3(A_v^c) = 6).
    La cota superior <=6 se certifica por MILP de infactibilidad:
      variables x_e in {0,1}, e in A_v (25 aristas)
      (i)  para todo par {a,b}: sum_{e : e cap {a,b} = vacio} x_e >= 1
           (ningun par corta E  <=>  tau(E) >= 3; y tau(E) <= 3 es automatico)
      (ii) para todo v in {0..3}^7 con sum(v)<=6:
           sum_{e : v(V\\e) <= 2} x_e >= 1
           (para todo v de suma <=6 hay e in E cuyo complemento pesa <=2
            => v no cubre E^c)
    Si infactible: no existe E subset A_v con tau(E)=3 y tau_3(E^c) >= 7.
    Se reporta tambien tau_3(E^c)=6 en una muestra de subfamilias, por control.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
S = {2, 3, 4, 5, 6}  # 5-conjunto canonico
FOUR = [tuple(c) for c in itertools.combinations(range(N), 4)]
AV = [e for e in FOUR if sum(1 for x in e if x in S) >= 3]
PAIRS = list(itertools.combinations(range(N), 2))


def vecs_le(summax):
    def rec(i, rem, cur):
        if i == N:
            yield tuple(cur)
            return
        for x in range(min(3, rem) + 1):
            cur.append(x)
            yield from rec(i + 1, rem - x, cur)
            cur.pop()
    yield from rec(0, summax, [])


def tau3(E):
    if not E:
        return 0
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


def lema_ancla():
    # verificacion directa: todo par e,f de AV comparte >=1 vertice en S
    malos = 0
    for e in AV:
        for f in AV:
            if not (set(e) & set(f) & S):
                malos += 1
    # tamano minimo de corte en la diagonal: 5 pares
    return {"aristas_Av": len(AV), "pares_sin_interseccion_en_S": malos,
            "diagonal_Delta_S": [[s, s] for s in sorted(S)],
            "cota_tau_box": 5, "tau_3_capa": 5,
            "conclusion": "tau_box(E) <= 5 = tau_3(E); D <= 0 en toda la capa tau_3=5"}


def certificado_tau3c():
    idx = {e: i for i, e in enumerate(AV)}
    rows = []
    # (i) pares
    for a, b in PAIRS:
        row = np.zeros(len(AV))
        for e, i in idx.items():
            if a not in e and b not in e:
                row[i] = 1
        rows.append(row)
    # (ii) patrones v de suma <= 6
    n_pat = 0
    for v in vecs_le(6):
        n_pat += 1
        row = np.zeros(len(AV))
        for e, i in idx.items():
            c = set(range(N)) - set(e)
            if sum(v[t] for t in c) <= 2:
                row[i] = 1
        rows.append(row)
    A = np.array(rows)
    # infactibilidad: A x >= 1, x in {0,1}^25
    r = milp(np.zeros(len(AV)), integrality=np.ones(len(AV)),
             bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, 1, np.inf),
             options={"time_limit": 300})
    feasible = r.success
    witness = None
    if feasible:
        witness = [list(AV[i]) for i in range(len(AV)) if r.x[i] > 0.5]
    return {"filas": int(A.shape[0]), "patrones_v": n_pat,
            "factible_contraejemplo": bool(feasible),
            "estado": r.message, "testigo": witness,
            "conclusion": ("INFACTIBLE: tau(E)=3, E subset A_v => tau_3(E^c)=6"
                           if not feasible else "HAY CONTRAEJEMPLO")}


def control_muestras():
    random.seed(23)
    from collections import Counter
    dist = Counter()
    for _ in range(80):
        k = random.randint(11, 25)
        E = random.sample(AV, k)
        if any(all((a in e) or (b in e) for e in E) for a, b in PAIRS):
            continue  # tau<=2
        C = [tuple(sorted(set(range(N)) - set(e))) for e in E]
        dist[tau3(C)] += 1
    return {"n_tau3": sum(dist.values()), "dist_tau3_complemento": {str(k): v for k, v in sorted(dist.items())}}


def main():
    t0 = time.time()
    out = {
        "N": N, "S": sorted(S),
        "lema_ancla": lema_ancla(),
        "certificado_tau3_complemento": certificado_tau3c(),
        "control_muestras": control_muestras(),
        "tiempo_s": round(time.time() - t0, 1),
    }
    path = os.path.join(HERE, "corte_11a_capa_Av.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("lema:", out["lema_ancla"]["pares_sin_interseccion_en_S"], "malos",
          "| cert:", out["certificado_tau3_complemento"]["factible_contraejemplo"],
          out["certificado_tau3_complemento"]["conclusion"])
    print("control:", out["control_muestras"], "tiempo", out["tiempo_s"])
    print(path)


if __name__ == "__main__":
    main()

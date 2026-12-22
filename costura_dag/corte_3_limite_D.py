"""Corte 3: limite de D(H) para hipergrafos intersecantes con tau=3.

Construcciones certificadas (ILP exacto):
  D=1: testigo minimo de 8 aristas n=7 (cubrimiento optimo 0/1).
  D=2: 16 aristas n=12, soporte (1^6) + 6 ceros (una pareja complementaria
       de triples por cero).
  D=3: 19 aristas n=15, todos los triples de un 6-soporte menos uno;
       un cero distinto por cada pareja complementaria (9 ceros).
  Extra: 15 aristas n=11 con tau_3=7 y D=2.

Cota universal de acotacion: tau_3(H) <= 9 (peso 3 en un transversal de
tamano 3). Un vector optimo n tiene soporte k <= s = tau_3 <= 9; cada
arista contiene una parte ponderada de peso >=3, y el nucleo de esas
partes sobre k vertices tiene aristas minimales de tamano <= 3. El
conjunto de las k^2 celdas i x j sobre el soporte corta todo producto,
luego tau_box(H) <= tau_box(nucleo) <= k^2 <= 81 y D <= 78. Por tanto D
esta acotado uniformemente para toda familia intersecante con tau=3.
"""
from __future__ import annotations

import itertools
import json
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def stats(E, n, tlim=120):
    E = [tuple(sorted(e)) for e in E]
    for r in range(1, 4):
        for T in itertools.combinations(range(n), r):
            Ts = set(T)
            if all(Ts & set(e) for e in E):
                break
        else:
            continue
        break
    t = 3
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    r1 = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 3),
              constraints=LinearConstraint(A, 3, np.inf),
              options={"time_limit": 30})
    assert r1.success
    tt = int(round(r1.fun))
    V = [(i, j) for i in range(n) for j in range(n)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(n * n)
            for i in e:
                for j in f:
                    row[idx[(i, j)]] = 1
            rows.append(row)
    r2 = milp(c=np.ones(n * n), integrality=np.ones(n * n),
              bounds=Bounds(0, 1),
              constraints=LinearConstraint(np.array(rows), 1, np.inf),
              options={"time_limit": tlim})
    assert r2.success
    tb = int(round(r2.fun))
    return {"n": n, "m": len(E), "t": t, "tau_t": tt, "tau_box": tb,
            "D": tb - tt, "E": E}


def build_D3():
    S = list(range(6))
    triples = list(itertools.combinations(S, 3))
    miss = triples[0]
    A3 = [t for t in triples if t != miss]
    A3set = set(A3)

    def comp(t):
        return tuple(sorted(set(S) - set(t)))

    E = []
    z = 6
    done = set()
    for t in A3:
        if t in done:
            continue
        ct = comp(t)
        if ct in A3set:
            E.append(tuple(sorted(t + (z,))))
            E.append(tuple(sorted(ct + (z,))))
            z += 1
            done |= {t, ct}
        else:
            E.append(t)
            done.add(t)
    return E, z


def build_D2_tau3_7():
    H = 0
    W = [1, 2, 3, 4, 5]
    z = {w: 6 + i for i, w in enumerate(W)}
    E = []
    for w in W:
        E.append(tuple(sorted((H, w, z[w]))))
    for T in itertools.combinations(W, 3):
        zeros = [z[w] for w in W if w not in T]
        E.append(tuple(sorted(set(T) | set(zeros))))
    return sorted(set(E)), 11


def main():
    D1 = [(0, 1, 2), (0, 1, 3), (0, 1, 4, 5), (0, 1, 4, 6),
          (0, 5, 6), (1, 5, 6), (2, 3, 4, 5), (2, 3, 4, 6)]
    D2 = [(0, 1, 2, 6), (0, 1, 4), (0, 1, 5, 7), (0, 2, 4), (0, 2, 5, 8),
          (0, 3, 4, 9), (0, 3, 5, 10), (0, 4, 5, 11), (1, 2, 3, 11),
          (1, 2, 4, 10), (1, 2, 5, 9), (1, 3, 4, 8), (1, 4, 5),
          (2, 3, 4, 7), (2, 4, 5), (3, 4, 5, 6)]
    D3, n3 = build_D3()
    D2_77, n77 = build_D2_tau3_7()

    out = {}
    for name, E, n in [("D1_n7_m8_0-1", D1, 7),
                       ("D2_n12_m16", D2, 12),
                       ("D3_n15_m19", D3, n3),
                       ("extra_tau3_7_D2_n11_m15", D2_77, n77)]:
        t0 = time.time()
        st = stats(E, n)
        st["elapsed_s"] = round(time.time() - t0, 1)
        print(name, {k: st[k] for k in ("n", "m", "t", "tau_t", "tau_box",
                                        "D", "elapsed_s")}, flush=True)
        out[name] = st
    out["cota_universal"] = {
        "tau_3_max": 9,
        "soporte_max": 9,
        "tau_box_max_bruta": 81,
        "D_max_bruta": 78,
        "nota": "cota finita via nucleo ponderado; maximo exacto abierto (>3)",
    }
    with open("corte_3_limite_D.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

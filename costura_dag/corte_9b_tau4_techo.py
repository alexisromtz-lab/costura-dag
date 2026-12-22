"""Fase 9b: la capa tau=4 (K_6^3 completo, m=20) y el techo del cubrimiento.

El testigo E20 (n=16, m=20, tau=4, tau_3=6, tau_box=10) tiene cubrimiento
3-fold optimo unico w6 = 1 sobre {0..5}, 0 en los 10 ceros.
Se prueba:
  1) unicidad exhaustiva del 6-cubrimiento optimo (suma 6),
  2) todos los 1023 subconjuntos no vacios de los 10 ceros (w6(S)=0):
     tau_3(E U S) y tau_h(E U S),
  3) 1200 subconjuntos aleatorios de los 16 vertices: ley de saturacion
     min(9, 6 + max(0, 3 - w6(S))) y maximo de tau_3 alcanzado.

Hallazgo: en tau=4 el techo 9 sobrevive, pero ya NO viene de T x T (que da
3*tau=12) sino de tau_3(E)+3 = 6+3: elevar el cubrimiento optimo w6 en S
siempre cuesta a lo sumo 3. La cota general correspondiente es
tau_t(E U {S}) <= tau_t(E) + t.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import time
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))


def tau_t(N, edges, t):
    A = np.zeros((len(edges), N))
    for i, e in enumerate(edges):
        for v in e:
            A[i, v] = 1
    res = milp(np.ones(N), integrality=np.ones(N), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, t, np.inf),
               options={"time_limit": 60})
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(res.fun))


def tau_h(N, edges):
    for k in range(1, N + 1):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc & set(e) for e in edges):
                return k
    return N


def parts(rem, maxv, maxn):
    if rem == 0:
        yield ()
        return
    if maxn == 0:
        return
    for x in range(min(rem, maxv), 0, -1):
        for rest in parts(rem - x, x, maxn - 1):
            yield (x,) + rest


def covers_at_sum(N, edges, t, target):
    Emasks = []
    for e in edges:
        m = 0
        for v in e:
            m |= 1 << v
        Emasks.append(m)
    out = []
    for pat in parts(target, t, N):
        for sup in itertools.combinations(range(N), len(pat)):
            ok = True
            for em in Emasks:
                ws = 0
                for i, x in zip(sup, pat):
                    if (em >> i) & 1:
                        ws += x
                if ws < t:
                    ok = False
                    break
            if ok:
                v = [0] * N
                for i, x in zip(sup, pat):
                    v[i] = x
                out.append(tuple(v))
    return out


def main():
    d8a = json.load(open(os.path.join(HERE, "corte_8a_escalera_k6.json")))
    r = [r for e in d8a["escalera"] for r in e["orbitas"] if r["tau"] == 4][0]
    N = r["N"]
    E = [tuple(e) for e in r["E"]]
    w6 = [1] * 6 + [0] * (N - 6)

    # (1) optimos suma 6
    c6 = covers_at_sum(N, E, 3, 6)
    unico = len(c6) == 1 and list(c6[0]) == w6
    print("optimos suma 6:", len(c6), "unico w6:", unico)

    # (2) todos los subconjuntos de ceros
    t0 = time.time()
    dist_zero = Counter()
    for mask in range(1, 1 << (N - 6)):
        S = tuple(6 + i for i in range(N - 6) if (mask >> i) & 1)
        F = E + [S]
        dist_zero[(tau_t(N, F, 3), tau_h(N, F))] += 1
    ztime = round(time.time() - t0, 1)
    print("ceros: 1023 en", ztime, "s dist (tau3,tau_h):", dict(dist_zero))

    # (3) muestra aleatoria sobre los 16
    random.seed(20261218)
    t0 = time.time()
    dist_rand = Counter()
    bad = 0
    max_t3 = 0
    max_th = 0
    for _ in range(1200):
        S = tuple(v for v in range(N) if random.random() < 0.5)
        if not S:
            continue
        F = E + [S]
        t3 = tau_t(N, F, 3)
        th = tau_h(N, F)
        w = sum(w6[v] for v in S)
        pred = min(9, 6 + max(0, 3 - w))
        dist_rand[(w, t3, th)] += 1
        max_t3 = max(max_t3, t3)
        max_th = max(max_th, th)
        if t3 != pred:
            bad += 1
    rtime = round(time.time() - t0, 1)
    print("aleatorios: violations", bad, "max tau3", max_t3, "max tau_h", max_th,
          "tiempo", rtime)
    for k in sorted(dist_rand):
        print("  w6,tau3,tau_h", k, dist_rand[k])

    out = {
        "testigo": "E20 (m=20, tau=4, tau_3=6, tau_box=10)",
        "N": N, "m": len(E),
        "cubrimientos_optimos_suma6": [list(c) for c in c6],
        "optimo_unico_es_w6": unico,
        "subconjuntos_ceros": {
            "probados": (1 << (N - 6)) - 1,
            "dist_tau3_tau_h": [{"tau_3": k[0], "tau_h": k[1], "cuenta": v}
                                for k, v in sorted(dist_zero.items())],
            "tiempo_s": ztime,
        },
        "muestra_aleatoria": {
            "n": sum(dist_rand.values()),
            "violaciones_ley": bad,
            "max_tau_3": max_t3,
            "max_tau_h": max_th,
            "dist_w6_tau3_tau_h": [
                {"w6": k[0], "tau_3": k[1], "tau_h": k[2], "cuenta": v}
                for k, v in sorted(dist_rand.items())
            ],
            "tiempo_s": rtime,
        },
        "ley_observada": "tau_3(E U S) = min(9, 6 + max(0, 3 - w6(S)))",
        "cota_general": "tau_t(E U S) <= tau_t(E) + t (elevar el optimo en S)",
        "nota_techo": "en tau=4 el techo 9 no es 3*tau=12 sino tau_3(E)+3=9",
    }
    path = os.path.join(HERE, "corte_9b_tau4_techo.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path)


if __name__ == "__main__":
    main()

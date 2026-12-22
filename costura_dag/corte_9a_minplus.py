"""Fase 9a: ley min-plus exacta del cubrimiento y resolucion de la escision tau_2=5/6.

Teorema (min-plus). Para todo hipergrafo E, umbral t>=1 y S subset V no vacio:
    tau_t(E U {S}) = min_{v cubrimiento t-fold de E} [ sum(v) + max(0, t - v(S)) ],
donde v cubre E si v in {0..t}^V y v(e)>=t para todo e in E.

Prueba: (<=) dado v, aumentar v en S hasta sumar >=t (siempre posible: cada
coordenada <=t y t|S|-v(S) >= t-v(S)) da un cubrimiento de E U {S} de suma
sum(v)+max(0,t-v(S)). (>=) todo cubrimiento de E U {S} es cubrimiento de E
con v(S)>=t, luego su suma es >= RHS.

Consecuencias verificadas aqui:
  1) La ley de saturacion de Fase 8 es la evaluacion exacta de este minimo.
  2) En la orbita tau=2 (n=12), para t=2 bastan los 88 cubrimientos de suma
     4,5,6 (1+12+75): el minimo reproduce exactamente tau_2(E U {S}) en los
     4095 S; los 12 cubrimientos de suma 5 son los que separan tau_2=5 (704)
     de tau_2=6 (319).
  3) Espectro de cubrimientos (conteo por suma) de los testigos pequenos.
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


def parts(rem, maxv, maxn):
    if rem == 0:
        yield ()
        return
    if maxn == 0:
        return
    for x in range(min(rem, maxv), 0, -1):
        for rest in parts(rem - x, x, maxn - 1):
            yield (x,) + rest


def covers_by_sum(N, E, t, smax):
    Emasks = []
    for e in E:
        m = 0
        for v in e:
            m |= 1 << v
        Emasks.append(m)
    out = {}
    for s in range(t, smax + 1):
        covs = []
        for pat in parts(s, t, N):
            for sup in itertools.combinations(range(N), len(pat)):
                # weighted coverage: need sum of weights on every edge >= t
                ok = True
                for em in Emasks:
                    wsum = 0
                    for i, x in zip(sup, pat):
                        if (em >> i) & 1:
                            wsum += x
                    if wsum < t:
                        ok = False
                        break
                if ok:
                    v = [0] * N
                    for i, x in zip(sup, pat):
                        v[i] = x
                    covs.append(tuple(v))
        out[s] = covs
    return out


def main():
    d8a = json.load(open(os.path.join(HERE, "corte_8a_escalera_k6.json")))
    r2 = [r for e in d8a["escalera"] for r in e["orbitas"] if r["tau"] == 2][0]
    N = r2["N"]
    E2 = [tuple(e) for e in r2["E"]]

    # (1) verificacion min-plus exhaustiva en la orbita tau=2 para t=2
    t0 = time.time()
    cov2 = covers_by_sum(N, E2, 2, 6)
    cts2 = {s: len(c) for s, c in cov2.items()}
    allcov2 = [c for s in cov2 for c in cov2[s]]
    bad = 0
    dist = Counter()
    for mask in range(1, 1 << N):
        S = tuple(v for v in range(N) if (mask >> v) & 1)
        actual = tau_t(N, E2 + [S], 2)
        rhs = min(sum(c) + max(0, 2 - sum(c[v] for v in S)) for c in allcov2)
        dist[(actual, rhs)] += 1
        if actual != rhs:
            bad += 1
    verif = {
        "N": N, "m": len(E2), "t": 2,
        "cubrimientos_por_suma": {str(k): v for k, v in sorted(cts2.items())},
        "total_cubrimientos_usados": len(allcov2),
        "subconjuntos_probados": (1 << N) - 1,
        "violaciones_minplus": bad,
        "dist_actual_vs_rhs": [{"actual": k[0], "rhs": k[1], "cuenta": v}
                               for k, v in sorted(dist.items())],
        "tiempo_s": round(time.time() - t0, 1),
    }
    print("min-plus t=2: probados", verif["subconjuntos_probados"],
          "violaciones", bad, "cubrimientos", verif["cubrimientos_por_suma"])

    # (2) escision tau_2=5/6 por los 12 cubrimientos de suma 5
    d8e = json.load(open(os.path.join(HERE, "corte_8e_ley_general_t.json")))
    recs = d8e["resultados"][0]["m0_en_t2"]
    V5 = cov2[5]
    pred5 = set(); pred6 = set()
    for x in recs:
        S = tuple(x["S"])
        if any(sum(c[v] for v in S) >= 2 for c in V5):
            pred5.add(S)
        else:
            pred6.add(S)
    act5 = {tuple(x["S"]) for x in recs if x["tau_t"] == 5}
    act6 = {tuple(x["S"]) for x in recs if x["tau_t"] == 6}
    escision = {
        "cubrimientos_suma_5": [list(c) for c in V5],
        "regla": "tau_2(E U {S}) = 5 sii existe v en Cov_5(E) con v(S)>=2; si no 6",
        "m0_total": len(recs),
        "pred_5": len(pred5), "pred_6": len(pred6),
        "actual_5": len(act5), "actual_6": len(act6),
        "discrepancias_5": len(pred5 ^ act5),
        "discrepancias_6": len(pred6 ^ act6),
    }
    print("esclusion 5/6:", escision["pred_5"], escision["actual_5"],
          "disc", escision["discrepancias_5"])

    # (3) espectro de cubrimientos de E7 y E8 (n=11, t=3, sumas hasta 9)
    base = json.load(open(os.path.join(HERE, "corte_3_limite_D.json")))
    e7 = base["extra_tau3_7_D2_n11_m15"]
    e8 = json.load(open(os.path.join(HERE, "corte_5b_tau3_8.json")))["resultado"]
    spectra = []
    for name, w in (("E7", e7), ("E8", e8)):
        t0 = time.time()
        covs = covers_by_sum(w["n"], [tuple(e) for e in w["E"]], 3, 9)
        spectra.append({
            "testigo": name, "N": w["n"], "m": len(w["E"]),
            "conteo_por_suma": {str(k): len(v) for k, v in sorted(covs.items())},
            "tiempo_s": round(time.time() - t0, 1),
        })
        print(name, "espectro", spectra[-1]["conteo_por_suma"],
              "tiempo", spectra[-1]["tiempo_s"])

    # (4) cubrimientos optimos de E20 (m=20, t=3, suma 6)
    r20 = [r for e in d8a["escalera"] for r in e["orbitas"] if r["tau"] == 4][0]
    cov20 = covers_by_sum(r20["N"], [tuple(e) for e in r20["E"]], 3, 6)
    spec20 = {"testigo": "E20_tau4", "N": r20["N"], "m": r20["m"],
              "conteo_por_suma": {str(k): len(v) for k, v in sorted(cov20.items())},
              "cubrimientos_suma_6": [list(c) for c in cov20[6]]}
    print("E20 optimos suma 6:", len(cov20[6]))

    out = {
        "teorema_minplus": "tau_t(E U {S}) = min_{v cubre_t(E)} [sum(v) + max(0, t - v(S))]",
        "verificacion_t2_orbita_tau2": verif,
        "esclusion_tau2_5_6": escision,
        "espectros_t3": spectra,
        "E20_optimos": spec20,
    }
    path = os.path.join(HERE, "corte_9a_minplus.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path)


if __name__ == "__main__":
    main()

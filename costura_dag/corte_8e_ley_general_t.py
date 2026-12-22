"""Fase 8e: la ley de saturacion generalizada en t (tope t*tau(E U {S})).

Sobre la orbita tau=2 de la escalera K_6^3 (m=15, n=12), para todo S no vacio
de V se registra tau_h(E U {S}), tau_2 y tau_3, y m(S) = max_w w(S) sobre los
cubrimientos t-fold optimos. Se prueba
    tau_t(E U {S}) = min(t * tau_h(E U {S}), tau_t(E) + max(0, t - m(S))).
Resultado: exacta para t=3 (0/4095 violaciones); para t=2 falla unicamente en
la celda (tau_h=3, m=0), que se escinde en tau_2=5 (704) y tau_2=6 (319).
"""
from __future__ import annotations
import itertools, json, os, time
from collections import Counter
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))

def tau_h(N, edges):
    for k in range(1, N + 1):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc.intersection(e) for e in edges):
                return k
    return N

def tau_t(N, edges, t):
    A = np.zeros((len(edges), N))
    for i, e in enumerate(edges):
        for v in e:
            A[i, v] = 1
    res = milp(np.ones(N), integrality=np.ones(N), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, t, np.inf),
               options={"time_limit": 30})
    return int(round(res.fun))

def parts(rem, maxv, maxn):
    if rem == 0:
        yield (); return
    if maxn == 0:
        return
    for x in range(min(rem, maxv), 0, -1):
        for rest in parts(rem - x, x, maxn - 1):
            yield (x,) + rest

def covers(N, edges, t, target):
    out = []
    for pat in parts(target, t, N):
        for sup in itertools.combinations(range(N), len(pat)):
            v = [0] * N
            for i, x in zip(sup, pat):
                v[i] = x
            if all(sum(v[x] for x in e) >= t for e in edges):
                out.append(tuple(v))
    return out

def main():
    d = json.load(open(os.path.join(HERE, "corte_8a_escalera_k6.json")))
    r = [r for e in d["escalera"] for r in e["orbitas"] if r["tau"] == 2][0]
    N = r["N"]; E = [tuple(e) for e in r["E"]]
    out = {"N": N, "m": len(E), "tau_base": r["tau"], "resultados": []}
    for t in (2, 3):
        tt = tau_t(N, E, t)
        cov = covers(N, E, t, tt)
        t0 = time.time()
        recs = []
        bad_H1 = 0
        dist = Counter()
        for mask in range(1, 1 << N):
            S = tuple(v for v in range(N) if (mask >> v) & 1)
            F = E + [S]
            th = tau_h(N, F)
            val = tau_t(N, F, t)
            m = max(sum(c[v] for v in S) for c in cov)
            pred_H1 = min(t * th, tt + max(0, t - m))
            if val != pred_H1:
                bad_H1 += 1
            dist[(th, m, val)] += 1
            if t == 2 and m == 0:
                recs.append({"S": list(S), "tau_h": th, "tau_t": val,
                             "|S|": len(S)})
        out["resultados"].append({
            "t": t, "tau_t_base": tt,
            "cubrimientos_optimos": [list(c) for c in cov],
            "probados": (1 << N) - 1,
            "violaciones_H1_tau_h": bad_H1,
            "dist_th_m_val": [
                {"tau_h": k[0], "m": k[1], "tau_t": k[2], "cuenta": v}
                for k, v in sorted(dist.items())
            ],
            "m0_en_t2": recs if t == 2 else None,
            "tiempo_s": round(time.time() - t0, 1),
        })
        print("t", t, "viol H1", bad_H1, "dist", sorted(dist.items())[:14])
    path = os.path.join(HERE, "corte_8e2_ley_cap_tau.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path)

if __name__ == "__main__":
    main()

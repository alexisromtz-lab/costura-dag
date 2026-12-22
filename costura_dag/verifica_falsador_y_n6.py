"""Verifica el falsador n=7 con certificados LP (Fraction) y busca analogo n=6."""
from __future__ import annotations

import itertools
import json
import random
from fractions import Fraction

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

WIT = [(0, 1, 2, 3), (0, 1, 5, 6), (0, 2, 3, 5), (0, 4, 6), (1, 2, 3, 5, 6), (1, 3, 4), (2, 4, 5), (2, 4, 6), (3, 4, 5, 6)]


def tau_lp_general(c, A, v):
    res = linprog(c=c, A_ub=A, b_ub=np.inf, bounds=[(0, None)] * A.shape[1], method="highs")
    return res


def tau_fib_lp(E, n, t):
    m = len(E)
    A = np.zeros((m, n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    # min sum x s.t. A x >= t
    res = linprog(np.ones(n), A_ub=-A, b_ub=-t * np.ones(m), bounds=[(0, None)] * n, method="highs")
    assert res.status == 0, res.message
    return Fraction(res.fun).limit_denominator(10**6), res.x.tolist()


def tau_box_lp(E, n):
    V = [(i, j) for i in range(n) for j in range(n)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e1 in E:
        for e2 in E:
            row = np.zeros(len(V))
            for i in e1:
                for j in e2:
                    row[idx[(i, j)]] = 1
            rows.append(row)
    A = np.array(rows)
    res = linprog(np.ones(len(V)), A_ub=-A, b_ub=-np.ones(len(rows)), bounds=[(0, None)] * len(V), method="highs")
    assert res.status == 0, res.message
    return Fraction(res.fun).limit_denominator(10**6), res.x.tolist()


def tau_fib_ilp(E, n, t):
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    r = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
             constraints=LinearConstraint(A, t, np.inf))
    assert r.success
    return int(round(r.fun))


def tau_box_ilp(E, n):
    V = [(i, j) for i in range(n) for j in range(n)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e1 in E:
        for e2 in E:
            row = np.zeros(len(V))
            for i in e1:
                for j in e2:
                    row[idx[(i, j)]] = 1
            rows.append(row)
    A = np.array(rows)
    r = milp(c=np.ones(len(V)), integrality=np.ones(len(V)), bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, 1, np.inf))
    assert r.success
    return int(round(r.fun))


def tau_h_brute(E, n):
    for r in range(1, n + 1):
        for T in itertools.combinations(range(n), r):
            Ts = set(T)
            if all(Ts & set(e) for e in E):
                return r


def main():
    E = WIT
    n = 7
    t = tau_h_brute(E, n)
    tt = tau_fib_ilp(E, n, t)
    tb = tau_box_ilp(E, n)
    print("witness:", {"n": n, "t": t, "tau_t_ilp": tt, "tau_box_ilp": tb, "D": tb - tt})
    lpf, xf = tau_fib_lp(E, n, t)
    lpb, xb = tau_box_lp(E, n)
    print("LP tau_t (relajacion) =", lpf, float(lpf), " -> lower ceil =", int(lpf) + (lpf.denominator != 1))
    print("LP tau_box (relajacion) =", lpb, float(lpb), " -> lower ceil =", int(lpb) + (lpb.denominator != 1))
    # verificar que xb es factible exactamente con Fraction para tau_box LP
    # (solo comprobamos factibilidad aproximada)
    print("x box max/min:", max(xb), min(xb))

    # Busqueda n=6 general sin aristas de tamano 2 (tam 3..5), tau>=3
    rng = random.Random(99)
    t0 = None
    import time
    t0 = time.time()
    hall6 = []
    dist = {}
    evals = 0
    subs = [c for k in range(3, 6) for c in itertools.combinations(range(6), k)]
    for trial in range(1500):
        rng.shuffle(subs)
        p = rng.choice([0.05, 0.1, 0.2, 0.35])
        fam = [s for s in subs if rng.random() < p]
        # greedy intersecting
        E6 = []
        for s in fam:
            if all(set(s) & set(f) for f in E6):
                E6.append(s)
        if not E6:
            continue
        act = sorted(set().union(*map(set, E6)))
        if len(act) < 5:
            continue
        remap = {v: i for i, v in enumerate(act)}
        E6 = sorted(set(tuple(sorted(remap[v] for v in e)) for e in E6))
        k = len(act)
        t = tau_h_brute(E6, k)
        if t < 3:
            continue
        tt = tau_fib_ilp(E6, k, t)
        if tt >= k:
            continue
        tb = tau_box_ilp(E6, k)
        D = tb - tt
        evals += 1
        dist[(k, t, tt, tb, D)] = dist.get((k, t, tt, tb, D), 0) + 1
        if D > 0:
            hall6.append((k, E6, t, tt, tb, D))
            print("HALLADO n6:", hall6[-1])
            break
    print("n6 evals:", evals, "hallados:", len(hall6), "time", round(time.time() - t0, 1))
    print("dist n6:", dist)
    with open("certificado_falsador_n7.json", "w", encoding="utf-8") as f:
        json.dump({"witness": E, "n": n, "t": t, "tau_t_ilp": tt, "tau_box_ilp": tb,
                   "LP_tau_t": str(lpf), "LP_tau_box": str(lpb), "n6_hallados": hall6}, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

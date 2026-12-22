"""Muestreo aleatorio de hipergrafos intersecantes generales en n=7
(todos los tamanos de arista), buscando D>0. Filtra tau_t<7.
"""
from __future__ import annotations

import itertools
import random
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

N = 7


def tau_h(E, n):
    # exacto fuerza bruta n<=7
    for r in range(1, n + 1):
        for T in itertools.combinations(range(n), r):
            Ts = set(T)
            if all(Ts & set(e) for e in E):
                return r
    return n


def tau_fib(E, n, t):
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, t, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def tau_box(E, n):
    V = [(i, j) for i in range(n) for j in range(n)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e1 in E:
        for e2 in E:
            row = np.zeros(len(V))
            for i in e1:
                for j in e2:
                    row[idx[(i, j)]] = 1.0
            rows.append(row)
    A = np.array(rows)
    res = milp(c=np.ones(len(V)), integrality=np.ones(len(V)), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, 1, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def gen(rng):
    subs = []
    for k in range(2, N):  # excluye singleton (tau=1) y full (poco relevante)
        for c in itertools.combinations(range(N), k):
            subs.append(c)
    rng.shuffle(subs)
    p = rng.choice([0.03, 0.06, 0.12, 0.25])
    E = []
    for s in subs:
        if rng.random() < p and all(set(s) & set(e) for e in E):
            E.append(s)
    if not E:
        return None
    # activos
    act = sorted(set().union(*map(set, E)))
    if len(act) < 5:
        return None
    remap = {v: i for i, v in enumerate(act)}
    E = [tuple(sorted(remap[v] for v in e)) for e in E]
    return E, len(act)


def main():
    rng = random.Random(20261218)
    t0 = time.time()
    evals = 0
    hallados = []
    dist_D = {}
    for trial in range(3000):
        x = gen(rng)
        if x is None:
            continue
        E, k = x
        t = tau_h(E, k)
        if t == 1:
            continue
        tt = tau_fib(E, k, t)
        if tt >= k:
            continue
        tb = tau_box(E, k)
        D = tb - tt
        evals += 1
        dist_D[(k, t, tt, tb, D)] = dist_D.get((k, t, tt, tb, D), 0) + 1
        if D > 0:
            hallados.append((k, E, t, tt, tb, D))
            print("HALLADO:", hallados[-1])
            break
        if evals % 200 == 0:
            print(f"  evals={evals} t={time.time()-t0:.1f}s")
    print("evals:", evals, "hallados:", len(hallados), "time", time.time() - t0)
    print("dist:", sorted(dist_D.items(), key=lambda z: -z[1])[:15])


if __name__ == "__main__":
    main()

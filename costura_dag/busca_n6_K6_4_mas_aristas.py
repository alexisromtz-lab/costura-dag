"""Busca falsador n=6 alrededor de K6^4: agrega 3-edges/5-edges, quita 4-edges.
Filtra tau=3, tau_t<6, calcula tau_box y reporta D>0.
"""
from __future__ import annotations

import itertools
import json
import random
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

N = 6
E4 = list(itertools.combinations(range(N), 4))
E3 = list(itertools.combinations(range(N), 3))
E5 = list(itertools.combinations(range(N), 5))


def tau_h(E, n=6):
    for r in range(1, n + 1):
        for T in itertools.combinations(range(n), r):
            Ts = set(T)
            if all(Ts & set(e) for e in E):
                return r


def tau_fib(E, n, t):
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    r = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
             constraints=LinearConstraint(A, t, np.inf))
    assert r.success, r.message
    return int(round(r.fun))


def tau_box(E, n):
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
    assert r.success, r.message
    return int(round(r.fun))


def inter(E):
    for i, e in enumerate(E):
        for f in E[i + 1:]:
            if not (set(e) & set(f)):
                return False
    return True


def eval_fam(E):
    E = sorted(set(E))
    if not inter(E):
        return None
    t = tau_h(E, 6)
    if t < 3:
        return None
    tt = tau_fib(E, 6, t)
    if tt >= 6:
        return None
    tb = tau_box(E, 6)
    return t, tt, tb, tb - tt


def main():
    rng = random.Random(7)
    t0 = time.time()
    dist = {}
    hall = []
    evals = 0
    # 1) K6^4 + subset de 5-edges (64)
    for mask in range(1 << 6):
        E = E4 + [E5[i] for i in range(6) if (mask >> i) & 1]
        r = eval_fam(E)
        if r:
            evals += 1
            key = ("K4+5", r)
            dist[key] = dist.get(key, 0) + 1
            if r[3] > 0:
                hall.append((E, r)); print("HALL", hall[-1])
    print("K4+5 done evals", evals, "time", round(time.time() - t0, 1))
    # 2) muestreo K6^4 (posible subconjunto) + 3-edges aleatorios (y 5-edges)
    for trial in range(800):
        # elegir subconjunto de 3-edges evitando pares complementarios
        rand3 = E3[:]
        rng.shuffle(rand3)
        chosen3 = []
        p = rng.choice([0.1, 0.25, 0.4, 0.6])
        for e in rand3:
            if rng.random() < p and all(set(e) & set(f) for f in chosen3):
                chosen3.append(e)
        # quitar algunos 4-edges? mantener la mayoria para tau=3
        drop = rng.choice([0, 0, 0, 1, 2, 3])
        e4 = E4[:]
        rng.shuffle(e4)
        chosen4 = e4[drop:]
        E = chosen4 + chosen3
        r = eval_fam(E)
        if r:
            evals += 1
            dist[("rand", r)] = dist.get(("rand", r), 0) + 1
            if r[3] > 0:
                hall.append((E, r)); print("HALL", hall[-1]); break
    print("total evals", evals, "hall", len(hall), "time", round(time.time() - t0, 1))
    print("dist:", dist)
    with open("busca_n6_alrededor_K6_4.json", "w", encoding="utf-8") as f:
        json.dump({"hall": hall, "dist": {str(k): v for k, v in dist.items()}}, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

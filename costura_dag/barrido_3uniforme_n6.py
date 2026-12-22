"""Barrido exhaustivo de familias 3-uniformes intersecantes en n=5,6.

n=6: cualquier par de triples disjuntos es complementario (10 pares), luego
toda familia intersecante elige a lo sumo uno de cada par -> 3^10 = 59049.
Se reducen vertices inactivos, se decide tau por fuerza bruta y se reporta
la distribucion. Luego se calcula tau_t y tau_box para las clases candidatas
(tau=2 y tau_t < n_activo).
"""
from __future__ import annotations

import itertools
import json
import sys
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def familias_3uniforme_n6():
    triples = list(itertools.combinations(range(6), 3))
    # pares complementarios
    idx = {t: i for i, t in enumerate(triples)}
    pares = []
    vistos = set()
    for i, t in enumerate(triples):
        c = tuple(sorted(set(range(6)) - set(t)))
        j = idx[c]
        if (min(i, j), max(i, j)) not in vistos:
            vistos.add((min(i, j), max(i, j)))
            pares.append((i, j))
    assert len(pares) == 10
    for choices in itertools.product((0, 1, 2), repeat=10):
        E = []
        for ch, (i, j) in zip(choices, pares):
            if ch == 1:
                E.append(triples[i])
            elif ch == 2:
                E.append(triples[j])
        if E:
            yield E


def activos(E):
    return sorted(set().union(*map(set, E)))


def tau_pequeno(E, V):
    s = set(V)
    # 1
    for v in V:
        if all(v in e for e in E):
            return 1
    # 2
    for a, b in itertools.combinations(V, 2):
        if all(a in e or b in e for e in E):
            return 2
    # 3 (una arista es transversal si H es intersecante)
    return 3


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


def main():
    dist_tau = Counter()
    dist_size = Counter()
    activos_hist = Counter()
    cand = []
    total = 0
    for E in familias_3uniforme_n6():
        total += 1
        V = activos(E)
        activos_hist[len(V)] += 1
        t = tau_pequeno(E, V)
        dist_tau[t] += 1
        dist_size[(len(E), t)] += 1
        if t == 2 and len(V) >= 4:
            cand.append((E, V, t))
    print("total familias:", total)
    print("vertices activos:", dict(sorted(activos_hist.items())))
    print("tau:", dict(sorted(dist_tau.items())))
    print("candidatas tau=2:", len(cand))
    sys.stdout.flush()

    # Evaluar tau_t y tau_box para tau=2. Para acelerar, deduplicar por
    # (conjunto de aristas) ya es unico; reducimos reetiquetando activos a 0..k-1.
    D_dist = Counter()
    tau_t_hist = Counter()
    hallados = []
    procesadas = 0
    for E, V, t in cand:
        remap = {v: i for i, v in enumerate(V)}
        Er = sorted(tuple(sorted(remap[v] for v in e)) for e in E)
        k = len(V)
        tt = tau_fib(Er, k, t)
        tau_t_hist[tt] += 1
        if tt < k:
            tb = tau_box(Er, k)
            D = tb - tt
            D_dist[(k, tt, tb, D)] += 1
            if D > 0:
                hallados.append({"V": k, "edges": Er, "t": t, "tau_t": tt, "tau_box": tb, "D": D})
                print("HALLADO:", hallados[-1])
                break
        procesadas += 1
        if procesadas % 500 == 0:
            print(f"  procesadas {procesadas}/{len(cand)}, hallados={len(hallados)}", flush=True)
    print("procesadas:", procesadas, "hallados:", len(hallados))
    print("tau_t hist:", dict(sorted(tau_t_hist.items())))
    print("D/tuples top:", D_dist.most_common(20))
    print("D>0:", len(hallados))
    if not hallados:
        print("Sin falsador 3-uniforme n=6 (tau=2).")


if __name__ == "__main__":
    main()

"""Barrido exhaustivo y deduplicado (orbits S6) de familias 3-uniformes
intersecantes en n=6. Calcula tau, tau_t y tau_box exactos por ILP para cada
clase (o por fuerza bruta combinatoria para tau_t en tau=2).

Se usa tabla de chunks 10+10 bits para canonizar rapido bajo S6.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def build_canon_tables():
    triples = list(itertools.combinations(range(6), 3))
    idx = {t: i for i, t in enumerate(triples)}
    perms = list(itertools.permutations(range(6)))
    # Para cada perm, mapa de bit i -> bit image
    maps = []
    for p in perms:
        m = [0] * 20
        for i, t in enumerate(triples):
            im = tuple(sorted(p[x] for x in t))
            m[i] = 1 << idx[im]
        maps.append(m)
    # chunk tables: lo (0..9), hi (10..19)
    lo = []
    hi = []
    for m in maps:
        tl = [0] * 1024
        th = [0] * 1024
        for c in range(1024):
            v = 0
            x = c
            while x:
                b = x & -x
                i = b.bit_length() - 1
                v |= m[i]
                x ^= b
            tl[c] = v
            v = 0
            x = c
            while x:
                b = x & -x
                i = b.bit_length() - 1
                v |= m[10 + i]
                x ^= b
            th[c] = v
        lo.append(tl)
        hi.append(th)
    return triples, lo, hi


TRIPLES, LO, HI = build_canon_tables()


def canon_masks():
    idx = {t: i for i, t in enumerate(TRIPLES)}
    pares = []
    vistos = set()
    for i, t in enumerate(TRIPLES):
        c = tuple(sorted(set(range(6)) - set(t)))
        j = idx[c]
        if (min(i, j), max(i, j)) not in vistos:
            vistos.add((min(i, j), max(i, j)))
            pares.append((i, j))
    assert len(pares) == 10
    out = set()
    for choices in itertools.product((0, 1, 2), repeat=10):
        mask = 0
        for ch, (i, j) in zip(choices, pares):
            if ch == 1:
                mask |= 1 << i
            elif ch == 2:
                mask |= 1 << j
        if mask == 0:
            continue
        # canonizar
        best = None
        mlow = mask & 1023
        mhi = mask >> 10
        for p in range(720):
            cm = LO[p][mlow] | HI[p][mhi]
            if best is None or cm < best:
                best = cm
        out.add(best)
    return out


def mask_a_edges(mask):
    return [TRIPLES[i] for i in range(20) if (mask >> i) & 1]


def activos(E):
    return sorted(set().union(*map(set, E)))


def tau_pequeno(E, V):
    for v in V:
        if all(v in e for e in E):
            return 1
    for a, b in itertools.combinations(V, 2):
        if all(a in e or b in e for e in E):
            return 2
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


def tau_box_ilp(E, n):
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
    masks = canon_masks()
    print("clases (orbits S6) de familias 3-uniformes intersecantes:", len(masks))
    sys.stdout.flush()
    dist_tau = Counter()
    dist_D = Counter()
    hallados = []
    rows = []
    for mask in sorted(masks):
        E = mask_a_edges(mask)
        V = activos(E)
        k = len(V)
        remap = {v: i for i, v in enumerate(V)}
        Er = sorted(tuple(sorted(remap[v] for v in e)) for e in E)
        t = tau_pequeno(Er, list(range(k)))
        dist_tau[t] += 1
        if t == 1:
            tt = 1
            tb = 1
            D = 0
        else:
            tt = tau_fib(Er, k, t)
            tb = tau_box_ilp(Er, k)
            D = tb - tt
        dist_D[(k, t, tt, tb, D)] += 1
        rows.append({"k": k, "t": t, "tau_t": tt, "tau_box": tb, "D": D, "E": Er})
        if D > 0:
            hallados.append({"k": k, "t": t, "tau_t": tt, "tau_box": tb, "D": D, "E": Er})
            print("HALLADO:", hallados[-1])
    print("clases por tau:", dict(sorted(dist_tau.items())))
    print("D>0 clases:", len(hallados))
    print("distribucion (k,t,taut,box,D):")
    for key, v in sorted(dist_D.items()):
        print("  ", key, v)
    with open("barrido_3uniforme_n6_clases.json", "w", encoding="utf-8") as f:
        json.dump({"clases": len(masks), "dist_D": [{"key": list(k), "n": v} for k, v in sorted(dist_D.items())],
                   "hallados": hallados}, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

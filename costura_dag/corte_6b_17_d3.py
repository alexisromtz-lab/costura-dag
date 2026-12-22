"""Fase 6b: todos los soportes de 17 aristas con patron (1^6).

Un soporte de 17 aristas del patron (1^6) es A3 = K_6^3 menos 3 triples.
Hay C(20,3)=1140 subconjuntos; se clasifican por orbitas S6 y cada
representante se realiza pegando un cero distinto a cada pareja
complementaria completa. Se mide exacto tau, tau_3, tau_box, D.

Esto incluye las 35 deleciones directas de Fase 5 y todos los 2-switches.
"""
from __future__ import annotations

import itertools
import json
import os
from collections import defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
TRIPLES = list(itertools.combinations(range(6), 3))
TIDX = {t: i for i, t in enumerate(TRIPLES)}
FULLMASK = (1 << 20) - 1


def all_perms():
    perms = list(itertools.permutations(range(6)))
    img = []
    for p in perms:
        row = []
        for t in TRIPLES:
            im = tuple(sorted(p[x] for x in t))
            row.append(TIDX[im])
        img.append(row)
    return perms, img


def canonical_missing(mask, img):
    best = None
    for row in img:
        m = 0
        x = mask
        while x:
            b = x & -x
            i = b.bit_length() - 1
            x ^= b
            m |= 1 << row[i]
        if best is None or m < best:
            best = m
    return best


def bits(mask):
    out = []
    while mask:
        b = mask & -mask
        out.append(b.bit_length() - 1)
        mask ^= b
    return out


def build(A3_mask):
    S = {TRIPLES[i] for i in bits(A3_mask)}
    pairs = []
    for t in TRIPLES:
        if t not in S:
            continue
        c = tuple(sorted(set(range(6)) - set(t)))
        if c in S and t < c:
            pairs.append((t, c))
    zmap = {}
    for idx, (a, b) in enumerate(pairs):
        zmap[a] = zmap[b] = 6 + idx
    E = []
    for t in sorted(S):
        e = list(t)
        if t in zmap:
            e.append(zmap[t])
        E.append(tuple(sorted(set(e))))
    return 6 + len(pairs), E, len(pairs)


def tau_h(N, E):
    for k in range(1, 4):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc.intersection(e) for e in E):
                return k
    return 4


def tau_fib(N, E, t):
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    res = milp(
        np.ones(N), integrality=np.ones(N), bounds=Bounds(np.zeros(N), np.full(N, t)),
        constraints=LinearConstraint(A, np.full(len(E), t), np.full(len(E), np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(res.fun))


def tau_box(N, E):
    n = N * N
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(n)
            for i in e:
                for j in f:
                    row[i * N + j] = 1
            rows.append(row)
    res = milp(
        np.ones(n), integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(np.array(rows), np.ones(len(rows)), np.full(len(rows), np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(res.fun))


def main():
    perms, img = all_perms()
    orbit_map = defaultdict(list)
    for missing in itertools.combinations(range(20), 3):
        mask = sum(1 << i for i in missing)
        c = canonical_missing(mask, img)
        orbit_map[c].append(mask)
    print("subconjuntos 1140 -> orbitas", len(orbit_map), flush=True)
    recs = []
    for rep_idx, (c, members) in enumerate(sorted(orbit_map.items())):
        missing_t = [list(TRIPLES[i]) for i in bits(c)]
        A3 = FULLMASK ^ c
        N, E, z = build(A3)
        th = tau_h(N, E)
        tt = tau_fib(N, E, th) if th in (2, 3) else None
        tb = tau_box(N, E) if th == 3 else None
        D = (tb - tt) if tb is not None and tt is not None else None
        rec = {
            "orbit_size": len(members),
            "missing_triples": missing_t,
            "N": N, "zeros": z, "m": len(E),
            "tau": th, "tau_3": tt, "tau_box": tb, "D": D,
            "A3_triples": [list(TRIPLES[i]) for i in bits(A3)],
        }
        recs.append(rec)
        print(rep_idx + 1, "orbit_size", len(members), "missing", missing_t,
              "N", N, "z", z, "t", th, "tt", tt, "tb", tb, "D", D, flush=True)
    out = {
        "total_17_subsets": 1140,
        "orbitas_S6": len(orbit_map),
        "resumen": [
            {"orbit_size": r["orbit_size"], "missing_triples": r["missing_triples"],
             "N": r["N"], "zeros": r["zeros"], "tau": r["tau"], "tau_3": r["tau_3"],
             "tau_box": r["tau_box"], "D": r["D"]}
            for r in recs
        ],
        "D3_alcanzados": sum(1 for r in recs if r["D"] == 3),
        "D2_alcanzados": sum(1 for r in recs if r["D"] == 2),
        "D1_alcanzados": sum(1 for r in recs if r["D"] == 1),
        "D0": sum(1 for r in recs if r["D"] == 0),
        "orbitas": recs,
    }
    path = os.path.join(HERE, "corte_6b_17_d3.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path, "D3", out["D3_alcanzados"], "D2", out["D2_alcanzados"],
          "D1", out["D1_alcanzados"], "D0", out["D0"])


if __name__ == "__main__":
    main()

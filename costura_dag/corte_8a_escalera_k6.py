"""Fase 8a: escalera completa de K_6^3 (m=15..20) por orbitas S6.

Cada soporte es A3 = subconjunto de los 20 triples de K_6^3. Se clasifican
todas las orbitas S6 de cada tamano m=15..20 y cada representante se realiza
pegando un cero distinto a cada pareja complementaria completa (pegado minimo,
identico a Fase 6b). Se mide exacto (tau, tau_3, tau_box, D).

Objetivo: mapa completo de la capa tau=3 a lo largo de la escalera, y localizar
el inicio/meseta de tau_box=9 y la muerte de tau=3.
"""
from __future__ import annotations

import itertools
import json
import os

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
    for k in range(1, N + 1):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc.intersection(e) for e in E):
                return k
    return N


def tau_fib(N, E, t):
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    res = milp(
        np.ones(N),
        integrality=np.ones(N),
        bounds=Bounds(np.zeros(N), np.full(N, t)),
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
        np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(np.array(rows), np.ones(len(rows)), np.full(len(rows), np.inf)),
    )
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(res.fun))


def orbit_reps(m, maps):
    if m >= 10:
        om_list = itertools.combinations(range(20), 20 - m)
        subsets = []
        for om in om_list:
            mask = FULLMASK
            for j in om:
                mask &= ~(1 << j)
            subsets.append(mask)
    else:
        subsets = []
        for cb in itertools.combinations(range(20), m):
            mask = 0
            for j in cb:
                mask |= 1 << j
            subsets.append(mask)
    found = set()
    reps = []
    for mask in subsets:
        if mask in found:
            continue
        b = bits(mask)
        orb = set()
        for mp in maps:
            nm = 0
            for i in b:
                nm |= 1 << mp[i]
            orb.add(nm)
        found |= orb
        reps.append((mask, len(orb)))
    return reps


def main():
    _, maps = all_perms()
    escalera = []
    total_orb = 0
    for m in range(15, 21):
        reps = orbit_reps(m, maps)
        total_orb += len(reps)
        recs = []
        for mask, osize in sorted(reps, key=lambda x: (x[1], x[0])):
            N, E, zeros = build(mask)
            th = tau_h(N, E)
            tt = tau_fib(N, E, 3)
            tb = tau_box(N, E)
            A3 = [list(TRIPLES[i]) for i in bits(mask)]
            recs.append({
                "orbit_size": osize,
                "N": N, "zeros": zeros, "m": len(E),
                "tau": th, "tau_3": tt, "tau_box": tb, "D": tb - tt,
                "A3": A3, "E": [list(e) for e in E],
            })
        # resumen por (tau,tau_3,tau_box,D)
        from collections import Counter
        cnt = Counter((r["tau"], r["tau_3"], r["tau_box"], r["D"]) for r in recs)
        escalera.append({
            "m_triples": m,
            "orbitas_S6": len(reps),
            "subfamilias_TOTAL": sum(osize for _, osize in reps),
            "por_invariante": [
                {"tau": k[0], "tau_3": k[1], "tau_box": k[2], "D": k[3],
                 "orbitas": v, "subfamilias": sum(r["orbit_size"] for r in recs
                                                 if (r["tau"], r["tau_3"], r["tau_box"], r["D"]) == k)}
                for k, v in sorted(cnt.items())
            ],
            "orbitas": recs,
        })
        print(f"m={m}: {len(reps)} orbitas; "
              + "; ".join(f"({k[0]},{k[1]},{k[2]},D={k[3]}) x{v}" for k, v in sorted(cnt.items())))

    out = {
        "familia": "soportes A3 subset K_6^3, pegado minimo de ceros por pareja complementaria",
        "rango_m": [15, 19],
        "m_sin_tau3": [20],
        "total_orbitas": total_orb,
        "nota_m20": "K_6^3 completo tiene tau=4 como nucleo; se reporta igual",
        "escalera": escalera,
    }
    path = os.path.join(HERE, "corte_8a_escalera_k6.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path)


if __name__ == "__main__":
    main()

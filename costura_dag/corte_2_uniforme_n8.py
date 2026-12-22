"""Corte 2 (uniforme): 3-uniformes intersecantes con tau>=3.

Enumeracion exacta de familias intersecantes 3-uniformes con tau>=3
(via pares no cortados) para n=7,8,9:
 - n=7: 3390 activas en 7 vertices, TODAS con tau=3.
 - n=8: 0 familias activas en 8 vertices (solo aparecen hasta 7).
 - n=9: 0 activas en 8 o 9 vertices.
Teorema: si H es 3-uniforme intersecante con tau=3, un transversal
minimo T={a,b,c} da aristas e_a,e_b,e_c con e_x cap T={x}; sus partes
fuera de T son tres 2-subconjuntos que se cortan dos a dos, cuya union
tiene a lo sumo 4 vertices. Por tanto |V| <= 3+4 = 7.
Como toda familia 3-uniforme intersecante en <=7 vertices con tau=3
tiene D=0 (barrido previo; ademas tau_3=|V|), no hay falsador 3-uniforme
en n=8 ni en ningun n>=8.
"""
from __future__ import annotations

import itertools
import json
import time
from collections import Counter


def enumerar(n):
    T = list(itertools.combinations(range(n), 3))
    N = len(T)
    ADJ = [0] * N
    for i, t in enumerate(T):
        s = set(t)
        for j, u in enumerate(T):
            if i != j and s.isdisjoint(u):
                ADJ[i] |= 1 << j
    PAIRS = list(itertools.combinations(range(n), 2))
    AVOID = []
    for a, b in PAIRS:
        m = 0
        for i, t in enumerate(T):
            if a not in t and b not in t:
                m |= 1 << i
        AVOID.append(m)
    PC = lambda x: bin(x).count("1")
    dist_active = Counter()
    dist_tau_active = Counter()
    t0 = time.time()

    def tau_h_full(mask):
        Es = [set(T[i]) for i in range(N) if (mask >> i) & 1]
        for r in range(1, 4):
            for C in itertools.combinations(range(n), r):
                Cs = set(C)
                if all(Cs & e for e in Es):
                    return r
        return 4

    def rec(avail, mask, killed):
        alive = ((1 << len(AVOID)) - 1) ^ killed
        am = alive
        while am:
            b = am & -am
            p = b.bit_length() - 1
            am ^= b
            if not (avail & AVOID[p]):
                return
        if avail == 0:
            if mask:
                active = 0
                x = mask
                while x:
                    b = x & -x
                    i = b.bit_length() - 1
                    x ^= b
                    for v in T[i]:
                        active |= 1 << v
                k = PC(active)
                dist_active[k] += 1
                if k == 7:
                    dist_tau_active[tau_h_full(mask)] += 1
            return
        best = -1
        bd = -1
        x = avail
        while x:
            b = x & -x
            i = b.bit_length() - 1
            x ^= b
            d = PC(ADJ[i] & avail)
            if d > bd:
                bd = d
                best = i
        v = best
        bit = 1 << v
        rec(avail & ~bit, mask, killed)
        nk = killed
        tv = set(T[v])
        for p, (a, b) in enumerate(PAIRS):
            if a not in tv and b not in tv:
                nk |= 1 << p
        rec(avail & ~bit & ~ADJ[v], mask | bit, nk)

    rec((1 << N) - 1, 0, 0)
    return {
        "n": n,
        "active_counts": dict(sorted(dist_active.items())),
        "tau_on_active7": dict(sorted(dist_tau_active.items())),
        "elapsed_s": round(time.time() - t0, 1),
    }


def main():
    out = {}
    for n in (7, 8, 9):
        r = enumerar(n)
        print(r, flush=True)
        out[f"n{n}"] = r
    out["teorema"] = "3-uniforme intersecante con tau=3 implica |V| <= 7"
    out["conclusion"] = "no existe falsador 3-uniforme en n=8 (ni en n>=8)"
    with open("corte_2_uniforme_n8.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

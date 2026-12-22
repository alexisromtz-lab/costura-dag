"""Fase 5c: clasificacion completa de falsadores de 8 aristas en n=7.

Toda familia H de 8 aristas con tau=3 contiene un subconjunto de 7 aristas con
tau=3 (quitar aristas no crea transversales <=2 ni destruye un transversal de
tamano 3). Por tanto basta extender todas las familias de 7 aristas ya
clasificadas en corte_2b_minimo_n7.py.

Se filtran las extensiones por el criterio de permutacion 0/1 (cache) y, para
las que fallan, se decide exacto si existe transversal de 6 celdas. Los
falsadores se clasifican por orbita S7 y se certifican por ILP.
"""
from __future__ import annotations

import itertools
import json
import os
import time
from collections import Counter

from corte_2b_minimo_n7 import (
    N, ALLT, PC, enum_covers, prep, extend_by_one, perm_cache_setup,
    has6_greedy, has6_exact, exact_stats_cert,
)

HERE = os.path.dirname(os.path.abspath(__file__))


def all_families_size7():
    v2 = (1, 1, 1, 1, 1, 1, 0)
    A2, fams67, nodes = enum_covers(v2, 7)
    A2, interT2, inter2_2, interEdge2, disj2 = prep(v2)
    fams6 = {m for m in fams67 if PC(m) == 6}
    ext7 = extend_by_one(A2, interT2, interEdge2, fams6)
    all7 = {m for m in fams67 if PC(m) == 7} | ext7
    return A2, interT2, interEdge2, all7


def permute_mask(em, perm):
    out = 0
    for i in range(7):
        if (em >> i) & 1:
            out |= 1 << perm[i]
    return out


def canonical_edges(edge_masks, perms):
    best = None
    for perm in perms:
        t = tuple(sorted(permute_mask(em, perm) for em in edge_masks))
        if best is None or t < best:
            best = t
    return best


def main():
    t0 = time.time()
    A2, interT2, interEdge2, all7 = all_families_size7()
    v2 = (1, 1, 1, 1, 1, 1, 0)
    tidx, has_perm, pcache = perm_cache_setup()
    support = set(range(6))
    idx3 = []
    for em, e in A2:
        part = tuple(sorted(x for x in e if x in support))
        idx3.append(1 << tidx[part] if len(part) == 3 else 0)
    allbits = (1 << len(A2)) - 1
    fail_candidates = set()
    ext_attempts = 0
    for msk in all7:
        idxs = [i for i in range(len(A2)) if (msk >> i) & 1]
        common = allbits
        candT = ALLT
        a3 = 0
        for i in idxs:
            common &= interEdge2[i]
            candT &= interT2[i]
            a3 |= idx3[i]
        cand = common & ~msk
        x = cand
        while x:
            b = x & -x
            j = b.bit_length() - 1
            x ^= b
            if candT & interT2[j]:
                ext_attempts += 1
                na3 = a3 | idx3[j]
                if not has_perm(na3):
                    fail_candidates.add(msk | b)
    print("size7", len(all7), "ext_attempts", ext_attempts,
          "fail_candidates", len(fail_candidates), "perm_cache", len(pcache),
          "t", round(time.time() - t0, 1), flush=True)

    hits = []
    stats_greedy = Counter()
    for msk in fail_candidates:
        idxs = [i for i in range(len(A2)) if (msk >> i) & 1]
        ems = [A2[i][0] for i in idxs]
        ok = has6_greedy(ems, 120)
        if ok:
            stats_greedy["greedy"] += 1
            continue
        ok = has6_exact(ems)
        if ok:
            stats_greedy["exact_si"] += 1
            continue
        stats_greedy["exact_no_hit"] += 1
        hits.append(tuple(sorted(ems)))
    print("hits etiquetados", len(hits), stats_greedy,
          "t", round(time.time() - t0, 1), flush=True)

    perms = list(itertools.permutations(range(7)))
    orbits = {}
    for ems in hits:
        key = canonical_edges(ems, perms)
        orbits.setdefault(key, []).append(ems)
    orbit_recs = []
    for key, members in orbits.items():
        edges = [tuple(i for i in range(7) if (em >> i) & 1) for em in key]
        cert = exact_stats_cert(edges, 7)
        # completar tau_box si exact_stats_cert tarda/depende: ya lo calcula
        orbit_recs.append({
            "orbit_size_labeled": len(members),
            "canonical_edges": edges,
            "cert": cert,
        })
    out = {
        "size7_total": len(all7),
        "extension_attempts": ext_attempts,
        "fail_perm_candidates": len(fail_candidates),
        "hit_labeled": len(hits),
        "hit_stats": dict(stats_greedy),
        "orbits_count": len(orbits),
        "orbits": orbit_recs,
        "elapsed_s": round(time.time() - t0, 1),
    }
    with open(os.path.join(HERE, "corte_5c_orbitas8.json"), "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito corte_5c_orbitas8.json", out["orbits_count"], [o["orbit_size_labeled"] for o in orbit_recs], flush=True)


if __name__ == "__main__":
    main()

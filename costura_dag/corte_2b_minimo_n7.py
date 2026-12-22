"""Corte 2b (cierre): falsador mixto minimo en n=7.

Resultados certificados:
 - Patron (2,1,1,1,1,0,0): 202788 familias intersecantes tau=3 con <=8
   aristas (2310 de 7 y 200478 de 8); ninguna con D>0.
 - Patron (1,1,1,1,1,1,0): todas las familias tau=3 con <=7 aristas
   (1080 de 6, 200457+70200 de 7) tienen transversal de tamano 6; D=0.
 - Existe testigo de 8 aristas en n=7 con cubrimiento optimo 0/1 unico
   v=(1,1,1,1,1,1,0): tau=3, tau_3=6, tau_box=7, D=1.
   (90 etiquetados, una sola orbita S7).
"""
from __future__ import annotations

import itertools
import json
import random
import time
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

N = 7
TRIPLES = [sum(1 << x for x in t) for t in itertools.combinations(range(N), 3)]
LE2 = [1 << v for v in range(N)] + [(1 << a) | (1 << b)
                                   for a, b in itertools.combinations(range(N), 2)]
ALLT = (1 << len(TRIPLES)) - 1
ALL2 = (1 << len(LE2)) - 1
PC = lambda x: bin(x).count("1")


def build_A(v):
    out = []
    for sz in (3, 4, 5, 6):
        for e in itertools.combinations(range(N), sz):
            if sum(v[x] for x in e) >= 3:
                out.append((sum(1 << x for x in e), e))
    return out


def prep(v):
    A = build_A(v)
    m = len(A)
    interT = [0] * m
    inter2 = [0] * m
    interEdge = [0] * m
    for i, (em, _) in enumerate(A):
        tmask = 0
        for ti, tm in enumerate(TRIPLES):
            if em & tm:
                tmask |= 1 << ti
        interT[i] = tmask
        ok2 = 0
        for p, pm in enumerate(LE2):
            if em & pm:
                ok2 |= 1 << p
        inter2[i] = ok2
        ee = 0
        for j, (fm, _) in enumerate(A):
            if i != j and em & fm:
                ee |= 1 << j
        interEdge[i] = ee
    disjEdges = []
    for P, pm in enumerate(LE2):
        mm = 0
        for i, (em, _) in enumerate(A):
            if not (em & pm):
                mm |= 1 << i
        disjEdges.append(mm)
    return A, interT, inter2, interEdge, disjEdges


def enum_covers(v, maxm):
    A, interT, inter2, interEdge, disjEdges = prep(v)
    m = len(A)
    fams = set()
    nodes = 0

    def rec(chosen, emask, avail, alive, candT):
        nonlocal nodes
        nodes += 1
        if candT == 0:
            return
        if alive == 0:
            fams.add(emask)
            return
        if chosen >= maxm:
            return
        bestC = 0
        bestn = 999
        a = alive
        while a:
            b = a & -a
            p = b.bit_length() - 1
            a ^= b
            C = avail & disjEdges[p]
            n = PC(C)
            if n < bestn:
                bestn = n
                bestC = C
                if n <= 1:
                    break
        if bestC == 0:
            return
        remaining = avail
        C = bestC
        while C:
            b = C & -C
            e = b.bit_length() - 1
            C ^= b
            remaining &= ~b
            rec(chosen + 1, emask | b, remaining & interEdge[e],
                alive & inter2[e], candT & interT[e])

    rec(0, 0, (1 << m) - 1, ALL2, ALLT)
    return A, fams, nodes


def extend_by_one(A, interT, interEdge, fams):
    out = set()
    allbits = (1 << len(A)) - 1
    for msk in fams:
        idxs = [i for i in range(len(A)) if (msk >> i) & 1]
        common = allbits
        candT = ALLT
        for i in idxs:
            common &= interEdge[i]
            candT &= interT[i]
        cand = common & ~msk
        x = cand
        while x:
            b = x & -x
            j = b.bit_length() - 1
            x ^= b
            if candT & interT[j]:
                out.add(msk | b)
    return out


def matrices_with_margin(v):
    opts = [list(itertools.combinations(range(N), ri)) for ri in v]
    colrem = list(v)
    mats = []

    def rec(i, cells):
        if i == N:
            mats.append(tuple(cells))
            return
        for cols in opts[i]:
            if all(colrem[j] > 0 for j in cols):
                for j in cols:
                    colrem[j] -= 1
                cells.extend((i, j) for j in cols)
                rec(i + 1, cells)
                del cells[-len(cols):]
                for j in cols:
                    colrem[j] += 1

    rec(0, [])
    return mats


def matrix_col_covers(mat):
    out = [0] * (1 << N)
    for em in range(1 << N):
        cm = 0
        for i, j in mat:
            if (em >> i) & 1:
                cm |= 1 << j
        out[em] = cm
    return out


def family_hit_by_matrix(edge_masks, mcols):
    for em in edge_masks:
        cm = mcols[em]
        for fm in edge_masks:
            if not (cm & fm):
                return False
    return True


def rect_cells(edge_masks):
    rects = [(e, f) for e in edge_masks for f in edge_masks]
    cells = []
    for i in range(N):
        for j in range(N):
            cm = 0
            for r, (e, f) in enumerate(rects):
                if (e >> i) & 1 and (f >> j) & 1:
                    cm |= 1 << r
            if cm:
                cells.append((i, j, cm))
    return rects, cells


def has6_greedy(edge_masks, tries=60, rng=None):
    rects, cells = rect_cells(edge_masks)
    allr = (1 << len(rects)) - 1
    if rng is None:
        rng = random.Random(7)
    for t in range(tries):
        cov = 0
        for _ in range(6):
            if cov == allr:
                return True
            bestn = -1
            best = []
            for (i, j, cm) in cells:
                n = PC(cm & ~cov)
                if n > bestn:
                    bestn = n
                    best = [(i, j, cm)]
                elif n == bestn and t > 0:
                    best.append((i, j, cm))
            if bestn <= 0:
                break
            ch = best[0] if t == 0 else rng.choice(best)
            cov |= ch[2]
        if cov == allr:
            return True
    return False


def has6_exact(edge_masks):
    rects, cells = rect_cells(edge_masks)
    R = len(rects)
    allr = (1 << R) - 1
    cell_cov = [cm for _, _, cm in cells]
    rect_idx = [[] for _ in range(R)]
    for idx, cm in enumerate(cell_cov):
        x = cm
        while x:
            b = x & -x
            r = b.bit_length() - 1
            x ^= b
            rect_idx[r].append(idx)
    memo = set()

    def dfs(cov, k):
        if cov == allr:
            return True
        if k == 0:
            return False
        key = (cov, k)
        if key in memo:
            return False
        unc = allr ^ cov
        bestr = -1
        bestn = 10 ** 9
        x = unc
        while x:
            b = x & -x
            r = b.bit_length() - 1
            x ^= b
            if len(rect_idx[r]) < bestn:
                bestn = len(rect_idx[r])
                bestr = r
        for ci in rect_idx[bestr]:
            if dfs(cov | cell_cov[ci], k - 1):
                return True
        memo.add(key)
        return False

    return dfs(0, 6)


def perm_cache_setup():
    support = [0, 1, 2, 3, 4, 5]
    triple_list = list(itertools.combinations(support, 3))
    tidx = {t: i for i, t in enumerate(triple_list)}
    okmask = []
    for perm in itertools.permutations(support):
        p = [0] * N
        for k, s in enumerate(support):
            p[s] = perm[k]
        rows = []
        for A3 in triple_list:
            img = {p[x] for x in A3}
            m = 0
            for bi, B in enumerate(triple_list):
                if img & set(B):
                    m |= 1 << bi
            rows.append(m)
        okmask.append(rows)
    cache = {}

    def has_perm(a3):
        res = cache.get(a3)
        if res is not None:
            return res
        for rows in okmask:
            x = a3
            ok = True
            while x:
                b = x & -x
                i = b.bit_length() - 1
                x ^= b
                if a3 & ~rows[i]:
                    ok = False
                    break
            if ok:
                cache[a3] = True
                return True
        cache[a3] = False
        return False

    return tidx, has_perm, cache


def exact_stats_cert(E, n=7):
    E = [tuple(sorted(e)) for e in E]

    def tau_h(E):
        for r in range(1, n + 1):
            for T in itertools.combinations(range(n), r):
                Ts = set(T)
                if all(Ts & set(e) for e in E):
                    return r
        return n

    t = tau_h(E)
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for x in e:
            A[i, x] = 1
    r1 = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
              constraints=LinearConstraint(A, t, np.inf))
    tt = int(round(r1.fun))
    V = [(i, j) for i in range(n) for j in range(n)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(n * n)
            for i in e:
                for j in f:
                    row[idx[(i, j)]] = 1
            rows.append(row)
    r2 = milp(c=np.ones(n * n), integrality=np.ones(n * n),
              bounds=Bounds(0, 1),
              constraints=LinearConstraint(np.array(rows), 1, np.inf))
    tb = int(round(r2.fun))
    # optimal covers (enumerate sums until first)
    opt_vec = None
    for s in range(1, 8):
        cvs = []

        def rec(i, rem, cur):
            if i == n:
                if rem == 0:
                    vv = tuple(cur)
                    if all(sum(vv[x] for x in e) >= t for e in E):
                        cvs.append(vv)
                return
            for z in range(rem + 1):
                cur.append(z)
                rec(i + 1, rem - z, cur)
                cur.pop()

        rec(0, s, [])
        if cvs:
            opt_vec = {"sum": s, "count": len(cvs), "examples": cvs[:10]}
            break
    return {"E": E, "t": t, "tau_t": tt, "tau_box": tb, "D": tb - tt,
            "optimal_covers": opt_vec}


def main():
    out = {}
    rng = random.Random(20261218)

    # ---- patron (2,1,1,1,1,0,0): exhaustivo <=8 ----
    v1 = (2, 1, 1, 1, 1, 0, 0)
    t0 = time.time()
    A, famsall, nodes = enum_covers(v1, 8)
    sizes_rec = Counter(PC(m) for m in famsall)
    fams7 = {m for m in famsall if PC(m) == 7}
    A1, interT1, inter2_1, interEdge1, disj1 = prep(v1)
    ext = extend_by_one(A1, interT1, interEdge1, fams7)
    allfams = famsall | ext
    emA = [em for em, _ in A]
    mats = matrices_with_margin(v1)
    matcols = [matrix_col_covers(m) for m in mats]
    hard = []
    for msk in allfams:
        idxs = [i for i in range(len(A)) if (msk >> i) & 1]
        ems = [emA[i] for i in idxs]
        if not any(family_hit_by_matrix(ems, mc) for mc in matcols):
            hard.append(msk)
    hits = []
    hard_stats = Counter()
    for msk in hard:
        idxs = [i for i in range(len(A)) if (msk >> i) & 1]
        ems = [emA[i] for i in idxs]
        ok = has6_greedy(ems, 60, rng)
        method = "greedy"
        if not ok:
            ok = has6_exact(ems)
            method = "exact"
        hard_stats[method] += 1
        if not ok:
            hits.append([tuple(sorted(A[i][1])) for i in idxs])
    pat1 = {
        "A_size": len(A), "nodes": nodes,
        "sizes_rec": dict(sorted(sizes_rec.items())),
        "ext8": len(ext), "total_families": len(allfams),
        "matrices_v": len(mats), "hard_fail_v_matrices": len(hard),
        "hard_verified": dict(hard_stats),
        "num_hits": len(hits), "hits": hits[:5],
        "elapsed_s": round(time.time() - t0, 1),
    }
    print("pattern 2,1^4:", pat1, flush=True)
    out["patron_2_1x4_0_0"] = pat1

    # ---- patron (1,1,1,1,1,1,0): exhaustivo <=7 + testigo de 8 ----
    v2 = (1, 1, 1, 1, 1, 1, 0)
    t1 = time.time()
    A2, fams67, nodes2 = enum_covers(v2, 7)
    sizes67 = Counter(PC(m) for m in fams67)
    fams6 = {m for m in fams67 if PC(m) == 6}
    A2, interT2, inter2_2, interEdge2, disj2 = prep(v2)
    ext7 = extend_by_one(A2, interT2, interEdge2, fams6)
    all7 = fams67 | ext7
    tidx, has_perm, pcache = perm_cache_setup()
    support = [0, 1, 2, 3, 4, 5]
    support_set = set(support)
    idx3 = []
    for em, e in A2:
        part = tuple(sorted(x for x in e if x in support_set))
        idx3.append(1 << tidx[part] if len(part) == 3 else 0)
    emA2 = [em for em, _ in A2]
    fail7 = []
    for msk in all7:
        a3 = 0
        x = msk
        while x:
            b = x & -x
            i = b.bit_length() - 1
            x ^= b
            a3 |= idx3[i]
        if not has_perm(a3):
            fail7.append(msk)
    hits7 = []
    for msk in fail7:
        idxs = [i for i in range(len(A2)) if (msk >> i) & 1]
        ems = [emA2[i] for i in idxs]
        ok = has6_greedy(ems, 120, rng) or has6_exact(ems)
        if not ok:
            hits7.append([tuple(sorted(A2[i][1])) for i in idxs])
    pat2 = {
        "A_size": len(A2), "nodes": nodes2,
        "sizes_rec_le7": dict(sorted(sizes67.items())),
        "ext7_from_size6": len(ext7), "total_le7": len(all7),
        "perm_cache_size": len(pcache),
        "perm_fail_le7": len(fail7), "num_hits_le7": len(hits7),
        "elapsed_s": round(time.time() - t1, 1),
    }
    print("pattern 1^6 <=7:", pat2, flush=True)
    out["patron_1x6_0_le7"] = pat2

    # ---- testigo de 8 aristas (representante canonico) ----
    E8 = [(0, 1, 2), (0, 1, 3), (0, 1, 4, 5), (0, 1, 4, 6),
          (0, 5, 6), (1, 5, 6), (2, 3, 4, 5), (2, 3, 4, 6)]
    cert8 = exact_stats_cert(E8, 7)
    print("testigo 8 aristas:", cert8, flush=True)
    out["testigo_8_aristas_n7"] = cert8

    with open("corte_2b_minimo_n7.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

"""Corte 2a: 4-uniformes en n=7 (y subfamilia minima).

v=(2,1,1,1,1,0,0), A(v)=todos los 4-sets con peso >=3 (29 aristas).
Automaticamente intersecante (4+4>7), tau=3, tau_3=6, tau_box=7 -> D=1.
Chequeo rapido exacto de tau_box via marginales:
todo transversal de tamano k induce r,c que son t-cubrimientos de suma k;
se enumeran los cubrimientos de suma k y las matrices 0/1 compatibles.
"""
from __future__ import annotations

import itertools
import json
import random
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

N = 7


def tau_h(E):
    Es = [set(e) for e in E]
    for r in range(1, N + 1):
        for T in itertools.combinations(range(N), r):
            Ts = set(T)
            if all(Ts & e for e in Es):
                return r
    return N


def cover_vectors(E, t, k):
    out = []

    def rec(i, rem, cur):
        if i == N:
            if rem == 0:
                v = tuple(cur)
                if all(sum(v[x] for x in e) >= t for e in E):
                    out.append(v)
            return
        for x in range(rem + 1):
            cur.append(x)
            rec(i + 1, rem - x, cur)
            cur.pop()

    rec(0, k, [])
    return out


_RECT_CACHE = {}


def rects_for(E):
    key = tuple(E)
    if key in _RECT_CACHE:
        return _RECT_CACHE[key]
    rects = []
    for e in E:
        for f in E:
            mask = 0
            for i in e:
                for j in f:
                    mask |= 1 << (i * N + j)
            rects.append(mask)
    _RECT_CACHE[key] = rects
    return rects


def matrix_exists(E, r, c, rects):
    opts = [list(itertools.combinations(range(N), ri)) for ri in r]
    colrem = list(c)
    found = [False]

    def dfs(i, mask):
        if found[0]:
            return
        if i == N:
            for rm in rects:
                if not (mask & rm):
                    return
            found[0] = True
            return
        for cols in opts[i]:
            ok = True
            for j in cols:
                if colrem[j] <= 0:
                    ok = False
                    break
            if not ok:
                continue
            for j in cols:
                colrem[j] -= 1
            nm = mask
            for j in cols:
                nm |= 1 << (i * N + j)
            dfs(i + 1, nm)
            for j in cols:
                colrem[j] += 1
            if found[0]:
                return

    dfs(0, 0)
    return found[0]


def fast_eval(E):
    """Devuelve (t, tt, known_tb_gt_tt). Si none transversal de tamano tt
    entonces tau_box > tt; ademas tau_box <= N por diagonal."""
    E = sorted(set(tuple(sorted(e)) for e in E))
    for i, e in enumerate(E):
        for f in E[i + 1:]:
            if not (set(e) & set(f)):
                return None
    t = tau_h(E)
    rects = rects_for(E)
    for k in range(t, N + 1):
        cvs = cover_vectors(E, t, k)
        if not cvs:
            continue
        for r in cvs:
            for c in cvs:
                if matrix_exists(E, r, c, rects):
                    return {"E": E, "m": len(E), "t": t, "tt": k, "tb_le": k,
                            "D_pos": False}
        # no transversal de tamano k -> tau_box > k
        return {"E": E, "m": len(E), "t": t, "tt": k, "tb_gt": k,
                "D_pos": True}
    return None


def tau_fib(E, t):
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    r = milp(c=np.ones(N), integrality=np.ones(N), bounds=Bounds(0, t),
             constraints=LinearConstraint(A, t, np.inf))
    assert r.success
    return int(round(r.fun))


def tau_box_exact(E):
    """ILP exacto (solo para certificar el testigo final)."""
    V = [(i, j) for i in range(N) for j in range(N)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(N * N)
            for i in e:
                for j in f:
                    row[idx[(i, j)]] = 1
            rows.append(row)
    r = milp(c=np.ones(N * N), integrality=np.ones(N * N),
             bounds=Bounds(0, 1),
             constraints=LinearConstraint(np.array(rows), 1, np.inf))
    assert r.success
    return int(round(r.fun))


def main():
    t0 = time.time()
    v = (2, 1, 1, 1, 1, 0, 0)
    A_all = [e for e in itertools.combinations(range(N), 4)
             if sum(v[x] for x in e) >= 3]
    base = fast_eval(A_all)
    print("A(v) base:", {k: base[k] for k in ("m", "t", "tt", "D_pos")},
          "elapsed", round(time.time() - t0, 2), flush=True)
    assert base["D_pos"]

    best = base
    rng = random.Random(20261218)
    for attempt in range(4):
        E = list(best["E"])
        changed = True
        while changed:
            changed = False
            order = list(range(len(E)))
            rng.shuffle(order)
            for idx in order:
                cand = E[:idx] + E[idx + 1:]
                r = fast_eval(cand)
                if r is not None and r["D_pos"]:
                    E = r["E"]
                    best = r
                    changed = True
                    print(f"  attempt {attempt}: reducido a m={best['m']} t={best['t']} tt={best['tt']}",
                          flush=True)
                    break
        print(f" attempt {attempt} final m={best['m']} elapsed={time.time()-t0:.1f}s",
              flush=True)

    E = best["E"]
    t = tau_h(E)
    tt = tau_fib(E, t)
    tb = tau_box_exact(E)
    cert = {"E": E, "m": len(E), "t": t, "tt": tt, "tb": tb, "D": tb - tt}
    print("CERT 4u n7:", cert, flush=True)
    out = {"base_A_v": {"E": A_all, "m": len(A_all), "t": 3, "tt": 6, "tb": 7, "D": 1},
           "minimal_4u": cert}
    with open("corte_2a_4uniforme_n7.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

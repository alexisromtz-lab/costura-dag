#!/usr/bin/env python3
"""Corte 33d: biclique maximo en Z_8=PG(2,8) y Z_9=PG(2,9) con particion de simetria.

Ruptura: para s >= 11 (q=8) o s >= 11 (q=9) todo S de tamano s contiene una terna
colineal; fijamos 3 puntos colineales p1,p2,p3 y un punto exterior p4.
"""
import itertools, json, math, os, sys, time
from datetime import datetime
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------- GF(8) ----------
def mul8(a, b):
    r = 0
    for i in range(3):
        if (b >> i) & 1:
            r ^= (a << i)
    for k in (4, 3):
        if (r >> k) & 1:
            r ^= (1 << k)
            r ^= (1 << (k - 3))
            r ^= (1 << (k - 2))
    return r & 7

def add8(a, b): return a ^ b
def inv8(a):
    assert a != 0
    r = 1
    for _ in range(6):
        r = mul8(r, a)
    return r

# ---------- GF(9) as pairs (a,b), x^2=2 ----------
def add9(x, y): return ((x[0]+y[0]) % 3, (x[1]+y[1]) % 3)
def mul9(x, y):
    a, b = x; c, d = y
    return ((a*c + 2*b*d) % 3, (a*d + b*c) % 3)
def inv9(x):
    a, b = x
    n = (a*a + b*b) % 3
    assert n != 0
    iv = 1 if n == 1 else 2
    return ((a*iv) % 3, (-b*iv) % 3)
ZERO9 = (0, 0); ONE9 = (1, 0)

def build_pg(q):
    if q == 8:
        elems = list(range(8))
        add = add8; mul = mul8; inv = inv8; zero = 0; one = 1
    elif q == 9:
        elems = [(a, b) for a in range(3) for b in range(3)]
        add = add9; mul = mul9; inv = inv9; zero = ZERO9; one = ONE9
    else:
        raise ValueError(q)
    def norm(v):
        for x in v:
            if x != zero:
                ix = inv(x)
                return tuple(mul(ix, y) for y in v)
        return None
    pts = sorted({norm((x, y, z)) for x in elems for y in elems for z in elems
                  if (x, y, z) != (zero, zero, zero)})
    lns = pts[:]
    v = len(pts)
    assert v == q*q + q + 1, (q, v)
    inc = set()
    for pi, p in enumerate(pts):
        for li, l in enumerate(lns):
            s = zero
            for k in range(3):
                s = add(s, mul(p[k], l[k]))
            if s == zero:
                inc.add((pi, li))
    assert len(inc) == v*(q+1), (len(inc), v*(q+1))
    return pts, lns, inc, (add, mul, inv, zero, one)

def idx_of(pts, vec):
    return pts.index(vec)

def find_fixed(q, pts, lns, inc):
    # p1=(1,0,0), p2=(0,1,0), p3=(1,1,0), p4=(0,0,1) en el campo
    def vec(c0, c1, c2):
        if q == 8:
            return tuple(norm8((c0, c1, c2)))
        else:
            return None
    if q == 8:
        # normalizacion
        def nrm(v):
            for x in v:
                if x: iv = inv8(x); return tuple(mul8(iv, y) for y in v)
        p1 = nrm((1, 0, 0)); p2 = nrm((0, 1, 0)); p3 = nrm((1, 1, 0)); p4 = nrm((0, 0, 1))
    else:
        def nrm(v):
            for x in v:
                if x != ZERO9:
                    iv = inv9(x); return tuple(mul9(iv, y) for y in v)
        p1 = nrm((ONE9, ZERO9, ZERO9)); p2 = nrm((ZERO9, ONE9, ZERO9))
        p3 = nrm((ONE9, ONE9, ZERO9)); p4 = nrm((ZERO9, ZERO9, ONE9))
    return [idx_of(pts, p1), idx_of(pts, p2), idx_of(pts, p3), idx_of(pts, p4)]

def norm8(v):
    for x in v:
        if x: iv = inv8(x); return tuple(mul8(iv, y) for y in v)
    return None

def biclique_sat(q, s, tl=None):
    pts, lns, inc, _ = build_pg(q)
    v = len(pts)
    fix = find_fixed(q, pts, lns, inc)
    fixset = set(fix)
    forb_lines = set(li for (pi, li) in inc if pi in fixset)
    rem_pts = [i for i in range(v) if i not in fixset]
    rem_lns = [li for li in range(v) if li not in forb_lines]
    xp_idx = {p: k+1 for k, p in enumerate(rem_pts)}
    yl_idx = {l: 1 + len(rem_pts) + k for k, l in enumerate(rem_lns)}
    nv0 = 1 + len(rem_pts) + len(rem_lns)
    clauses = []
    # sin incidencias entre rem_pts y rem_lns
    for p in rem_pts:
        for l in rem_lns:
            if (p, l) in inc:
                clauses.append([-xp_idx[p], -yl_idx[l]])
    nextvar = nv0 + 1
    # sum x = s - 4
    enc = CardEnc.equals(lits=[xp_idx[p] for p in rem_pts], bound=s-4,
                         top_id=nextvar-1, encoding=EncType.seqcounter)
    nextvar = enc.nv + 1; clauses.extend(enc.clauses)
    # sum y = s
    enc = CardEnc.equals(lits=[yl_idx[l] for l in rem_lns], bound=s,
                         top_id=nextvar-1, encoding=EncType.seqcounter)
    nextvar = enc.nv + 1; clauses.extend(enc.clauses)
    with Solver(name='glucose42') as sol:
        for c in clauses:
            sol.add_clause(c)
        ts = time.time()
        sat = sol.solve()
        dt = round(time.time()-ts, 2)
        out = {'q': q, 's': s, 'sat': bool(sat), 'solve_s': dt,
               'rem_pts': len(rem_pts), 'rem_lns': len(rem_lns),
               'fixed_points': fix, 'forbidden_lines': sorted(forb_lines),
               'vars': nextvar-1, 'clauses': len(clauses)}
        if sat:
            model = set(l for l in sol.get_model() if l > 0)
            S = list(fix) + [p for p in rem_pts if xp_idx[p] in model]
            T = [l for l in rem_lns if yl_idx[l] in model]
            assert len(S) == s and len(T) == s
            ok = all((p, l) not in inc for p in S for l in T)
            out.update({'S': S, 'T': T, 'verified': ok})
        return out

if __name__ == '__main__':
    q = int(sys.argv[1])
    slist = [int(x) for x in sys.argv[2].split(',')]
    results = []
    for s in slist:
        r = biclique_sat(q, s)
        print(json.dumps({k: v for k, v in r.items() if k not in ('S','T','forbidden_lines')}, ensure_ascii=False), flush=True)
        if r['sat']:
            print('S', r['S']); print('T', r['T']); print('verified', r['verified'])
        results.append(r)
        with open(os.path.join(HERE, f'corte_33d_Z{q}.json'), 'w') as f:
            json.dump(results, f, indent=1, ensure_ascii=False)

#!/usr/bin/env python3
"""Corte 33e: CP-SAT para Z_9 s=20, rama m=4 (distribuciones C,D,E).

Fija p1,p2,p3 colineales en L0 y p4 off L0 (estabilizador trivial). Deja libre
el cuarto punto de L0 (PGL(2,9) es 3-transitivo), impone que L0 sea una
4-secante y las cardinalidades exactas n_i de la distribucion elegida.
"""
import json, os, sys, time
from ortools.sat.python import cp_model
import corte_33d_z8_z9_particion as z

HERE = os.path.dirname(os.path.abspath(__file__))
pts, lns, inc, _ = z.build_pg(9)
def nrm(v):
    for q in v:
        if q != z.ZERO9:
            return tuple(z.mul9(z.inv9(q), y) for y in v)
p1 = pts.index(nrm((z.ONE9, z.ZERO9, z.ZERO9)))
p2 = pts.index(nrm((z.ZERO9, z.ONE9, z.ZERO9)))
p3 = pts.index(nrm((z.ONE9, z.ONE9, z.ZERO9)))
p4 = pts.index(nrm((z.ZERO9, z.ZERO9, z.ONE9)))
line_pts = [[pp for pp in range(91) if (pp, ll) in inc] for ll in range(91)]
L0 = next(ll for ll in range(91) if p1 in line_pts[ll] and p2 in line_pts[ll] and p3 in line_pts[ll])
DISTS = {
    'C': [20, 2, 10, 58, 1],
    'D': [20, 1, 13, 55, 2],
    'E': [20, 0, 16, 52, 3],
}


def solve(nombre, tl=600, qidx=None):
    ns = DISTS[nombre]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f'x{i}') for i in range(91)]
    w = [[m.NewBoolVar(f'w{l}_{k}') for k in range(5)] for l in range(91)]
    for pp in [p1, p2, p3, p4]:
        m.Add(x[pp] == 1)
    for ll in range(91):
        m.Add(sum(w[ll]) == 1)
        m.Add(sum(x[pp] for pp in line_pts[ll]) == sum(k * w[ll][k] for k in range(5)))
    for k in range(5):
        m.Add(sum(w[ll][k] for ll in range(91)) == ns[k])
    m.Add(w[L0][4] == 1)
    if qidx is not None:
        resto = [pp for pp in line_pts[L0] if pp not in (p1, p2, p3)]
        q = resto[qidx]
        m.Add(x[q] == 1)
        for pp in resto:
            if pp != q:
                m.Add(x[pp] == 0)
    m.Add(sum(x) == 20)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tl
    s.parameters.num_search_workers = 1
    t0 = time.time()
    st = s.Solve(m)
    out = {'dist': nombre, 'ns': ns, 'status': s.StatusName(st),
           'time_s': round(time.time() - t0, 2)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        S = [i for i in range(91) if s.Value(x[i])]
        cnt = [sum(1 for pp in S if (pp, ll) in inc) for ll in range(91)]
        out.update({'S': S, 'T': [ll for ll in range(91) if cnt[ll] == 0],
                    'verified': len(S) == 20 and cnt.count(0) >= 20,
                    'dist_obs': {i: cnt.count(i) for i in range(11) if cnt.count(i)}})
    out['qidx'] = qidx
    print(json.dumps(out, ensure_ascii=False), flush=True)
    suf = f'_{nombre}' + ('' if qidx is None else f'_q{qidx}')
    with open(os.path.join(HERE, f'corte_33e_z9_s20_cpsat_m4{suf}.json'), 'w') as f:
        json.dump(out, f, indent=1)


if __name__ == '__main__':
    solve(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 600,
          int(sys.argv[3]) if len(sys.argv) > 3 else None)

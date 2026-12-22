#!/usr/bin/env python3
"""Corte 33e: CP-SAT compacto para Z_9 s=20, ramas m=4 C/D/E.

Usa z_l = recta disjunta (sum z = 20) y u_l = recta 4-secante (sum u = n4),
con sum x = 20 y <=4 por recta. Fija p1,p2,p3 en L0 y p4 off L0; L0 es
4-secante. Para C/D/E las ecuaciones de diseno determinan la distribucion.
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
N4 = {'C': 1, 'D': 2, 'E': 3}


def solve(nombre, tl=900):
    n4 = N4[nombre]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f'x{i}') for i in range(91)]
    u = [m.NewBoolVar(f'u{i}') for i in range(91)]
    zz = [m.NewBoolVar(f'z{i}') for i in range(91)]
    for pp in [p1, p2, p3, p4]:
        m.Add(x[pp] == 1)
    m.Add(u[L0] == 1)
    for ll in range(91):
        s = sum(x[pp] for pp in line_pts[ll])
        m.Add(s <= 4)
        m.Add(s <= 3 + u[ll])
        m.Add(s >= 4 * u[ll])
        for pp in line_pts[ll]:
            m.Add(x[pp] + zz[ll] <= 1)
    m.Add(sum(x) == 20)
    m.Add(sum(u) == n4)
    m.Add(sum(zz) == 20)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tl
    s.parameters.num_search_workers = 1
    t0 = time.time()
    st = s.Solve(m)
    out = {'dist': nombre, 'n4': n4, 'status': s.StatusName(st),
           'time_s': round(time.time() - t0, 2)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        S = [i for i in range(91) if s.Value(x[i])]
        cnt = [sum(1 for pp in S if (pp, ll) in inc) for ll in range(91)]
        out.update({'S': S, 'T': [ll for ll in range(91) if cnt[ll] == 0],
                    'verified': len(S) == 20 and cnt.count(0) >= 20,
                    'dist_obs': {i: cnt.count(i) for i in range(11) if cnt.count(i)}})
    print(json.dumps(out, ensure_ascii=False), flush=True)
    with open(os.path.join(HERE, f'corte_33e_z9_s20_u_{nombre}.json'), 'w') as f:
        json.dump(out, f, indent=1)


if __name__ == '__main__':
    solve(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 900)

#!/usr/bin/env python3
"""Corte 33f-opt: prueba de optimalidad de Paley 43 en t=4,5,6,7.

t=4: CP-SAT minimizacion (OPTIMAL=11).
t=5,6,7:
  - no binario: HiGHS MILP min sum x con x0>=2 -> 13,15,17 (rotacion ciclica);
  - binario: CP-SAT factibilidad con x0=0 y sum x <= tau-1 -> INFEASIBLE.
"""
import json, os, subprocess, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix, vstack
from ortools.sat.python import cp_model

HERE = os.path.dirname(os.path.abspath(__file__))
p = 43
D = sorted(x for x in range(1, p) if pow(x, (p - 1) // 2, p) == 1)
blocks = [frozenset((g + d) % p for d in D) for g in range(p)]
S = {}
for i in range(1, p):
    row = np.zeros(p); row[0] = 1; row[i] = -1; S[i] = row
N = np.array([[1 if j in B else 0 for j in range(p)] for B in blocks], float)
Nsp = csr_matrix(N)


def t4_min(tl=180):
    m = cp_model.CpModel(); x = [m.NewIntVar(0, 4, f'x{i}') for i in range(p)]
    for B in blocks: m.Add(sum(x[j] for j in B) >= 4)
    m.Add(x[0] == 0)
    m.Minimize(sum(x))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl
    s.parameters.num_search_workers = 1
    t0 = time.time(); st = s.Solve(m)
    out = {'t': 4, 'metodo': 'CP-SAT minimizacion', 'status': s.StatusName(st),
           'time_s': round(time.time() - t0, 2)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        xv = [s.Value(v) for v in x]
        out.update({'tau': sum(xv), 'x': xv,
                    'verified': all(sum(xv[j] for j in B) >= 4 for B in blocks)})
    return out


def nonbin_min(t, tl=120):
    row = np.zeros((1, p)); row[0, 0] = 1
    A = vstack([Nsp, csr_matrix(row)])
    lb = np.concatenate([np.full(p, float(t)), [2.0]])
    ub = np.full(p + 1, np.inf)
    t0 = time.time()
    res = milp(c=np.ones(p), integrality=np.ones(p), bounds=Bounds(0, float(t)),
               constraints=LinearConstraint(A, lb, ub),
               options={'time_limit': tl, 'mip_rel_gap': 0.0})
    out = {'t': t, 'metodo': 'HiGHS min con x0>=2', 'status': int(res.status),
           'time_s': round(time.time() - t0, 2)}
    if res.status == 0 and res.x is not None:
        out['min'] = int(round(float(res.fun)))
    return out


def bin_feas(t, cota, tl=180):
    m = cp_model.CpModel(); x = [m.NewBoolVar(f'x{i}') for i in range(p)]
    for B in blocks: m.Add(sum(x[j] for j in B) >= t)
    m.Add(x[0] == 0); m.Add(sum(x) <= cota)
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl
    s.parameters.num_search_workers = 1
    t0 = time.time(); st = s.Solve(m)
    out = {'t': t, 'metodo': 'CP-SAT binario factibilidad', 'cota': cota,
           'status': s.StatusName(st), 'time_s': round(time.time() - t0, 2)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        out['x'] = [s.Value(v) for v in x]
    return out


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'all':
        jobs = [(['t4'], t4_min), (['nonbin', '5'], lambda: nonbin_min(5)),
                (['nonbin', '6'], lambda: nonbin_min(6)), (['nonbin', '7'], lambda: nonbin_min(7)),
                (['bin', '5', '12'], lambda: bin_feas(5, 12)),
                (['bin', '6', '14'], lambda: bin_feas(6, 14)),
                (['bin', '7', '16'], lambda: bin_feas(7, 16))]
        procs = []
        for args, fn in jobs:
            if sys.argv[0].endswith('.py'):
                procs.append(subprocess.Popen([sys.executable, __file__] + args,
                                              stdout=subprocess.PIPE, text=True))
        outs = [json.loads(pr.communicate()[0]) for pr in procs]
        with open(os.path.join(HERE, 'corte_33f_optimalidad_t4_7_repro.json'), 'w') as f:
            json.dump(outs, f, indent=1)
        print(json.dumps(outs, ensure_ascii=False))
    elif sys.argv[1] == 't4':
        print(json.dumps(t4_min()))
    elif sys.argv[1] == 'nonbin':
        print(json.dumps(nonbin_min(int(sys.argv[2]))))
    elif sys.argv[1] == 'bin':
        print(json.dumps(bin_feas(int(sys.argv[2]), int(sys.argv[3]))))

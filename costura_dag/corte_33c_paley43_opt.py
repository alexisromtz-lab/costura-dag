#!/usr/bin/env python3
"""Corte 33c-opt: prueba si existe solucion Paley 43 con sum x <= U-1 (t dado).

Si UNSAT, el testigo de valor U es optimo. Ruptura ciclica: x0=0 (valida
cuando U < p, porque cualquier solucion mejor tiene algun cero) y x0<=xi.
"""
import json, sys, time
from ortools.sat.python import cp_model

p = 43
D = sorted(x for x in range(1, p) if pow(x, (p - 1) // 2, p) == 1)
blocks = [frozenset((g + d) % p for d in D) for g in range(p)]


def probar(t, cota, tl):
    m = cp_model.CpModel()
    x = [m.NewIntVar(0, t, f'x{i}') for i in range(p)]
    for B in blocks:
        m.Add(sum(x[j] for j in B) >= t)
    m.Add(x[0] == 0)
    for i in range(1, p):
        m.Add(x[0] <= x[i])
    m.Add(sum(x) <= cota)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tl
    s.parameters.num_search_workers = 1
    t0 = time.time()
    st = s.Solve(m)
    out = {'t': t, 'cota': cota, 'status': s.StatusName(st),
           'time_s': round(time.time() - t0, 2)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        xv = [s.Value(v) for v in x]
        out.update({'sum': sum(xv), 'x': xv,
                    'verified': all(sum(xv[j] for j in B) >= t for B in blocks)})
    print(json.dumps(out, ensure_ascii=False), flush=True)


if __name__ == '__main__':
    probar(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]))

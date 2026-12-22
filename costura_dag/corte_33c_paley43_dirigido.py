#!/usr/bin/env python3
"""Corte 33c: Paley 2-(43,21,10) dirigido al falsador de H33b.

Mide:
  - t=11 (lambda+1), t=12 (lambda+2), t=19,18,17 (j=2,3,4), t=22 (k+1), t=1;
  - complemento binario y=1-x con A y <= j para t=k-j (cota rapida binaria);
  - MILP entero general (x in Z>=0) para separar H_BINARIO_PALEY;
  - comparacion tau_22 vs tau_1+43.
"""
import itertools, json, os, sys, time
from datetime import datetime
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
t0 = time.time()
p = 43; k = 21; lam = (p - 3)//4
D = sorted(x for x in range(1, p) if pow(x, (p-1)//2, p) == 1)
assert len(D) == k and lam == 10
cnt = {d: 0 for d in range(1, p)}
for a in D:
    for b in D:
        if a != b:
            cnt[(a-b) % p] += 1
assert all(x == lam for x in cnt.values()), cnt
blocks = [frozenset((g+d) % p for d in D) for g in range(p)]
N = np.array([[1 if j in B else 0 for j in range(p)] for B in blocks], float)
assert len(set(blocks)) == p and set(N.sum(axis=1).astype(int)) == {k}
for a, b in itertools.combinations(range(p), 2):
    assert int((N[a]*N[b]).sum()) == lam
Nsp = csr_matrix(N)
# ruptura de simetria ciclica: x0 <= xi
S = []
for i in range(1, p):
    row = np.zeros(p); row[0] = 1; row[i] = -1; S.append(row)
Asp = csr_matrix(np.array(S))


def solve_int(t, tl=120):
    tt = time.time()
    A = __import__('scipy.sparse', fromlist=['vstack']).vstack([Nsp, Asp])
    lb = np.concatenate([np.full(p, float(t)), np.full(p-1, -np.inf)])
    ub = np.concatenate([np.full(p, np.inf), np.zeros(p-1)])
    res = milp(c=np.ones(p), integrality=np.ones(p),
               bounds=Bounds(0, float(t)),
               constraints=LinearConstraint(A, lb=lb, ub=ub),
               options={'time_limit': tl, 'mip_rel_gap': 0.0})
    dt = round(time.time()-tt, 1)
    out = {'t': t, 'status': int(res.status), 'time_s': dt}
    if res.status == 0 and res.x is not None:
        xv = np.round(res.x).astype(int).tolist()
        val = int(sum(xv))
        ok = all(int((N[g]*np.array(xv)).sum()) >= t for g in range(p))
        out.update({'tau': val, 'x': xv, 'verified': ok,
                    'valores': sorted(set(xv))})
    else:
        out['mensaje'] = str(res.message)
    return out


def solve_bin_complement(j, tl=120):
    """max sum y, y binaria, A y <= j  -> tau_bin(k-j) = p - max sum y."""
    tt = time.time()
    A = Nsp
    lb = np.full(p, -np.inf)
    ub = np.full(p, float(j))
    res = milp(c=-np.ones(p), integrality=np.ones(p),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, lb=lb, ub=ub),
               options={'time_limit': tl, 'mip_rel_gap': 0.0})
    dt = round(time.time()-tt, 1)
    out = {'j': j, 't': k-j, 'status': int(res.status), 'time_s': dt}
    if res.status == 0 and res.x is not None:
        yv = np.round(res.x).astype(int).tolist()
        maxy = int(sum(yv))
        ok = all(int((N[g]*np.array(yv)).sum()) <= j for g in range(p))
        xv = [1-y for y in yv]
        out.update({'alpha_j': maxy, 'tau_bin': p-maxy,
                    'x': xv, 'verified': ok})
    else:
        out['mensaje'] = str(res.message)
    return out


if __name__ == '__main__':
    tl = int(sys.argv[1]) if len(sys.argv) > 1 else 120
    which = sys.argv[2].split(',') if len(sys.argv) > 2 else ['1','11','12','17','18','19','22']
    results = {}
    outpath = os.path.join(HERE, 'corte_33c_paley43_dirigido.json')
    if os.path.exists(outpath):
        try:
            results.update(json.load(open(outpath)).get('resultados', {}))
        except Exception:
            pass
    for key in which:
        if key.startswith('bin'):
            j = int(key[3:])
            r = solve_bin_complement(j, tl)
        else:
            t = int(key)
            r = solve_int(t, tl)
        results[key] = r
        print(key, json.dumps(r, ensure_ascii=False)[:400], flush=True)
        with open(outpath, 'w') as f:
            json.dump({'corte': '33c', 'fecha': datetime.now().isoformat(timespec='seconds'),
                       'diseno': {'p': p, 'k': k, 'lambda': lam, 'residuos_cuadraticos': D},
                       'resultados': results, 'tiempo_total_s': round(time.time()-t0, 1)},
                      f, indent=1, ensure_ascii=False)
    print('done', round(time.time()-t0, 1))

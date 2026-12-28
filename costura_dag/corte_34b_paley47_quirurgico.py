#!/usr/bin/env python3
"""Corte 34b: test quirurgico de la ley de g_t en Paley 2-(47,23,11).

Diseno de Paley: p=47, k=(p-1)/2=23, lambda=(p-3)/4=11; bloques = traslados
de los residuos cuadraticos D modulo 47.

tau_t = min { sum_j x_j : x_j in Z>=0, sum_{j in B} x_j >= t para todo bloque B }
g_t = tau_t - ceil(47 t / 23).

Prediccion extrapolada de Paley 2-(43,21,10):
  g_t = 0 en t in {lambda=11, k=23}
  g_t = 1 en t in {1, lambda-1=10, k-1=22, k+1=24}
  g_t = 2 en el resto (aqui t=lambda+1=12)
Se resuelve cada t por MILP entero exacto (HiGHS, mip_rel_gap=0) con ruptura
de simetria ciclica x_0 <= x_i.  Estado 0 de HiGHS = optimo probado.
"""
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix, vstack

HERE = os.path.dirname(os.path.abspath(__file__))
p = 47
k = (p - 1) // 2
lam = (p - 3) // 4
PRED = {1: 1, 10: 1, 11: 0, 12: 2, 22: 1, 23: 0, 24: 1}


def construir():
    assert (k, lam) == (23, 11)
    D = sorted(x for x in range(1, p) if pow(x, (p - 1) // 2, p) == 1)
    assert len(D) == k
    blocks = [frozenset((g + d) % p for d in D) for g in range(p)]
    assert len(set(blocks)) == p and set(len(B) for B in blocks) == {k}
    cnt = {}
    for a in D:
        for b in D:
            if a != b:
                cnt[(a - b) % p] = cnt.get((a - b) % p, 0) + 1
    assert len(cnt) == p - 1 and set(cnt.values()) == {lam}
    N = np.array([[1 if j in B else 0 for j in range(p)] for B in blocks], float)
    return D, blocks, N, cnt


D, BLOCKS, N, CNT = construir()
Nsp = csr_matrix(N)
Srows = []
for i in range(1, p):
    row = np.zeros(p); row[0] = 1; row[i] = -1; Srows.append(row)
A = vstack([Nsp, csr_matrix(np.array(Srows))])


def solve_int(t, tl=300):
    tt = time.time()
    lb = np.concatenate([np.full(p, float(t)), np.full(p - 1, -np.inf)])
    ub = np.concatenate([np.full(p, np.inf), np.zeros(p - 1)])
    res = milp(c=np.ones(p), integrality=np.ones(p),
               bounds=Bounds(0, float(t)),
               constraints=LinearConstraint(A, lb=lb, ub=ub),
               options={'time_limit': tl, 'mip_rel_gap': 0.0})
    dt = round(time.time() - tt, 2)
    cota = math.ceil(p * t / k)
    out = {'t': t, 'cota_lp': cota, 'status': int(res.status),
           'time_s': dt, 'g_pred': PRED.get(t)}
    if res.status == 0 and res.x is not None:
        xv = np.round(res.x).astype(int).tolist()
        val = int(sum(xv))
        ok = all(int((N[g] * np.array(xv)).sum()) >= t for g in range(p))
        out.update({
            'tau': val, 'g_t': val - cota, 'x': xv, 'verified': ok,
            'coincide_prediccion': out['g_pred'] is not None and
                                   (val - cota) == out['g_pred'],
        })
    else:
        out['mensaje'] = str(res.message)
    return out


def main():
    ts = ([int(x) for x in sys.argv[1].split(',')]
          if len(sys.argv) > 1 else sorted(PRED))
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 300.0
    res = {}
    for t in ts:
        r = solve_int(t, tl)
        res[str(t)] = r
        print(json.dumps({kk: vv for kk, vv in r.items() if kk != 'x'},
                         ensure_ascii=False), flush=True)
    out = {
        'corte': '34b',
        'diseno': {'p': p, 'k': k, 'lambda': lam, 'D': D},
        'semilla_verificada': {'bloques': len(BLOCKS),
                               'tamano_bloque': k,
                               'pares_por_diferencia': sorted(set(CNT.values()))},
        'prediccion': {'g_0_en': [11, 23], 'g_1_en': [1, 10, 22, 24],
                       'g_resto': 2},
        'resultados': res,
        'todos_optimos': all(r['status'] == 0 for r in res.values()),
        'todos_coinciden': all(r.get('coincide_prediccion') for r in res.values()),
    }
    path = os.path.join(HERE, 'corte_34b_paley47_quirurgico.json')
    with open(path, 'w') as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print('RESUMEN', json.dumps({
        'todos_optimos': out['todos_optimos'],
        'todos_coinciden': out['todos_coinciden'],
        'tabla': {str(t): {'tau': res[str(t)].get('tau'),
                           'cota_lp': res[str(t)]['cota_lp'],
                           'g_t': res[str(t)].get('g_t'),
                           'g_pred': res[str(t)].get('g_pred'),
                           'status': res[str(t)]['status']}
                  for t in ts},
    }, ensure_ascii=False))


if __name__ == '__main__':
    main()

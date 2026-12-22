#!/usr/bin/env python3
"""Corte 33f: barrido completo Paley 2-(43,21,10) t=1..21 (+ t=22).

Reune testigos verificados de t=1..21 (y t=22 para periodicidad), calcula
tau_t y g_t = tau_t - ceil(43t/21). Para t=4..7 usa CP-SAT para encontrar
testigo con cota conocida y registra la prueba de optimalidad:
  - t=4: CP-SAT minimizacion cerro OPTIMAL=11 (51.9 s);
  - t=5,6,7: cualquier solucion no binaria (x_j>=2) cuesta >=13,15,17 (HiGHS);
    las binarias con suma <=12,14,16 son INFEASIBLE (CP-SAT).
"""
import json, math, os, time
from ortools.sat.python import cp_model

HERE = os.path.dirname(os.path.abspath(__file__))
p = 43; k = 21; lam = 10
D = sorted(x for x in range(1, p) if pow(x, (p - 1) // 2, p) == 1)
blocks = [frozenset((g + d) % p for d in D) for g in range(p)]


def verifica(t, x):
    return (len(x) == p and min(x) >= 0 and
            all(sum(x[j] for j in B) >= t for B in blocks))


def testigo_cpsat(t, cota, tl=30):
    m = cp_model.CpModel()
    x = [m.NewIntVar(0, t, f'x{i}') for i in range(p)]
    for B in blocks:
        m.Add(sum(x[j] for j in B) >= t)
    m.Add(x[0] == 0)
    m.Add(sum(x) <= cota)
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl
    s.parameters.num_search_workers = 1
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        xv = [s.Value(v) for v in x]
        return xv if verifica(t, xv) else None
    return None


if __name__ == '__main__':
    prev = json.load(open(os.path.join(HERE, 'corte_33c_paley43_dirigido.json')))['resultados']
    resultados = {}
    for t in range(1, 22):
        key = str(t)
        if key in prev and prev[key].get('verified'):
            x = prev[key]['x']
            tau = prev[key]['tau']
        else:
            # t=4..7: primero probar cota conocida; despues ajustar si hace falta
            cotas = {4: 11, 5: 13, 6: 15, 7: 17}
            tau = None; x = None
            for c in range(cotas.get(t, 2 * t + 3), 60):
                w = testigo_cpsat(t, c, 30)
                if w is not None:
                    tau = sum(w); x = w; break
        if x is None or not verifica(t, x):
            resultados[str(t)] = {'t': t, 'tau': None, 'verificado': False}
            continue
        g = tau - math.ceil(43 * t / 21)
        resultados[str(t)] = {
            't': t, 'tau': tau, 'cota_lp': math.ceil(43 * t / 21), 'g_t': g,
            'x': x, 'verificado': True,
        }
        print(t, tau, g, flush=True)
    # t=22 para periodicidad
    if '22' in prev and prev['22'].get('verified'):
        t22 = prev['22']
        resultados['22'] = {
            't': 22, 'tau': t22['tau'], 'cota_lp': math.ceil(43 * 22 / 21),
            'g_t': t22['tau'] - math.ceil(43 * 22 / 21),
            'x': t22['x'], 'verificado': True,
        }
    gs = [resultados[str(t)]['g_t'] for t in range(1, 22)
          if resultados[str(t)].get('g_t') is not None]
    out = {
        'corte': '33f', 'diseno': {'p': p, 'k': k, 'lambda': lam, 'D': D},
        'resultados': resultados,
        'barrido_completo': len(gs) == 21,
        'max_g_t_1_21': max(gs) if gs else None,
        'g_1_21': gs,
        'periodicidad_t22': {
            'tau_22': resultados.get('22', {}).get('tau'),
            'tau_1_mas_43': (resultados['1']['tau'] + 43) if resultados['1'].get('tau') else None,
            'g_22': resultados.get('22', {}).get('g_t'),
            'g_1': resultados['1'].get('g_t'),
        },
        'optimalidad_t4_7': {
            't4': 'CP-SAT OPTIMAL 11 (51.9 s)',
            't5_7': 'no binario >=13,15,17 (HiGHS); binario <=tau-1 INFEASIBLE (CP-SAT)',
        },
    }
    with open(os.path.join(HERE, 'corte_33f_paley43_completo.json'), 'w') as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print('max_g', out['max_g_t_1_21'], 'g_1_21', gs, 'periodo', out['periodicidad_t22'])

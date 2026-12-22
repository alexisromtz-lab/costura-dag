#!/usr/bin/env python3
"""Corte 33b-cierre: tau_box(K_13^6) = 27 exacto y refutacion de H32a en k=6.

Combina:
  - poda de perfiles por la cota de exceso §33 (2a0+a1=ER, ER+q+|M|<=4);
  - barrido SAT de los 32 perfiles restantes (run_sat_profiles.py) -> UNSAT;
  - testigo w=27 verificado (testigo_k6_w27.json).
"""
import itertools, json, os, time
from collections import Counter
from datetime import datetime
HERE = os.path.dirname(os.path.abspath(__file__))
n = 13; k = 6; t0 = time.time()

# 1) contar perfiles
profs = set()
def rec(rem, maxp, parts):
    if rem == 0:
        if len(parts) <= n:
            profs.add(tuple(sorted(parts, reverse=True) + [0]*(n-len(parts))))
        return
    if len(parts) == n: return
    for p in range(min(rem, maxp), 0, -1):
        rec(rem-p, p, parts+[p])
rec(26, 26, [])
total = len(profs)
a0a1_ok = [d for d in profs if d.count(0)+d.count(1) <= k]
imp_union = total - len(a0a1_ok)
cota = []
a2lt = []
descartados_ER = []
for d in a0a1_ok:
    a0 = d.count(0); a1 = d.count(1); a2 = d.count(2)
    ER = sum(x-2 for x in d if x >= 3)
    if a2 >= k-a0-a1:
        if 2*a0+a1 == ER and ER <= 4:
            cota.append(list(d))
        else:
            descartados_ER.append(list(d))
    else:
        a2lt.append(list(d))

sat = json.load(open(os.path.join(HERE, 'sat_k6_profiles_resultado.json')))
res = sat['resultados']
unsat = sum(1 for r in res if r['resultado'] == 'UNSAT')
satn = sum(1 for r in res if r['resultado'] == 'SAT')
timeout = sum(1 for r in res if r['resultado'] == 'TIMEOUT')

wit = json.load(open(os.path.join(HERE, 'testigo_k6_w27.json')))
rows = wit['rows']
w = sum(len(r) for r in rows)
ok_rows = all(len(set(j for i in S for j in rows[i])) >= k+2
              for S in itertools.combinations(range(n), k))
cols = [{i for i in range(n) if j in rows[i]} for j in range(n)]
ok_cols = all(len(set().union(*[cols[j] for j in T])) >= k+2
              for T in itertools.combinations(range(n), k))
assert w == 27 and ok_rows and ok_cols

out = {
    'corte': '33b-cierre',
    'fecha': datetime.now().isoformat(timespec='seconds'),
    'problema': 'tau_box(K_13^6), n=13, k=6',
    'perfiles': {
        'total_particiones_w26': total,
        'descartadas_por_a0+a1>6': imp_union,
        'a0+a1<=6': len(a0a1_ok),
        'cota_ER_q_M': len(cota),
        'a2<t_sin_cota': len(a2lt),
        'descartadas_por_ER>4': len(descartados_ER),
        'cubiertas_por_SAT': len(res),
    },
    'sat': {'total': len(res), 'unsat': unsat, 'sat': satn, 'timeout': timeout},
    'testigo_w27': {'w': w, 'ok_rows': ok_rows, 'ok_cols': ok_cols,
                    'rowdeg': sorted([len(r) for r in rows], reverse=True),
                    'rows': rows},
    'conclusion': 'tau_box(K_13^6)=27 (w<=26 imposible; w=27 verificado)',
    'H32a': 'REFUTADA en k=6: la prediccion 3k+8=26 falla; exceso minimo 1',
    'tiempo_total_s': round(time.time()-t0, 2),
}
assert len(cota) == 27 and len(a2lt) == 5 and len(res) == 32 and unsat == 32
with open(os.path.join(HERE, 'corte_33b_cierre_k6.json'), 'w') as f:
    json.dump(out, f, indent=1, ensure_ascii=False)
print(json.dumps(out, indent=1, ensure_ascii=False))

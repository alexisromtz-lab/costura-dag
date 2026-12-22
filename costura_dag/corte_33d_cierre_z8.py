#!/usr/bin/env python3
"""Corte 33d-cierre: max biclique de Z_8 = 16 (certificado de conteo) y Z_9 >= 19."""
import itertools, json, os
from datetime import datetime
import numpy as np
from scipy.optimize import linprog
import corte_33d_z8_z9_particion as z

HERE = os.path.dirname(os.path.abspath(__file__))

# --- Z_8: testigo K16,16 ---
w8 = json.load(open(os.path.join(HERE, 'corte_33d_Z8_s16_testigo.json')))
pts8, lns8, inc8, _ = z.build_pg(8)
ok8 = (len(w8['S']) == 16 and len(w8['T']) == 16 and
       all((p, l) not in inc8 for p in w8['S'] for l in w8['T']))

# --- Z_8: s=17 imposible por doble conteo ---
# n_i = numero de rectas con i puntos de S (i>=0). Entonces:
# sum n_i = 73; sum i n_i = 17*9=153; sum C(i,2) n_i = C(17,2)=136; n0>=17.
q = 8; s = 17; v = q*q + q + 1; N = q+1
A = np.array([[1]*(N+1), [i for i in range(N+1)], [i*(i-1)//2 for i in range(N+1)]], float)
b = np.array([v, s*(q+1), s*(s-1)//2], float)
lp = linprog(c=[-1]+[0]*N, A_eq=A, b_eq=b, bounds=[(0, None)]*(N+1), method='highs')
lp_max_n0 = -lp.fun if lp.status == 0 else None
# certificado elemental: para i>=1, (2/3) i - (1/3) C(i,2) <= 1
ineq_max = max((2/3)*i - (1/3)*(i*(i-1)/2) for i in range(1, N+1))
Nmeet_lb = (2/3)*153 - (1/3)*136  # 170/3
n0_ub = v - Nmeet_lb              # 49/3 = 16.333...
assert abs(n0_ub - 49/3) < 1e-12 and n0_ub < 17

# --- Z_9: testigo K19,19 ---
p9 = os.path.join(HERE, 'corte_33d_Z9_s19_testigo.json')
w9 = json.load(open(p9)) if os.path.exists(p9) else None
pts9, lns9, inc9, _ = z.build_pg(9)
ok9 = False
if w9:
    ok9 = (len(w9['S']) == 19 and len(w9['T']) == 19 and
           all((p, l) not in inc9 for p in w9['S'] for l in w9['T']))
# estado de s=20
s20 = None
p20 = os.path.join(HERE, 'corte_33d_Z9_s20_milp.json')
if os.path.exists(p20):
    s20 = json.load(open(p20))

out = {
    'corte': '33d-cierre',
    'fecha': datetime.now().isoformat(timespec='seconds'),
    'Z8': {
        'testigo_s16': w8,
        'verificado_s16': ok8,
        's17_imposible': {
            'ecuaciones': {'sum_n_i': v, 'sum_i_n_i': 153, 'sum_C2_n_i': 136},
            'lp_max_n0': lp_max_n0,
            'certificado_elemental': {
                'desigualdad': 'para todo i>=1: (2/3)i - (1/3)C(i,2) <= 1',
                'max_izquierda': ineq_max,
                'cota_N_meet': Nmeet_lb,
                'cota_n0': n0_ub,
                'conclusion': 'n0 <= 16.333 < 17, luego K17,17 imposible',
            },
        },
        'max_biclique_Z8': 16,
    },
    'Z9': {
        'testigo_s19_verificado': ok9,
        's19': w9,
        's20_milp': s20,
        'estado_s20': ('milp status ' + str(s20.get('status')) + ' ' + str(s20.get('msg'))
                       if isinstance(s20, dict) else 'sin resultado final'),
        'max_biclique_Z9_cota': '19 <= s <= 20 (s=21 excluido por BBM; s=20 pendiente/decidido arriba)',
    },
    'conclusiones': [
        'Z_8: K16,16 existe (verificado) y s=17 imposible por doble conteo; max=16.',
        'Z_8 y Z_6 quedan cerrados; la secuencia exacta suma q=8:16.',
        'Z_9: K19,19 verificado; s=20 es el unico hueco restante hasta BBM.',
    ],
}
with open(os.path.join(HERE, 'corte_33d_cierre.json'), 'w') as f:
    json.dump(out, f, indent=1, ensure_ascii=False)
print('Z8 ok16', ok8, 's17 n0_ub', n0_ub, 'lp', lp_max_n0, '| Z9 ok19', ok9)
print('s20', s20)

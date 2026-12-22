#!/usr/bin/env python3
"""Corte 33b: Zarankiewicz k=6, n=13.

Ataca tau_box(K_13^6). Recordatorio: un soporte B (unos) de 13x13 golpea toda
caja 6x6 syss para toda S de 6 filas, |N_B(S)| >= 7 (y dual). El numero de
unos es w. Si a_j = # filas de grado j y a0 filas vacias, entonces
    w = 26 - (2 a0 + a1) + E_R,   E_R = sum_{j>=3} (j-2) a_j.
Para w=26 y a0=0: E_R = a1.

Perfiles de fila de w=26 con a0=0 se enumeran; se busca testigo (3^3,2^7,1^3)
por busqueda local + MILP con generacion de cortes. Se registran las
restricciones E_R+q_R+|M_R|<=4 derivadas en §33.
"""
import itertools, json, math, os, random, time
from datetime import datetime
from collections import Counter, defaultdict
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
t0 = time.time()
n = 13
k = 6
target = 3*k + 8  # 26


def pc(x):
    return bin(x).count('1')


def ok_rows(B):
    """B lista de n ints (bitmask de n columnas). Chequea |N(S)|>=7 para |S|=6."""
    for S in itertools.combinations(range(n), k):
        u = 0
        for i in S:
            u |= B[i]
        if pc(u) < k + 2:
            return False
    return True


def penalty(B):
    p = 0
    for S in itertools.combinations(range(n), k):
        u = 0
        for i in S:
            u |= B[i]
        c = pc(u)
        if c < k + 2:
            p += (k + 2 - c)
    return p


def dual_penalty(B):
    cols = [0]*n
    for i in range(n):
        for j in range(n):
            if (B[i] >> j) & 1:
                cols[j] |= (1 << i)
    return penalty(cols)


def make_from_profile(deg, seed):
    rnd = random.Random(seed)
    B = [0]*n
    for i in range(n):
        cs = rnd.sample(range(n), deg[i])
        m = 0
        for c in cs:
            m |= (1 << c)
        B[i] = m
    return B


def anneal_profile(deg, seconds=20, seed=0):
    """Busqueda local sobre matrices con perfil de filas fijo (deg)."""
    rnd = random.Random(seed)
    B = make_from_profile(deg, seed)
    cur = penalty(B) + dual_penalty(B)
    best = (cur, B[:])
    t_end = time.time() + seconds
    while time.time() < t_end:
        if cur == 0:
            break
        # proponer swap de un bit en una fila a otra columna (mantiene grado)
        i = rnd.randrange(n)
        ones = [j for j in range(n) if (B[i] >> j) & 1]
        zeros = [j for j in range(n) if not ((B[i] >> j) & 1)]
        if not ones or not zeros:
            continue
        a = rnd.choice(ones); b = rnd.choice(zeros)
        B[i] ^= (1 << a) | (1 << b)
        new = penalty(B) + dual_penalty(B)
        T = max(0.05, 2.0 * (1.0 - (time.time() - (t_end - seconds)) / seconds))
        if new <= cur or rnd.random() < math.exp((cur - new) / T):
            cur = new
            if cur < best[0]:
                best = (cur, B[:])
        else:
            B[i] ^= (1 << a) | (1 << b)
    return best


def enumerate_profiles_w26():
    # particiones de 26 en a lo sumo 13 partes positivas; cada parte es grado de fila
    # devuelve lista de (a1, perfil ordenado desc, E_R, a0=13-len)
    profs = set()
    def rec(rem, maxpart, parts):
        if rem == 0:
            # completar con ceros hasta 13 filas
            if len(parts) <= n:
                deg = tuple(sorted(parts, reverse=True) + [0]*(n-len(parts)))
                profs.add(deg)
            return
        if len(parts) == n:
            return
        for p in range(min(rem, maxpart), 0, -1):
            rec(rem-p, p, parts+[p])
    rec(26, 26, [])
    out = []
    for deg in sorted(profs, reverse=True):
        a = Counter(deg)
        a0 = a[0]; a1 = a[1]
        ER = sum((j-2)*c for j, c in a.items() if j >= 3)
        out.append({'deg': list(deg), 'a0': a0, 'a1': a1, 'E_R': ER,
                    'formula_ok': 26 - (2*a0 + a1) + ER == 26})
    return out


lines = []
profs = enumerate_profiles_w26()
lines.append(f'perfiles de fila w=26 (a0 puede ser >0): {len(profs)}')
# los perfiles con a0>0: w=26 requiere E_R=2a0+a1; se conservan todos
# busqueda local en el perfil objetivo (3^3,2^7,1^3) y vecinos con a0=0
deg_target = [3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1]
assert sum(deg_target) == 26 and len(deg_target) == 13

results = {}
best_found = None
for seed in range(6):
    p, B = anneal_profile(deg_target, seconds=15, seed=seed)
    lines.append(f'anneal seed={seed} penalizacion={p}')
    if p == 0:
        best_found = B
        break

if best_found is not None:
    rows = [[j for j in range(n) if (best_found[i] >> j) & 1] for i in range(n)]
    coldeg = [sum(1 for i in range(n) if (best_found[i] >> j) & 1) for j in range(n)]
    lines.append('TESTIGO w=26 encontrado: filas=' + str(rows) + ' coldeg=' + str(sorted(coldeg, reverse=True)))
    witness = {'rows': rows, 'coldeg_sorted': sorted(coldeg, reverse=True),
               'ok_rows': ok_rows(best_found),
               'ok_cols': ok_rows([sum((1 << i) for i in range(n) if (best_found[i] >> j) & 1) for j in range(n)])}
else:
    witness = None
    lines.append('Sin testigo w=26 (perfil objetivo) en la busqueda local.')

# chequeo de la restriccion E_R+q_R+|M_R| <= 4 sobre el perfil objetivo (si hay testigo)
restriccion_info = {}
if witness is not None:
    deg = [len(r) for r in witness['rows']]
    R1 = [i for i in range(n) if deg[i] == 1]
    R2 = [i for i in range(n) if deg[i] == 2]
    N_R1 = set(c for i in R1 for c in witness['rows'][i])
    q_R = len(R1) - len(N_R1)
    M_R = sum(1 for i in R2 if any(c in N_R1 for c in witness['rows'][i]))
    restriccion_info = {'a1': len(R1), 'q_R': q_R, 'M_R': M_R,
                        'q_R_plus_M_R': q_R + M_R, 'cota': 1,
                        'cumple_qR_MR_le_1': q_R + M_R <= 1}

out = {
    'corte': '33b',
    'fecha': datetime.now().isoformat(timespec='seconds'),
    'problema': 'tau_box(K_13^6) con n=13, k=6; objetivo w=26',
    'perfiles_w26': profs,
    'perfil_objetivo': deg_target,
    'busqueda_local': lines,
    'testigo_w26': witness,
    'restriccion_ER_qR_MR': restriccion_info,
    'conclusion_preliminar': ('w=26 factible' if witness else 'w=26 no hallado por busqueda local'),
    'tiempo_total_s': round(time.time() - t0, 2),
}
with open(os.path.join(HERE, 'corte_33b_zarankiewicz_k6.json'), 'w') as f:
    json.dump(out, f, indent=1, ensure_ascii=False)
print('\n'.join(lines))
print('restriccion', restriccion_info)

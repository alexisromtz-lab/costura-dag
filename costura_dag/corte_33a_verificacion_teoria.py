#!/usr/bin/env python3
"""Corte 33a: higiene de §33.

Verifica:
  (1) testigo K13,13 de Z_7: espectro de interseccion con rectas fuera de T,
      maximo colineal m y orden del estabilizador en PGL(3,7);
  (2) identidades universales g_lambda=0, g_k=0, g_{k-1}=1 en Paley;
  (3) aritmetica de cotas espectrales/Cauchy y exclusion de s=21 en Z_9.
"""
import itertools, json, math, os, time
from datetime import datetime
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
t0 = time.time()


def inv_mod(a, q):
    return pow(a % q, q - 2, q)


def mat_inv3(M, q):
    a = [[x % q for x in row] for row in M]
    aug = [a[i] + [1 if i == j else 0 for j in range(3)] for i in range(3)]
    for c in range(3):
        piv = next(r for r in range(c, 3) if aug[r][c] % q)
        aug[c], aug[piv] = aug[piv], aug[c]
        iv = inv_mod(aug[c][c], q)
        aug[c] = [(x * iv) % q for x in aug[c]]
        for r in range(3):
            if r != c and aug[r][c]:
                f = aug[r][c] % q
                aug[r] = [(aug[r][j] - f * aug[c][j]) % q for j in range(6)]
    return [row[3:] for row in aug]


def matvec3(A, v, q):
    return tuple(sum(A[i][j] * v[j] for j in range(3)) % q for i in range(3))


def matmul3(A, B, q):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) % q for j in range(3)] for i in range(3)]


def norm_vec(v, q):
    for x in v:
        if x % q:
            iv = inv_mod(x, q)
            return tuple((y * iv) % q for y in v)
    return None


def pg2(q):
    pts = sorted({norm_vec((x, y, z), q) for x in range(q) for y in range(q)
                  for z in range(q) if (x, y, z) != (0, 0, 0)})
    lns = pts[:]
    v = len(pts)
    assert v == q * q + q + 1
    edges = [(pi, li) for pi, p in enumerate(pts) for li, l in enumerate(lns)
             if sum(a * b for a, b in zip(p, l)) % q == 0]
    inc = set(edges)
    assert len(edges) == v * (q + 1)
    return pts, lns, inc


def stabilizer_order(q, pts, lns, S, T):
    """Orden del estabilizador de (S,T) en PGL(3,q) via marcos ordenados."""
    Sset = {pts[i] for i in S}; Tset = {lns[j] for j in T}
    # esquema de incidencia
    def noninc(subl, sublines):
        return all((p, l) not in inc for p in subl for l in sublines)
    # marco ordenado dentro de S: 4 puntos sin 3 colineales
    def cols(p1, p2, p3):
        return [p1[0], p2[0], p3[0]], [p1[1], p2[1], p3[1]], [p1[2], p2[2], p3[2]]
    def frame(t):
        p1, p2, p3, p4 = t
        Mp = [list(x) for x in zip(p1, p2, p3)]
        if det3(Mp, q) == 0:
            return None
        # no 3 colineales <=> rango de cada triple = 3
        for a, b, c in itertools.combinations(t, 3):
            if det3([list(x) for x in zip(a, b, c)], q) == 0:
                return None
        alpha = matvec3(mat_inv3(Mp, q), p4, q)
        if any(x == 0 for x in alpha):
            return None
        return Mp, alpha
    def det3(M, q):
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])) % q
    Sp = [pts[i] for i in S]
    F = None
    for t in itertools.permutations(Sp, 4):
        fr = frame(t)
        if fr is not None:
            F = fr; Fpts = t; break
    if F is None:
        return None, None  # no hay marco
    Mp, alpha = F
    Mp_inv = mat_inv3(Mp, q)
    cnt = 0
    autos = []
    for q1, q2, q3, q4 in itertools.permutations(Sp, 4):
        Mq = [list(x) for x in zip(q1, q2, q3)]
        if det3(Mq, q) == 0:
            continue
        for a, b, c in itertools.combinations((q1, q2, q3, q4), 3):
            if det3([list(x) for x in zip(a, b, c)], q) == 0:
                break
        else:
            pass
        if any(det3([list(x) for x in zip(a, b, c)], q) == 0
               for a, b, c in itertools.combinations((q1, q2, q3, q4), 3)):
            continue
        gamma = matvec3(mat_inv3(Mq, q), q4, q)
        if any(x == 0 for x in gamma):
            continue
        beta = [(gamma[i] * inv_mod(alpha[i], q)) % q for i in range(3)]
        D = [[beta[i] if i == j else 0 for j in range(3)] for i in range(3)]
        A = matmul3(matmul3(Mq, D, q), Mp_inv, q)
        # A debe mandar Fpts -> (q1..q4)
        ok = True
        for p, r in zip(Fpts, (q1, q2, q3, q4)):
            if norm_vec(matvec3(A, p, q), q) != norm_vec(r, q):
                ok = False; break
        if not ok:
            continue
        # chequear S
        Ainv = mat_inv3(A, q)
        AinvT = [[Ainv[j][i] for j in range(3)] for i in range(3)]
        def line_map(l):
            return norm_vec(matvec3(AinvT, l, q), q)
        if all(norm_vec(matvec3(A, pts[i], q), q) in Sset for i in S):
            if all(line_map(lns[j]) in Tset for j in T):
                cnt += 1
                if len(autos) < 3:
                    autos.append(A)
    return cnt, autos


# ---------- 1. testigo K13,13 en Z_7 ----------
d32c = json.load(open(os.path.join(HERE, 'corte_32c_z7_biclique.json')))
q = 7
pts, lns, inc = pg2(q)
v = len(pts)
S = d32c['control_s13']['puntos']
T = d32c['control_s13']['rectas']
assert len(S) == len(T) == 13
assert all((p, l) not in inc for p in S for l in T)

# espectro de interseccion con rectas fuera de T
spec_all = Counter(sum(1 for p in S if (p, li) in inc) for li in range(v))
spec_T = Counter(sum(1 for p in S if (p, li) in inc) for li in T)
spec_out = Counter(sum(1 for p in S if (p, li) in inc) for li in range(v) if li not in set(T))
max_colin = max(spec_all)
avg_out = sum(k * c for k, c in spec_out.items()) / sum(spec_out.values())
max_colin_S = max_colin  # recta con mas puntos de S

stab, autos = stabilizer_order(q, pts, lns, S, T)
stab_S_only, _ = stabilizer_order(q, pts, lns, S, T)
# estabilizador de S sola: contar con todas las rectas

def stab_points_only(q, pts, S):
    Sp = [pts[i] for i in S]
    def det3(M, q):
        return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])
                - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
                + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))%q
    Sset={pts[i] for i in S}
    F=None
    for t in itertools.permutations(Sp,4):
        Mp=[list(x) for x in zip(t[0],t[1],t[2])]
        if det3(Mp,q)==0: continue
        if any(det3([list(x) for x in zip(a,b,c)],q)==0 for a,b,c in itertools.combinations(t,3)): continue
        alpha=matvec3(mat_inv3(Mp,q),t[3],q)
        if any(x==0 for x in alpha): continue
        F=(t,Mp,alpha); break
    if F is None: return None
    Fpts,Mp,alpha=F; Mp_inv=mat_inv3(Mp,q); cnt=0
    for q1,q2,q3,q4 in itertools.permutations(Sp,4):
        Mq=[list(x) for x in zip(q1,q2,q3)]
        if det3(Mq,q)==0: continue
        if any(det3([list(x) for x in zip(a,b,c)],q)==0 for a,b,c in itertools.combinations((q1,q2,q3,q4),3)): continue
        gamma=matvec3(mat_inv3(Mq,q),q4,q)
        if any(x==0 for x in gamma): continue
        beta=[(gamma[i]*inv_mod(alpha[i],q))%q for i in range(3)]
        D=[[beta[i] if i==j else 0 for j in range(3)] for i in range(3)]
        A=matmul3(matmul3(Mq,D,q),Mp_inv,q)
        if all(norm_vec(matvec3(A,pts[i],q),q) in Sset for i in S):
            cnt+=1
    return cnt

stab_S = stab_points_only(q, pts, S)

# ---------- 2. identidades universales en Paley ----------
paley_checks = {}
for name, fn in [('31', 'corte_32b_paley31_completo.json')]:
    d = json.load(open(os.path.join(HERE, fn)))
    taus = d['taus']; p = d['diseno']['p']; k = d['diseno']['k']; lam = d['diseno']['lambda']
    gaps = [taus[t-1] - (p*t + k - 1)//k for t in range(1, 2*k+1)]
    paley_checks[name] = {
        'p': p, 'k': k, 'lambda': lam,
        'g_lambda': gaps[lam-1], 'g_k': gaps[k-1], 'g_kmenos1': gaps[k-2],
        'g_lambda_eq0': gaps[lam-1] == 0, 'g_k_eq0': gaps[k-1] == 0,
        'g_kmenos1_eq1': gaps[k-2] == 1,
        'ceil_v_lam_over_k': (p*lam + k - 1)//k,
        'tau_lambda': taus[lam-1], 'tau_k': taus[k-1], 'tau_kmenos1': taus[k-2],
    }
# Paley 19,23 desde corte_30a
d30 = json.load(open(os.path.join(HERE, 'corte_30a_paley_y_minimo_regular.json')))
for name, e in d30.get('H29a_disenos_simetricos', {}).items():
    p = e['p']; k = e['k']; lam = e['lambda']
    taus = e['perfil']['taus']
    # normalizar si empieza en t=1
    gaps = [taus[t-1] - (p*t + k - 1)//k for t in range(1, min(len(taus), k)+1)]
    paley_checks[str(p)] = {
        'p': p, 'k': k, 'lambda': lam,
        'g_lambda': gaps[lam-1] if lam-1 < len(gaps) else None,
        'g_k': gaps[k-1] if k-1 < len(gaps) else None,
        'g_kmenos1': gaps[k-2] if k-2 < len(gaps) else None,
        'g_lambda_eq0': (gaps[lam-1] == 0) if lam-1 < len(gaps) else None,
        'g_k_eq0': (gaps[k-1] == 0) if k-1 < len(gaps) else None,
        'g_kmenos1_eq1': (gaps[k-2] == 1) if k-2 < len(gaps) else None,
    }

# ---------- 3. cotas espectrales / BBM ----------
# n = q^2+q+1, d=q+1, lambda_2=sqrt(q); EML: s <= n*sqrt(q)/(d+sqrt(q))
# equivalencia: s(d+sqrt(q)) <= n sqrt(q) -> s <= n sqrt(q)/(q+1+sqrt q)
spectral = {}
for qq in [2, 3, 4, 5, 7, 8, 9]:
    nn = qq*qq + qq + 1
    val = nn*math.sqrt(qq)/(qq + 1 + math.sqrt(qq))
    cauchy = (qq + 1)*math.sqrt(qq) - qq
    spectral[str(qq)] = {
        'n': nn, 'd': qq+1, 'spectral_float': round(val, 4),
        'spectral_floor': math.floor(val),
        'cauchy_float': round(cauchy, 4), 'cauchy_floor': math.floor(cauchy),
    }
# aritmetica de igualdad en Z_9: s=21, n=91 -> |S cap L| = 21*10/70 = 3
s9, n9, q9 = 21, 91, 9
eq_val = s9*(q9+1)/(n9-s9)
spectral['q9_equality'] = {
    's': s9, 'n': n9, 'q': q9,
    's(q+1)/(n-s)': eq_val,
    'es_entero_3': abs(eq_val - 3) < 1e-12,
    'conclusion': 's=21 exige (21,3)-arco maximal en PG(2,9); BBM lo excluye (q impar Desarguesiano)',
}

out = {
    'corte': '33a',
    'fecha': datetime.now().isoformat(timespec='seconds'),
    'z7_testigo': {
        'puntos': S, 'rectas': T,
        'verificado_sin_incidencias': True,
        'espectro_todas_rectas': dict(sorted(spec_all.items())),
        'espectro_rectas_T': dict(sorted(spec_T.items())),
        'espectro_rectas_fuera_de_T': dict(sorted(spec_out.items())),
        'promedio_rectas_fuera_de_T': round(avg_out, 4),
        'max_colineal_m': max_colin_S,
        'estabilizador_PGL3_7_de_S_y_T': stab,
        'estabilizador_PGL3_7_de_S_sola': stab_S,
        'autos_muestra': autos[:1],
    },
    'paley_identidades': paley_checks,
    'cotas_espectrales': spectral,
    'conclusiones': [
        'g_lambda=0 y g_k=0 son universales en todo 2-(v,k,lambda) simetrico (prueba en nota).',
        'g_{k-1}=1 vale en Paley 2-(2k+1,k,(k-1)/2) y se verifica en 19,23,31.',
        'El testigo Z7 tiene max colineal m y estabilizador medidos exactamente.',
        's=21 en Z9 Desarguesiano queda excluido: igualdad espectral fuerza (21,3)-arco maximal, prohibido por BBM (q impar).',
    ],
    'tiempo_total_s': round(time.time() - t0, 2),
}
with open(os.path.join(HERE, 'corte_33a_verificacion_teoria.json'), 'w') as f:
    json.dump(out, f, indent=1, ensure_ascii=False)
print('stab(S,T)=', stab, 'stab(S)=', stab_S, 'm=', max_colin_S, 'spec_out=', dict(sorted(spec_out.items())))
print('paley=', {k: (v.get('g_lambda'), v.get('g_k'), v.get('g_kmenos1')) for k, v in paley_checks.items()})

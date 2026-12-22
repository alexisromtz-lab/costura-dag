"""Fase 15c: familia de rigidez minima n=2k (k=2,3,4) e invariantes emparejados.

Para E k-uniforme en [2k] con tau(E)>=k:
    tau(E)>=k  <=>  comp(E) cubre todos los (k-1)-subconjuntos por bloques
    de tamano k.  Luego m >= C(2k,k-1)/k (cota ingenua) y, con la cota de
    Schonheim, m >= C(2k,k,k-1) (numero de cubrimiento).

Tabla de la familia:
  k=2,n=4: cota ingenua 2, Schonheim 2, m_min=2 (matching perfecto, 1 orbita).
           E=matching: tau=2, tau3=6, tau3c=6, suma12, B(4,2)=14, delta=2,
           tau_box=4, D=-2, |W*|=16.  Caso degenerado umbral 3 > k=2.
  k=3,n=6: cota ingenua 5, Schonheim 6 (no existe S(2,3,6)), m_min=6.
           30 cubrimientos etiquetados, 1 orbita S6, |Aut|=24
           (distribucion de ordenes 1,2^7,3^8,6^8: C2 x A4, no S4),
           estructura: 3 pares repetidos (matching) con un 3-ciclo de pares.
           E=comp(cubrimiento) es S6-isomorfa a cubrimiento:
           tau=3, tau3=6 (=n), tau3c=6, suma12=B(6,3)=n+6, delta=0,
           tau_box=6, D=0, |W*|=1 (1^6).
  k=4,n=8: cota ingenua 14, Schonheim 14, SQS(8)=AG(3,2) existe, m_min=14.
           E14 (SQS(8), complemento cerrado): tau=4, tau3=7, tau3c=7,
           suma14=B(8,4)=n+6, delta=0, tau_box=8, D=1, |W*|=8 ((0,1^7));
           |Aut(E14)|=1344=AGL(3,2).

Invariante de espectro de cubrimiento W*: K_8^4 y E14 comparten |W*|=8
(patron (0,1^7)) pero D=6 vs 1; el par (W*, D) los separa.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_15c_rigidez_par_invariantes.py
"""
import os, json, time, itertools
from itertools import combinations
from collections import Counter
from math import comb
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_15c_rigidez_par_invariantes.json")
J13C = os.path.join(HERE, "corte_13c_rigidez_mixta_n8.json")

def schoenheim(v, k, t):
    # C(v,k,t) >= ceil(v/k * C(v-1,k-1,t-1)); caso t=1: ceil(v/k)
    if t == 1:
        return (v + k - 1) // k
    return (v * schoenheim(v - 1, k - 1, t - 1) + k - 1) // k

def tau_h(E, n):
    em = [sum(1 << v for v in e) for e in E]
    best = n + 1
    for S in range(1 << n):
        pc = bin(S).count("1")
        if pc >= best:
            continue
        if all(e & S for e in em):
            best = pc
    return best

def tau3(E, n):
    if not E:
        return 0, None
    A = np.zeros((len(E), n))
    for r, e in enumerate(E):
        for v in e:
            A[r, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 3),
               constraints=LinearConstraint(A, 3.0, np.inf),
               options={"time_limit": 30.0})
    assert res.success and res.status == 0, res.message
    return int(round(res.fun)), [int(round(x)) for x in res.x]

def tau_box(E, n):
    E = [tuple(e) for e in E]
    ri = []; ci = []; vv = []; r = 0
    for e in E:
        for f in E:
            for i in e:
                for j in f:
                    ri.append(r); ci.append(i * n + j); vv.append(1.0)
            r += 1
    A = coo_matrix((vv, (ri, ci)), shape=(r, n * n)).tocsr()
    res = milp(c=np.ones(n * n), integrality=np.ones(n * n),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, np.ones(r), np.inf),
               options={"time_limit": 60.0})
    assert res.success and res.status == 0, res.message
    return int(round(res.fun))

def comp_fam(E, n):
    return [tuple(sorted(set(range(n)) - set(e))) for e in E]

def Wstar(E, n, t3):
    E = [tuple(e) for e in E]
    out = []
    def rec(i, rem, cur):
        if i == n:
            if rem == 0:
                w = tuple(cur)
                if all(sum(w[v] for v in e) >= 3 for e in E):
                    out.append(w)
            return
        for val in range(0, min(3, rem) + 1):
            cur.append(val); rec(i + 1, rem - val, cur); cur.pop()
    rec(0, t3, [])
    return out

def canon_fam_s(fam, n):
    fam = set(tuple(sorted(e)) for e in fam)
    best = None
    for p in itertools.permutations(range(n)):
        key = tuple(sorted(tuple(sorted(p[i] for i in e)) for e in fam))
        if best is None or key < best:
            best = key
    return best

def metrics(E, n, k, ceiling):
    E = [tuple(sorted(e)) for e in E]
    Ec = comp_fam(E, n)
    t = tau_h(E, n)
    t3, _ = tau3(E, n)
    t3c, _ = tau3(Ec, n)
    tb = tau_box(E, n)
    W = Wstar(E, n, t3)
    pats = Counter(tuple(sorted(w, reverse=True)) for w in W)
    return {
        "m": len(E), "tau": t, "tau_3": t3, "tau_3_c": t3c,
        "suma_dual": t3 + t3c, "B_techo": ceiling,
        "delta": ceiling - (t3 + t3c),
        "tau_box": tb, "D": tb - t3,
        "W_star_n": len(W),
        "W_star_patrones": {str(p): int(c) for p, c in sorted(pats.items())},
        "E_list": [list(e) for e in E],
    }

out = {"familia": {}, "lecturas": []}

# ============ k=2, n=4 ============
n = 4
ALL2 = list(combinations(range(n), 2))
# cubrimientos minimos de vertices por aristas (comp(E) cubre 1-subconjuntos)
covs2 = []
for m in range(1, 5):
    for comb_edges in combinations(ALL2, m):
        verts = set(v for e in comb_edges for v in e)
        if len(verts) == n:
            covs2.append(comb_edges)
    if covs2:
        break
m_min2 = len(covs2[0])
classes2 = {}
for fam in covs2:
    c = canon_fam_s(fam, n)
    classes2.setdefault(c, 0); classes2[c] += 1
rep2 = next(iter(classes2))
E2 = comp_fam(rep2, n)
aut2 = sum(1 for p in itertools.permutations(range(n))
           if set(tuple(sorted(p[i] for i in e)) for e in rep2) == set(rep2))
met2 = metrics(E2, n, 2, 2 * (2 * n - 1))
out["familia"]["k2_n4"] = {
    "k": 2, "n": n,
    "naive_LB": comb(4, 1) // 2,
    "schoenheim": schoenheim(4, 2, 1),
    "m_min": m_min2,
    "n_cubrimientos_etiquetados": len(covs2),
    "n_orbits": len(classes2),
    "orbita_tamanos": sorted(classes2.values()),
    "aut_representante": aut2,
    "cubrimiento_rep": [list(e) for e in rep2],
    "metricas": met2,
}

# ============ k=3, n=6 ============
n = 6
ALL3 = list(combinations(range(n), 3))
PAIRS = list(combinations(range(n), 2))
TB = []
for t in ALL3:
    b = 0
    for p in combinations(t, 2):
        b |= 1 << PAIRS.index(tuple(sorted(p)))
    TB.append(b)
ALLP = (1 << len(PAIRS)) - 1
coverings3 = {}
for m in range(5, 8):
    covs = []
    for comb_idx in combinations(range(len(ALL3)), m):
        b = 0
        for i in comb_idx:
            b |= TB[i]
        if b == ALLP:
            covs.append(frozenset(ALL3[i] for i in comb_idx))
    coverings3[m] = covs
assert len(coverings3[5]) == 0
covs6 = coverings3[6]
assert len(covs6) == 30
classes3 = {}
for fam in covs6:
    c = canon_fam_s(fam, n)
    classes3.setdefault(c, 0); classes3[c] += 1
assert len(classes3) == 1
rep3 = set(next(iter(classes3)))
aut_perms = [p for p in itertools.permutations(range(n))
             if set(tuple(sorted(p[i] for i in e)) for e in rep3) == rep3]
aut3 = len(aut_perms)
order_dist = Counter()
for p in aut_perms:
    # order
    cur = list(range(n)); cnt = 0
    while True:
        cur = [p[x] for x in cur]; cnt += 1
        if cur == list(range(n)):
            break
    order_dist[cnt] += 1
# estructura: pares repetidos = matching; triples = par repetido + vertice del siguiente par
pair_cnt = Counter()
for t in rep3:
    for p in combinations(t, 2):
        pair_cnt[tuple(sorted(p))] += 1
rep_pairs = sorted(p for p, c in pair_cnt.items() if c == 2)
assert len(rep_pairs) == 3
union = sorted(v for p in rep_pairs for v in p)
assert union == list(range(6))
# verificar que cada par repetido tiene un par "destino" con sus dos vertices
dest = {}
for i, P in enumerate(rep_pairs):
    third = set()
    for t in rep3:
        st = set(t)
        if set(P).issubset(st):
            third |= (st - set(P))
    for j, Q in enumerate(rep_pairs):
        if third == set(Q):
            dest[i] = j
assert sorted(dest.keys()) == [0, 1, 2]
assert len(set(dest.values())) == 3
E3 = comp_fam(rep3, n)
assert canon_fam_s(E3, n) == canon_fam_s(list(rep3), n)
met3 = metrics(E3, n, 3, 2 * (n - 3 + 3))  # B(6,3)=6+6=12
out["familia"]["k3_n6"] = {
    "k": 3, "n": n,
    "naive_LB": comb(6, 2) // 3,
    "schoenheim": schoenheim(6, 3, 2),
    "n_cubrimientos_m5": len(coverings3[5]),
    "n_cubrimientos_m6": len(covs6),
    "m_min": 6,
    "n_orbits": len(classes3),
    "orbita_tamanos": sorted(classes3.values()),
    "aut_representante": aut3,
    "aut_order_dist": {str(a): int(b) for a, b in sorted(order_dist.items())},
    "aut_nota": "orden 24; distribucion 1:1,2:7,3:8,6:8 => C2 x A4 (no S4)",
    "pares_repetidos": [list(p) for p in rep_pairs],
    "estructura": "3 pares disjuntos (matching); cada triple = par_i + uno de los dos vertices del par siguiente en un 3-ciclo",
    "cubrimiento_rep": [list(t) for t in sorted(rep3)],
    "E_isomorfa_a_cubrimiento": True,
    "metricas": met3,
}

# ============ k=4, n=8 ============
n = 8
j13c = json.load(open(J13C))
E14 = [tuple(e) for e in j13c["H_RIGIDEZ_K84"]["E14"]["E_list"]]
# verificar SQS(8): cada terna exactamente una vez; complemento cerrado
tcov = Counter()
for F in E14:
    for c in combinations(F, 3):
        tcov[tuple(sorted(c))] += 1
sqs_exact = (len(tcov) == comb(8, 3) and all(v == 1 for v in tcov.values()))
comp_closed = set(E14) == set(comp_fam(E14, n))
assert sqs_exact and comp_closed and len(E14) == 14
aut4 = 0
t0 = time.time()
for p in itertools.permutations(range(n)):
    if set(tuple(sorted(p[i] for i in e)) for e in E14) == set(E14):
        aut4 += 1
aut4_sec = round(time.time() - t0, 2)
met4 = metrics(E14, n, 4, 2 * (4 + 3))  # B(8,4)=14
out["familia"]["k4_n8"] = {
    "k": 4, "n": n,
    "naive_LB": comb(8, 3) // 4,
    "schoenheim": schoenheim(8, 4, 3),
    "m_min": 14,
    "SQS8_exacto": bool(sqs_exact),
    "complemento_cerrado": bool(comp_closed),
    "aut_representante": aut4,
    "aut_sec": aut4_sec,
    "nota_unicidad": "SQS(8) es unico salvo isomorfismo (AG(3,2)); Aut=AGL(3,2), orden 1344",
    "metricas": met4,
}

# --- comparacion W* E14 vs K8^4 (D distingue) ---
K8_4 = list(combinations(range(8), 4))
t3K, _ = tau3(K8_4, 8)
WK = Wstar(K8_4, 8, t3K)
patK = Counter(tuple(sorted(w, reverse=True)) for w in WK)
out["Wstar_K84"] = {"tau_3": t3K, "W_star_n": len(WK),
                    "W_star_patrones": {str(p): int(c) for p, c in patK.items()}}
assert len(WK) == met4["W_star_n"] == 8
assert set(patK) == set(tuple(sorted(w, reverse=True)) for w in Wstar(E14, 8, 7))

out["tabla_familia"] = [
    {"k": 2, "n": 4, "m_naive": out["familia"]["k2_n4"]["naive_LB"],
     "schoenheim": out["familia"]["k2_n4"]["schoenheim"],
     "m_min": out["familia"]["k2_n4"]["m_min"], **{x: met2[x] for x in
     ["tau", "tau_3", "tau_3_c", "suma_dual", "B_techo", "delta", "tau_box", "D", "W_star_n"]}},
    {"k": 3, "n": 6, "m_naive": out["familia"]["k3_n6"]["naive_LB"],
     "schoenheim": out["familia"]["k3_n6"]["schoenheim"],
     "m_min": out["familia"]["k3_n6"]["m_min"], **{x: met3[x] for x in
     ["tau", "tau_3", "tau_3_c", "suma_dual", "B_techo", "delta", "tau_box", "D", "W_star_n"]}},
    {"k": 4, "n": 8, "m_naive": out["familia"]["k4_n8"]["naive_LB"],
     "schoenheim": out["familia"]["k4_n8"]["schoenheim"],
     "m_min": out["familia"]["k4_n8"]["m_min"], **{x: met4[x] for x in
     ["tau", "tau_3", "tau_3_c", "suma_dual", "B_techo", "delta", "tau_box", "D", "W_star_n"]}},
]
out["lecturas"] = [
    "n=2k es la linea autodual k <-> n-k: la rigidez tau=k tiene minimo "
    "el numero de cubrimiento C(2k,k,k-1) (Schonheim), no la cota ingenua.",
    "La obstruccion de Steiner aparece en k=3 (S(2,3,6) no existe: "
    "exceso 1, minimo 6, unico objeto con Aut de orden 24 (C2 x A4) y "
    "estructura de 3-ciclo de pares) y desaparece en k=4 (SQS(8)=AG(3,2) "
    "existe: minimo 14, Aut 1344).",
    "tau3(E) satura el techo individual n-k+3 en los tres minimos (k=3: 6=n; "
    "k=4: 7=n-1), y la suma dual satura n+6 (k=3 y k=4: 12 y 14=delta 0); "
    "en k=2 el umbral 3>k=2 da caso degenerado (suma 12 < B=14).",
    "El espectro W* separa familias: K8^4 y E14 comparten |W*|=8 y patron "
    "(0,1^7), pero D=6 vs 1 (tau_box 13 vs 8); el par (W*, tau_box, D) es "
    "el invariante emparejado de la familia.",
    "D crece con k en los minimos (D=-2,0,1 para k=2,3,4) y senala el "
    "desajuste entre cubrimiento 3-fold y caja transversal."
]
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
for r in out["tabla_familia"]:
    print(r)
print("k3 aut:", aut3, "order_dist:", dict(order_dist), "rep_pairs:", rep_pairs)
print("k4 aut:", aut4, "sec", aut4_sec)

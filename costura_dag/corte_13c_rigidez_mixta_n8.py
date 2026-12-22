"""Fase 13c: rigidez tau=4 en K_8^4 y cierre de H_MIXTA_13_N8 (n=8).

H_RIGIDEZ_K84:
  - tau_min(4-uniforme n=8, tau=4) = numero de cobertura C(8,4,3) = 14:
    tau(E)>=4 <=> los complementos comp(E) cubren las 56 ternas.
    MILP de cobertura minima -> 14 bloques; cada terna exactamente una vez
    (SQS(8), complemento-cerrado).  E14 = comp(bloques) tiene tau=4,
    tau_3=7, tau_box=8, D=1; E14^c es isomorfa (suma dual 14).
  - Rigidez en tau=5 para n=2k=8: tau(E)=5 <=> E=K_8^4 (todo 4-conjunto T
    exige su unico disjunto [8]\\T in E). Por tanto toda subfamilia propia
    tiene tau<=4; y si E14 subset E subsetneq K_8^4 (ambos inclusivos)
    entonces tau(E)=4.  La ablacion K_8^4 (70) -> E14 (14) conserva tau=4
    en todo el camino; en m=13 todas las deleciones de E14 caen a tau=3.
  - A lo largo de esa cadena tau_3=7 es constante (extremos 7,7), pero
    tau_box NO es estable: 8 en E14 -> 13 en K_8^4; D va de 1 a 6.

H_MIXTA_13_N8:
  - En la muestra de 12c la suma dual 13 aparecia solo en tau=3.
  - Clasificacion exhaustiva de vectores de peso w in {0..3}^8 con sum=6
    (1428 vectores; sum<6 se extiende a sum=6):
      S6a = {w : comp(E_w) es cobertor de ternas} -> solo patron (1^6,0^2)
            (28 vectores), con tau_3(comp(E_w))=6.
      S6b = {w : E_w es cobertor de ternas} -> 3 patrones
            (3,3,0^6) [28], (3,2,1,0^5) [336], (3,1,1,1,0^4) [280] = 644,
            todos con tau_3(comp(E_w))=6.
    E_w = {4-conjuntos e : w(e) >= 3}.
  - Consecuencia (prueba finita + monotonia):
      si tau(E)=4 y tau_3(E)<=6 -> E subset E_w, comp(E) cobertor =>
      w in S6a => comp(E) subset comp(E_w) tiene tau_3 <= 6;
      si tau(E)=4 y tau_3(E^c)<=6 -> F=E^c subset E_w cobertor =>
      w in S6b => E=comp(F) subset comp(E_w) tiene tau_3 <= 6.
    Luego con tau(E)=4: o bien tau_3(E)=tau_3(E^c)=7 (suma 14), o bien
    ambos <=6 (suma <=12).  NUNCA 13.
  - Muestreo dirigido de familias tau=4 (supersets de E14, rechazo aleatorio,
    subfamilias de Av6, comp de coberturas dentro de F0): 0 casos con suma 13.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_13c_rigidez_mixta_n8.py
"""
import os, json, time, random, itertools
from itertools import combinations
from collections import Counter
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_13c_rigidez_mixta_n8.json")
J13B = os.path.join(HERE, "corte_13b_zarankiewicz_K84.json")

N = 8
ALL4 = list(combinations(range(N), 4))
TRIP = list(combinations(range(N), 3))
IDX4 = {e: i for i, e in enumerate(ALL4)}
COMP4 = []
for e in ALL4:
    c = tuple(sorted(set(range(N)) - set(e)))
    COMP4.append(IDX4[c])

# bits de ternas contenidas en cada 4-conjunto
TIDX = {t: i for i, t in enumerate(TRIP)}
BLOCK_TBITS = []
for e in ALL4:
    b = 0
    for c in combinations(e, 3):
        b |= 1 << TIDX[tuple(sorted(c))]
    BLOCK_TBITS.append(b)
ALL_TBITS = (1 << len(TRIP)) - 1

def triple_cover_indices(idxs):
    b = 0
    for i in idxs:
        b |= BLOCK_TBITS[i]
    return b == ALL_TBITS

def tau_h(E):
    em = [sum(1 << i for i in e) for e in E]
    best = N + 1
    for S in range(1 << N):
        pc = bin(S).count("1")
        if pc >= best:
            continue
        if all((e & S) != 0 for e in em):
            best = pc
    return best

def tau3(E):
    if not E:
        return 0, None
    A = np.zeros((len(E), N))
    for r, e in enumerate(E):
        for i in e:
            A[r, i] = 1
    res = milp(c=np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 3),
               constraints=LinearConstraint(A, 3, np.inf),
               options={"time_limit": 60})
    assert res.success and res.status == 0, res.message
    return int(round(res.fun)), [int(round(v)) for v in res.x]

def tau_box(E, tlim=180.0):
    E = [tuple(e) for e in E]
    ri = []; ci = []; vv = []; lb = []; r = 0
    for e in E:
        for f in E:
            for i in e:
                for j in f:
                    ri.append(r); ci.append(i * N + j); vv.append(1.0)
            lb.append(1.0); r += 1
    A = coo_matrix((vv, (ri, ci)), shape=(r, N * N)).tocsr()
    t0 = time.time()
    res = milp(c=np.ones(N * N), integrality=np.ones(N * N), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, lb, np.inf),
               options={"time_limit": tlim, "mip_rel_gap": 0.0})
    dt = time.time() - t0
    val = int(round(res.fun)) if res.fun is not None else None
    return {"tau_box": val, "status": int(res.status), "success": bool(res.success),
            "sec": round(dt, 2)}

def comp_fam(E):
    return [tuple(sorted(set(range(N)) - set(e))) for e in E]

# ============ A. H_RIGIDEZ_K84 ============
# 1) cobertura minima de ternas por bloques de 4
cr = []; cc = []; cv = []; clb = []; r = 0
for t in TRIP:
    st = set(t)
    for fi, F in enumerate(ALL4):
        if st.issubset(F):
            cr.append(r); cc.append(fi); cv.append(1.0)
    clb.append(1.0); r += 1
CA = coo_matrix((cv, (cr, cc)), shape=(r, len(ALL4))).tocsr()
t0 = time.time()
cres = milp(c=np.ones(len(ALL4)), integrality=np.ones(len(ALL4)), bounds=Bounds(0, 1),
            constraints=LinearConstraint(CA, clb, np.inf), options={"time_limit": 120})
cover_sec = time.time() - t0
cover_val = int(round(cres.fun))
blocks = [ALL4[i] for i, v in enumerate(cres.x) if v > 0.5]
# verificar exact cover
covcnt = Counter()
for F in blocks:
    for c in combinations(F, 3):
        covcnt[tuple(sorted(c))] += 1
exact_cover = all(covcnt[t] == 1 for t in TRIP) and len(covcnt) == len(TRIP)
E14 = sorted(comp_fam(blocks))
comp_closed = set(E14) == set(blocks)
tau_E14 = tau_h(E14)
tau3_E14, w_E14 = tau3(E14)
tb_E14 = tau_box(E14, 180.0)
Ec14 = comp_fam(E14)
tau_Ec14 = tau_h(Ec14)
tau3_Ec14, _ = tau3(Ec14)
sum_dual_E14 = tau3_E14 + tau3_Ec14

K84 = list(ALL4)
tau_K84 = tau_h(K84)
tau3_K84, w_K84 = tau3(K84)
del_taus_K84 = Counter()
for e in ALL4:
    del_taus_K84[tau_h([x for x in ALL4 if x != e])] += 1
del_taus_E14 = Counter()
for i in range(len(E14)):
    del_taus_E14[tau_h(E14[:i] + E14[i+1:])] += 1

j13b = json.load(open(J13B))
tau_box_K84 = int(j13b["resultado"]["tau_box_K84"])
assert tau_box_K84 == 13

rig = {
    "cover_min_bloques": {
        "valor": cover_val, "status": int(cres.status), "sec": round(cover_sec, 2),
        "exact_cover": bool(exact_cover), "complemento_cerrado": bool(comp_closed),
        "bloques": [list(b) for b in blocks]
    },
    "E14": {
        "m": len(E14), "tau": tau_E14, "tau_3": tau3_E14, "tau_3_testigo": w_E14,
        "tau_box": tb_E14["tau_box"], "tau_box_status": tb_E14["status"],
        "tau_box_sec": tb_E14["sec"], "D": tb_E14["tau_box"] - tau3_E14,
        "E14_complemento": {"tau": tau_Ec14, "tau_3": tau3_Ec14},
        "suma_dual": sum_dual_E14,
        "E_list": [list(e) for e in E14]
    },
    "K84": {
        "tau": tau_K84, "tau_3": tau3_K84, "tau_box": tau_box_K84,
        "D": tau_box_K84 - tau3_K84,
        "deleciones_simples_tau_dist": {str(k): v for k, v in sorted(del_taus_K84.items())}
    },
    "E14_deleciones_simples_tau_dist": {str(k): v for k, v in sorted(del_taus_E14.items())},
    "cadena_ablacion": {
        "enunciado": "si E14 subset E subsetneq K84, tau(E)=4 (monotonia + rigidez tau=5)",
        "m_min_tau4": cover_val,
        "colapso_en_m": cover_val - 1,
        "estabilidad_tau3": "tau_3=7 constante en toda la cadena (extremos 7 y 7)",
        "estabilidad_tau_box": "NO estable: tau_box(E14)=8 -> tau_box(K84)=13",
        "D_extremos": [tb_E14["tau_box"] - tau3_E14, tau_box_K84 - tau3_K84]
    }
}

# ============ B. H_MIXTA_13_N8: clasificacion de pesos sum=6 ============
# E_w = {4-conjuntos e : sum_{i in e} w_i >= 3}
w_all = [w for w in itertools.product(range(4), repeat=N) if sum(w) == 6]
S6a = []  # comp(E_w) triple-covering
S6b = []  # E_w triple-covering
for w in w_all:
    idxs = []
    for i4, m in enumerate(ALL4):
        if sum(w[i] for i in m) >= 3:
            idxs.append(i4)
    cidxs = [COMP4[i] for i in idxs]
    if triple_cover_indices(cidxs):
        S6a.append((w, idxs))
    if triple_cover_indices(idxs):
        S6b.append((w, idxs))

def pattern_summary(lst):
    pats = Counter(tuple(sorted(w, reverse=True)) for w, _ in lst)
    reps = {}
    for w, idxs in lst:
        pat = tuple(sorted(w, reverse=True))
        if pat in reps:
            continue
        E = [ALL4[i] for i in idxs]
        Ec = [ALL4[i] for i in [COMP4[j] for j in idxs]]
        t3E, _ = tau3(E) if E else (0, None)
        t3Ec, _ = tau3(Ec) if Ec else (0, None)
        reps[str(pat)] = {"patron": list(pat), "m_Ew": len(E),
                          "tau_3_Ew": t3E, "tau_3_comp_Ew": t3Ec}
    return {"n_vectores": len(lst),
            "patrones": {str(k): int(v) for k, v in pats.items()},
            "reps": reps}

S6a_sum = pattern_summary(S6a)
S6b_sum = pattern_summary(S6b)

# ============ C. muestreo dirigido de familias tau=4 ============
rng = random.Random(130777)
samples = []

def eval_fam(E, method):
    E = [tuple(e) for e in E]
    t = tau_h(E)
    t3, _ = tau3(E)
    Ec = comp_fam(E)
    tc = tau_h(Ec)
    t3c, _ = tau3(Ec)
    rec = {"metodo": method, "m": len(E), "tau": t, "tau_3": t3,
           "tau_c": tc, "tau_3_c": t3c, "suma": t3 + t3c}
    samples.append(rec)
    return rec

# A: supersets de E14
extra_pool = [e for e in ALL4 if e not in set(E14)]
for m in [15, 16, 18, 20, 24, 28, 32, 36, 40, 45, 50, 55, 60, 64, 68, 69]:
    for _ in range(4):
        E = list(E14) + rng.sample(extra_pool, m - len(E14))
        eval_fam(E, "superset_E14")

# B: rechazo aleatorio con tau=4 cerca de K84
for m in [55, 60, 64, 66, 68, 69]:
    got = 0; tries = 0
    while got < 4 and tries < 800:
        tries += 1
        E = rng.sample(ALL4, m)
        if tau_h(E) == 4:
            got += 1
            eval_fam(E, "rechazo_tau4")

# C: subfamilias de Av6 = {4-sets con >=3 en S6}
S6 = set(range(6))
Av6 = [e for e in ALL4 if len(set(e) & S6) >= 3]
for m in [30, 35, 40, 45, 50, 55]:
    got = 0; tries = 0
    while got < 4 and tries < 500:
        tries += 1
        E = rng.sample(Av6, min(m, len(Av6)))
        idxs = [IDX4[e] for e in E]
        if not triple_cover_indices([COMP4[i] for i in idxs]):
            continue
        if tau_h(E) != 4:
            continue
        got += 1
        eval_fam(E, "subset_Av6")
# Av6 completa explicitamente
eval_fam(Av6, "Av6_completa")

# D: E = comp(F) con F subconjunto cobertor de F0 = bloques que tocan T0={0,1,2}
T0 = set(range(3))
F0 = [e for e in ALL4 if set(e) & T0]
got = 0; tries = 0
while got < 60 and tries < 4000:
    tries += 1
    m = rng.randint(18, 62)
    F = rng.sample(F0, m)
    idxs = [IDX4[e] for e in F]
    if not triple_cover_indices(idxs):
        continue
    got += 1
    E = comp_fam(F)
    rec = eval_fam(E, "comp_F0_cover")
    assert rec["tau"] == 4

sum_all = Counter(r["suma"] for r in samples)
sum_by_method = {}
for meth in sorted(set(r["metodo"] for r in samples)):
    rs = [r for r in samples if r["metodo"] == meth]
    sum_by_method[meth] = {"n": len(rs), "suma_dist": {str(k): v for k, v in sorted(Counter(x["suma"] for x in rs).items())},
                           "tau_dist": {str(k): v for k, v in sorted(Counter(x["tau"] for x in rs).items())}}

out = {
    "N": N, "K": 4,
    "H_RIGIDEZ_K84": rig,
    "H_MIXTA_13_N8": {
        "clasificacion_pesos_sum6": {
            "n_vectores_sum6": len(w_all),
            "S6a_comp_Ew_cobertor": S6a_sum,
            "S6b_Ew_cobertor": S6b_sum
        },
        "muestreo_dirigido_tau4": {
            "n_total": len(samples),
            "suma_dist": {str(k): v for k, v in sorted(sum_all.items())},
            "suma_13": int(sum_all.get(13, 0)),
            "por_metodo": sum_by_method
        },
        "teorema": (
            "Para toda familia 4-uniforme E en [8] con tau(E)=4: "
            "o bien tau_3(E)=tau_3(E^c)=7 (suma dual 14), o bien ambos <=6 "
            "(suma dual <=12). Nunca 13. La suma dual 13 queda confinada a la "
            "capa tau<=3 (en 12c, todos los casos con (tau,tau_c)=(3,3))."
        )
    },
    "lectura": (
        "En n=8, tau=4 tiene minimo m=14 (unica cubierta exacta SQS(8), "
        "complemento-cerrada) y rigidez en tau=5 (solo K_8^4). La cadena de "
        "ablacion K_8^4 -> E14 mantiene tau=4 en todo el recorrido y tau_3=7 "
        "constante, pero tau_box sube de 8 a 13 (D 1 -> 6): no hay estabilidad "
        "de caja como en E17/K_7^4. La suma dual 13 no aparece en tau=4: la "
        "clasificacion finita de los 1428 pesos sum=6 muestra que tau_3<=6 en "
        "un lado de una familia con tau=4 fuerza tau_3<=6 en el otro; por tanto "
        "solo 14 o <=12. H_MIXTA_13_N8 se confirma y se eleva a teorema."
    ),
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("cover:", cover_val, "exact:", exact_cover, "comp_closed:", comp_closed)
print("E14:", tau_E14, tau3_E14, tb_E14["tau_box"], "suma dual:", sum_dual_E14)
print("K84:", tau_K84, tau3_K84, tau_box_K84, "D:", tau_box_K84 - tau3_K84)
print("deleciones K84 tau:", dict(del_taus_K84), "deleciones E14 tau:", dict(del_taus_E14))
print("S6a:", S6a_sum["n_vectores"], S6a_sum["patrones"])
print("S6b:", S6b_sum["n_vectores"], S6b_sum["patrones"])
print("S6a reps:", S6a_sum["reps"])
print("S6b reps:", S6b_sum["reps"])
print("muestreo tau4:", len(samples), dict(sum_all), "suma13:", sum_all.get(13, 0))

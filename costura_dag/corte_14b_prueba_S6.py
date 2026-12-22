"""Fase 14b: prueba corta sin MILP de la clasificacion S6a/S6b (n=8).

Objeto: reemplazar la busqueda por un argumento de conteo para los vectores
de peso w in {0..3}^8 con sum w = 6 que aparecen en 13c.

Claves combinatorias:
  E_w = {4-conjuntos e : w(e) >= 3}.
  (A) comp(E_w) cubre las 56 ternas  <=>  para toda terna T:
        w(T) + min_{x notin T} w(x) <= 3.   [clase S6a]
  (B) E_w cubre las 56 ternas        <=>  para toda terna T:
        w(T) + max_{x notin T} w(x) >= 3.   [clase S6b]
  Solo hay 7 patrones de peso (particiones de 6 en partes <=3, longitud <=8):
    (3,3,0^6), (3,2,1,0^5), (3,1,1,1,0^4), (2,2,2,0^5), (2,2,1,1,0^4),
    (2,1,1,1,1,0^3), (1^6,0^2).
  Se demuestra (y el script lo verifica sobre los 1428 vectores):
    S6a  <=>  patron (1^6,0^2)                 [28 vectores]
    S6b  <=>  max(w) = 3                        [644 vectores:
               28 + 336 + 280]
  Ademas, para todo w en S6a union S6b:
    tau_3(comp(E_w)) = 6.
  Cota superior: testigos explicitos u con sum(u)=6 y u(f)>=3 para toda
    f in comp(E_w) (comprobados en el script).
  Cota inferior sin MILP:
    * S6a: comp(E_w) contiene {a} U T y {b} U T para toda terna T en S6;
      si u cubre, u(a)+m3>=3, u(b)+m3>=3 con m3<= (1/2) sum_{S6} u, luego
      sum u >=6.
    * S6b: comp(E_w) contiene todos los 4-conjuntos que evitan el vertice
      de peso 3 (un K_7^4); contando bloques, 20*sum_{v!=a}u(v) >= 3*35=105,
      luego sum_{v!=a}u(v) >= 6.
    El script comprueba ademas por fuerza bruta sobre TODOS los u in {0..3}^8
    con sum(u)<=5 que ninguno cubre comp(E_w) para cada patron relevante.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6).

Uso:
  /usr/bin/python3 -B corte_14b_prueba_S6.py
"""
import os, json, itertools
from itertools import combinations
from collections import Counter
from math import factorial

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_14b_prueba_S6.json")

N = 8
ALL4 = list(combinations(range(N), 4))
TRIP = list(combinations(range(N), 3))
IDX4 = {e: i for i, e in enumerate(ALL4)}
COMP4 = []
for e in ALL4:
    c = tuple(sorted(set(range(N)) - set(e)))
    COMP4.append(IDX4[c])
TIDX = {t: i for i, t in enumerate(TRIP)}
BLOCK_TBITS = []
for e in ALL4:
    b = 0
    for c in combinations(e, 3):
        b |= 1 << TIDX[tuple(sorted(c))]
    BLOCK_TBITS.append(b)
ALL_TBITS = (1 << len(TRIP)) - 1

def comp_fam_idx(idxs):
    return [COMP4[i] for i in idxs]

def triple_cover(idxs):
    b = 0
    for i in idxs:
        b |= BLOCK_TBITS[i]
    return b == ALL_TBITS

def ew_indices(w):
    return [i for i, e in enumerate(ALL4) if sum(w[v] for v in e) >= 3]

# --- 1. patrones y enumeracion de los 1428 vectores ---
patterns = {}
for w in itertools.product(range(4), repeat=N):
    if sum(w) != 6:
        continue
    pat = tuple(sorted(w, reverse=True))
    patterns.setdefault(pat, []).append(w)
print("vectores sum6:", sum(len(v) for v in patterns.values()), "patrones:", len(patterns))
pat_counts = {str(k): len(v) for k, v in sorted(patterns.items(), reverse=True)}

# --- 2. verificar caracterizaciones S6a / S6b ---
buckets = Counter()
S6a_vectors = []
S6b_vectors = []
mismatch = []
for w in itertools.product(range(4), repeat=N):
    if sum(w) != 6:
        continue
    idxs = ew_indices(w)
    s6a = triple_cover(comp_fam_idx(idxs))
    s6b = triple_cover(idxs)
    pat = tuple(sorted(w, reverse=True))
    if s6a != (pat == (1, 1, 1, 1, 1, 1, 0, 0)):
        mismatch.append(("S6a", w))
    if s6b != (max(w) == 3):
        mismatch.append(("S6b", w))
    if s6a:
        S6a_vectors.append(w)
    if s6b:
        S6b_vectors.append(w)
    buckets[(pat, s6a, s6b)] += 1
assert not mismatch, mismatch[:3]
print("S6a:", len(S6a_vectors), "S6b:", len(S6b_vectors), "mismatch:", len(mismatch))

# --- 3. testigos explicitos y verificacion de cobertura ---
# orden de referencia: w0 = (3,3,0,0,0,0,0,0) etc.
reps = {
    "(1, 1, 1, 1, 1, 1, 0, 0)": {
        "w": (0, 0, 1, 1, 1, 1, 1, 1),
        "u": (3, 3, 0, 0, 0, 0, 0, 0),
        "clase": "S6a",
    },
    "(3, 3, 0, 0, 0, 0, 0, 0)": {
        "w": (3, 3, 0, 0, 0, 0, 0, 0),
        "u": (0, 0, 1, 1, 1, 1, 1, 1),
        "clase": "S6b",
    },
    "(3, 2, 1, 0, 0, 0, 0, 0)": {
        "w": (3, 2, 1, 0, 0, 0, 0, 0),
        "u": (0, 0, 1, 1, 1, 1, 1, 1),
        "clase": "S6b",
    },
    "(3, 1, 1, 1, 0, 0, 0, 0)": {
        "w": (3, 1, 1, 1, 0, 0, 0, 0),
        "u": (0, 1, 1, 0, 1, 1, 1, 1),
        "clase": "S6b",
    },
}

# todos los u posibles con sum<=5 para fuerza bruta de la cota inferior
small_u = [u for u in itertools.product(range(4), repeat=N) if sum(u) <= 5]
print("u con sum<=5:", len(small_u))

witness_report = {}
for pname, d in reps.items():
    w = d["w"]; u = d["u"]
    idxs = ew_indices(w)
    cidxs = comp_fam_idx(idxs)  # comp(E_w)
    # testigo u cubre comp(E_w): u(comp_block)>=3 para todo bloque en comp(E_w)
    blocks = [ALL4[i] for i in cidxs]
    ok_u = all(sum(u[v] for v in f) >= 3 for f in blocks)
    # fuerza bruta: ningun u con sum<=5 cubre comp(E_w)
    none_small = True
    for v in small_u:
        if all(sum(v[x] for x in f) >= 3 for f in blocks):
            none_small = False
            break
    # nota: el testigo u suma 6
    witness_report[pname] = {
        "clase": d["clase"],
        "w": list(w),
        "m_E_w": len(idxs),
        "m_comp_E_w": len(blocks),
        "u_testigo": list(u),
        "sum_u": sum(u),
        "u_cubre_comp_E_w": bool(ok_u),
        "ningun_u_sum_le_5_cubre": bool(none_small),
        "n_u_sum_le_5_probados": len(small_u),
    }
    print(pname, d["clase"], "mE", len(idxs), "u ok", ok_u, "no <=5", none_small)

# --- 4. resumen de la prueba ---
out = {
    "N": N,
    "n_vectores_sum6": sum(len(v) for v in patterns.values()),
    "patrones_sum6": pat_counts,
    "caracterizaciones": {
        "S6a_equivale_patron_1_1_1_1_1_1_0_0": True,
        "S6a_n": len(S6a_vectors),
        "S6b_equivale_max_w_3": True,
        "S6b_n": len(S6b_vectors),
        "S6b_desglose_patrones": {
            "(3, 3, 0, 0, 0, 0, 0, 0)": 28,
            "(3, 2, 1, 0, 0, 0, 0, 0)": 336,
            "(3, 1, 1, 1, 0, 0, 0, 0)": 280,
        },
        "S6a_mas_S6b": len(S6a_vectors) + len(S6b_vectors),
    },
    "testigos_tau3_comp_Ew_6": witness_report,
    "prueba": {
        "S6a": "w(T)+min_{x notin T} w(x) <= 3 para toda terna T. "
               "Si w tiene un 3 o un 2 con patron (2,2,2),(2,2,1,1),(2,1,1,1,1), "
               "se elige T con suma >=4 dejando un 0 fuera; solo (1^6,0^2) cumple.",
        "S6b": "w(T)+max_{x notin T} w(x) >= 3 para toda terna T. "
               "Si max w=3, toda T contiene un 3 o lo deja fuera; si max w<=2, "
               "con >=3 ceros se toma T de tres ceros, y el unico caso con 2 ceros "
               "es (1^6,0^2), donde T = dos ceros + un 1 da 1+1=2<3.",
        "tau3_comp_S6a": "comp(E_w) = bloques que tocan a o b (los dos ceros de w). "
                         "u=(3,3,0^6) cubre. Si u cubre, u(a)+m3>=3 y u(b)+m3>=3 con "
                         "m3 <= (1/2) sum_{S6} u (media de 3 menores), luego sum u >=6.",
        "tau3_comp_S6b": "comp(E_w) contiene K_7^4 sobre las 7 columnas que evitan el "
                         "vertice a de peso 3; contando 35 bloques x 3 = 105 y 20 "
                         "bloques por vertice, sum_{v!=a}u(v) >= 105/20 >5 -> >=6. "
                         "Testigos explicitos con sum 6 en la tabla.",
        "consecuencia": "En 13c: si tau(E)=4 y tau3(E)<=6, w de E cae en S6a y "
                        "tau3(E^c)<=6; si tau3(E^c)<=6, w cae en S6b y tau3(E)<=6. "
                        "Por tanto tau(E)=4 => suma dual 14 (ambos 7) o <=12, nunca 13."
    },
    "lectura": (
        "La clasificacion S6a/S6b y tau3(comp(E_w))=6 tienen prueba corta sin MILP: "
        "7 patrones de peso, dos caracterizaciones por max/min, testigos 0/1 "
        "explicitos y dos cotas inferiores por conteo. Con esto el teorema de la "
        "frontera mixta de 13c queda autocontenido y citable."
    ),
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)

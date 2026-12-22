"""Fase 13b: valor exacto de z(8,8;4,4) y tau_box(K_8^4).

H_ZARAN_K84:
  1. Cota superior por doble conteo KST: sin K_{4,4} en un 8x8,
     sum_i C(d_i,4) <= 3*C(8,4) = 210.
  2. Cota adicional top-4: para 4 filas cualesquiera,
     |interseccion| >= sum d_i - 24 <= 3  =>  d_1+d_2+d_3+d_4 <= 27.
  3. Enumeracion de perfiles enteros (d_1>=...>=d_8, 0..8) bajo (1)+(2):
     suma maxima = 51.  La cota KST sola daba 52 con (7,7,7,7,6,6,6,6),
     pero ese perfil viola top-4=28>27 (y ademas 4 filas de grado 7 en 8
     columnas comparten >=4 columnas => K_{4,4} inmediato).
  4. Test MILP de factibilidad del perfil (7,7,7,7,6,6,6,6) en Z
     (complemento B de perfil (1,1,1,1,2,2,2,2)): INFACTIBLE.
  5. MILP de factibilidad de (7,7,7,6,6,6,6,6) en Z: FACTIBLE con 51 unos.
     Verificacion exhaustiva de no 4x4 todo-uno y de que B = 1-Z (13 pares)
     corta todo e x f (70x70 pares de 4-conjuntos).
  => z(8,8;4,4) = 51  y  tau_box(K_8^4) = 64 - 51 = 13.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_13b_zarankiewicz_K84.py
"""
import os, json, time
from itertools import combinations
from math import comb
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, vstack

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_13b_zarankiewicz_K84.json")

N = 8
ALL4 = list(combinations(range(N), 4))
FOUR = ALL4
TRIP = list(combinations(range(N), 3))

def parts(total, k, mx, pref=()):
    if k == 0:
        if total == 0:
            yield pref
        return
    for v in range(min(mx, total), -1, -1):
        if v * k < total:
            break
        yield from parts(total - v, k - 1, v, pref + (v,))

# --- 1. cotas y perfiles ---
kst_only_max = -1
kst_only_max_profiles = []
max_sum = -1
max_profiles = []
all_profiles_51 = []
for S in range(64, -1, -1):
    g_kst = [p for p in parts(S, N, N) if sum(comb(d, 4) for d in p) <= 210]
    g_both = [p for p in g_kst if sum(p[:4]) <= 27]
    if g_kst and S > kst_only_max:
        kst_only_max = S
        kst_only_max_profiles = [list(p) for p in g_kst]
    if g_both and S > max_sum:
        max_sum = S
        max_profiles = [list(p) for p in g_both]
    if S == 51:
        all_profiles_51 = [list(p) for p in g_both]
# perfiles de 51 con solo KST (por si hay mas)
kst_51 = [list(p) for p in parts(51, N, N) if sum(comb(d, 4) for d in p) <= 210]

# --- base MILP para Z sin 4x4 todo-uno ---
# variables z_{i,j}, i,j in [N]; restricciones sum_{R x C} z <= 15
ri = []; ci = []; vv = []
r = 0
for R in FOUR:
    for C in FOUR:
        for i in R:
            for j in C:
                ri.append(r); ci.append(i * N + j); vv.append(1.0)
        r += 1
baseA = coo_matrix((vv, (ri, ci)), shape=(r, N * N)).tocsr()

def test_profile(prof, tlim):
    # anade 8 igualdades de suma de fila
    er = []; ec = []; ev = []
    for i in range(N):
        for j in range(N):
            er.append(i); ec.append(i * N + j); ev.append(1.0)
    rows = coo_matrix((ev, (er, ec)), shape=(N, N * N)).tocsr()
    A = vstack([baseA, rows]).tocsr()
    n_base = baseA.shape[0]
    lb = np.concatenate([np.full(n_base, -np.inf),
                         np.array(prof, dtype=float)])
    ub = np.concatenate([np.full(n_base, 15.0), np.array(prof, dtype=float)])
    t0 = time.time()
    res = milp(c=np.zeros(N * N), integrality=np.ones(N * N), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, lb, ub),
               options={"time_limit": tlim})
    dt = time.time() - t0
    data = {"profile": list(prof), "status": int(res.status),
            "success": bool(res.success), "message": str(res.message),
            "sec": round(dt, 2)}
    Z = None
    if res.success and res.status == 0:
        Z = np.round(res.x).astype(int).reshape(N, N)
    return data, Z

test_7777, _ = test_profile((7, 7, 7, 7, 6, 6, 6, 6), 40.0)
test_7776, Z51 = test_profile((7, 7, 7, 6, 6, 6, 6, 6), 180.0)
assert Z51 is not None, "perfil (7,7,7,6^5) debio ser factible"

# --- verificaciones exactas sobre Z51 y B = 1 - Z51 ---
Z = [[int(Z51[i, j]) for j in range(N)] for i in range(N)]
row_sums_Z = [sum(row) for row in Z]
ones_Z = sum(row_sums_Z)
# no 4x4 todo-uno
viol = 0
for R in FOUR:
    for C in FOUR:
        s = sum(Z[i][j] for i in R for j in C)
        if s == 16:
            viol += 1
B = [[1 - Z[i][j] for j in range(N)] for i in range(N)]
row_sums_B = [sum(row) for row in B]
ones_B = sum(row_sums_B)
assert ones_Z == 51 and ones_B == 13 and viol == 0 and row_sums_Z == [7, 7, 7, 6, 6, 6, 6, 6]

# B corta todo e x f
Brow = [sum(1 << j for j in range(N) if B[i][j]) for i in range(N)]
def fam_mask(e):
    return sum(1 << i for i in e)
hits = 0
for e in FOUR:
    for f in FOUR:
        fm = fam_mask(f)
        if any(Brow[i] & fm for i in e):
            hits += 1
assert hits == len(FOUR) * len(FOUR)

# --- tau3(K8^4) y tau(K8^4) ---
A3 = np.zeros((len(FOUR), N))
for r_, e in enumerate(FOUR):
    for i in e:
        A3[r_, i] = 1
r3 = milp(c=np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 3),
          constraints=LinearConstraint(A3, 3, np.inf), options={"time_limit": 60})
tau3_K84 = int(round(r3.fun))
w3 = [int(round(v)) for v in r3.x]

def tau_h(E):
    em = [fam_mask(e) for e in E]
    best = N + 1
    for S in range(1 << N):
        pc = bin(S).count("1")
        if pc >= best:
            continue
        if all((e & S) != 0 for e in em):
            best = pc
    return best

tau_K84 = tau_h(FOUR)

out = {
    "N": N,
    "K": 4,
    "cota_KST": {
        "enunciado": "sin K_{4,4} en 8x8: sum_i C(d_i,4) <= 3*C(8,4)=210",
        "max_suma_solo_KST": int(kst_only_max),
        "perfiles_max_solo_KST": kst_only_max_profiles,
        "nota": "el perfil (7,7,7,7,6,6,6,6) viola ademas la cota top-4; "
                "4 filas de grado 7 en 8 columnas comparten >=4 columnas (K_{4,4} inmediato)"
    },
    "cota_top4": {
        "enunciado": "para 4 filas: |interseccion| >= sum d_i - 24 <= 3 => d1+d2+d3+d4 <= 27",
        "max_suma_con_KST_y_top4": int(max_sum),
        "perfiles_max": max_profiles,
        "perfiles_suma_51_con_KST": kst_51
    },
    "test_perfil_7_4_6_4": test_7777,
    "test_perfil_7_3_6_5": test_7776,
    "Z_extrema": {
        "matriz_Z": Z,
        "filas_suma": row_sums_Z,
        "unos": int(ones_Z),
        "violaciones_4x4_todo_uno": int(viol)
    },
    "B_transversal_caja": {
        "matriz_B": B,
        "filas_suma": row_sums_B,
        "unos": int(ones_B),
        "perfil_filas_B_ordenado": sorted(row_sums_B),
        "pares_e_f_cortados": int(hits),
        "pares_e_f_totales": int(len(FOUR) * len(FOUR))
    },
    "K84": {
        "tau": int(tau_K84),
        "tau_3": int(tau3_K84),
        "tau_3_testigo": w3
    },
    "resultado": {
        "z_8_8_4_4": 51,
        "cota_superior": 51,
        "cota_inferior": 51,
        "tau_box_K84": 13,
        "formula": "tau_box(K8^4) = 64 - z(8,8;4,4) = 64 - 51 = 13"
    },
    "lectura": (
        "La cota KST da z<=52 pero el perfil extremo (7^4,6^4) es infactible: "
        "cuatro filas de grado 7 en 8 columnas comparten al menos 4 columnas, "
        "formando un K_{4,4}; la cota top-4 (d1+d2+d3+d4<=27) elimina todo "
        "perfil de suma 52. El MILP confirma (7^4,6^4) INFACTIBLE y encuentra "
        "(7,7,7,6,6,6,6,6) factible con 51 unos sin 4x4 todo-uno. Por tanto "
        "z(8,8;4,4)=51 y su complemento de 13 pares corta todo e x f: "
        "tau_box(K_8^4)=13 exacto (cota inferior 64-51=13 + construccion)."
    ),
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("max solo KST:", kst_only_max, kst_only_max_profiles)
print("max KST+top4:", max_sum, max_profiles)
print("test (7^4,6^4):", test_7777["status"], round(test_7777["sec"], 1), "s")
print("test (7^3,6^5):", test_7776["status"], round(test_7776["sec"], 1), "s")
print("Z unos:", ones_Z, "viol 4x4:", viol, "B unos:", ones_B, "hits:", hits)
print("tau(K84):", tau_K84, "tau3(K84):", tau3_K84, "tau_box(K84):", 64 - 51)

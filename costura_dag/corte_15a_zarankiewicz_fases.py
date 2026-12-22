"""Fase 15a: tabla de fases Zarankiewicz z(n,n;k,k) y tau_box(K_n^k)=n^2-z.

Nuevos valores exactos certificados:
  - z(8,8;3,3) = 42  (prueba de conteo nueva + testigo explicito de 42 unos)
        tau_box(K_8^3) = 64 - 42 = 22.
    Cota: KST Sigma C(d_i,3) <= 2*C(8,3)=112 deja para suma >=43 solo el
    perfil (6,6,6,5,5,5,5,5) en suma 43 (y ninguno en >=44). Ese perfil
    es imposible: en B=1-Z los grados pasan a (2^3,3^5) en filas y
    columnas. Las tres filas B-grado 2, P1,P2,P3, deben tener union U de
    tamano 6 (toda terna de filas B tiene union >=6). Cualquier fila
    B-grado 3, Q, cumple |Q ∩ (P_i U P_j)| <= 1 para todo par, luego
    |Q ∩ U| <= 1; las cinco Q dan <=5 incidencias en U. Por columnas,
    cada columna de U ya tiene una incidencia de P; el perfil de columnas
    de B es (2^3,3^5), asi que en U hay a lo sumo 3 columnas de grado 2 y
    la suma de grados en U es >= 3*2+3*3=15, dando >=15-6=9 incidencias
    de las Q en U. Contradiccion 9 > 5.
  - z(7,7;4,4) = 42 = 49 - tau_box(K_7^4):
    KST Sigma C(d_i,4) <= 3*C(7,4)=105 no admite ningun perfil de suma
    >=43; testigo J-I (42 unos, sin 4x4 todo-uno porque 4+4>7).
  - z(8,8;4,4)=51 se toma del certificado de 13b (Z del JSON) y
    z(7,7;3,3)=33 del certificado de 13a (B del JSON, Z=1-B).

Valores nuevos chicos por MILP exacto:
  k=3: z(3)=8, z(4)=13, z(5)=20, z(6)=26, ...
  k=4: z(4)=15, z(5)=22, z(6)=31, ...
  k=2: z(3)=6, z(4)=9, z(5)=12, z(6)=16, z(7)=21.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_15a_zarankiewicz_fases.py
"""
import os, json, time, itertools
from itertools import combinations
from math import comb
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_15a_zarankiewicz_fases.json")
J13A = os.path.join(HERE, "corte_13a_reclasifica_bipartita.json")
J13B = os.path.join(HERE, "corte_13b_zarankiewicz_K84.json")

def z_milp(n, k, tlim=60.0):
    NR = list(combinations(range(n), k))
    ri = []; ci = []; vv = []; row = 0
    for R in NR:
        for C in NR:
            for i in R:
                for j in C:
                    ri.append(row); ci.append(i * n + j); vv.append(1.0)
            row += 1
    A = coo_matrix((vv, (ri, ci)), shape=(row, n * n)).tocsr()
    t0 = time.time()
    res = milp(c=-np.ones(n * n), integrality=np.ones(n * n),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.full(row, k * k - 1.0)),
               options={"time_limit": tlim, "mip_rel_gap": 0.0})
    dt = round(time.time() - t0, 2)
    if res.success and res.status == 0:
        Z = np.round(res.x).astype(int).reshape(n, n).tolist()
        return int(round(-res.fun)), Z, dt
    return None, None, dt

def valid_zar(Z, n, k, target):
    if sum(sum(r) for r in Z) != target:
        return False
    if any(v not in (0, 1) for r in Z for v in r):
        return False
    for R in combinations(range(n), k):
        for C in combinations(range(n), k):
            if sum(Z[i][j] for i in R for j in C) == k * k:
                return False
    return True

# --- valores nuevos por MILP ---
milp_specs = [(2, 3), (2, 4), (2, 5), (2, 6), (2, 7),
              (3, 4), (3, 5), (3, 6),
              (4, 4), (4, 5), (4, 6)]
tabla = {}
for k, n in milp_specs:
    val, Z, dt = z_milp(n, k, tlim=60.0 if (n, k) != (7, 2) else 45.0)
    assert val is not None and valid_zar(Z, n, k, val), (n, k, val, dt)
    tabla[f"k{k}_n{n}"] = {
        "k": k, "n": n, "z": val, "tau_box": n * n - val,
        "fuente": "MILP exacto", "sec": dt,
        "perfil_filas": sorted((sum(r) for r in Z), reverse=True),
    }

# --- 13a: z(7,7;3,3)=33 via B de 13a, Z=1-B ---
j13a = json.load(open(J13A))
B7 = j13a["orbita"]["matriz_B"]
Z7 = [[1 - int(B7[i][j]) for j in range(7)] for i in range(7)]
assert valid_zar(Z7, 7, 3, 33)
tabla["k3_n7"] = {"k": 3, "n": 7, "z": 33, "tau_box": 49 - 33,
                  "fuente": "certificado 13a (Z=1-B)",
                  "perfil_filas": sorted((sum(r) for r in Z7), reverse=True)}

# --- 13b: z(8,8;4,4)=51 ---
j13b = json.load(open(J13B))
Z8 = j13b["Z_extrema"]["matriz_Z"]
assert valid_zar(Z8, 8, 4, 51)
tabla["k4_n8"] = {"k": 4, "n": 8, "z": 51, "tau_box": 64 - 51,
                  "fuente": "certificado 13b",
                  "perfil_filas": sorted((sum(r) for r in Z8), reverse=True)}

# --- z(7,7;4,4)=42 por KST + testigo J-I ---
profiles_7_4 = []
for S in range(43, 50):
    for p in itertools.combinations_with_replacement(range(0, 8), 7):
        if sum(p) != S:
            continue
        p = tuple(sorted(p, reverse=True))
        if sum(comb(d, 4) for d in p) <= 3 * comb(7, 4):
            profiles_7_4.append(p)
assert profiles_7_4 == []
Z74 = [[0 if i == j else 1 for j in range(7)] for i in range(7)]
assert valid_zar(Z74, 7, 4, 42)
tabla["k4_n7"] = {"k": 4, "n": 7, "z": 42, "tau_box": 49 - 42,
                  "fuente": "KST (sin perfiles >=43) + testigo J-I",
                  "perfil_filas": [6] * 7}

# --- z(8,8;3,3)=42: prueba de conteo + testigo explicito ---
# 1) perfiles permitidos por KST para suma >=43
profiles_ge43 = []
for S in range(43, 65):
    for p in itertools.combinations_with_replacement(range(0, 9), 8):
        if sum(p) != S:
            continue
        p = tuple(sorted(p, reverse=True))
        if sum(comb(d, 3) for d in p) <= 2 * comb(8, 3):
            profiles_ge43.append((S, p))
solo43 = [p for S, p in profiles_ge43 if S == 43]
assert set(solo43) == {(6, 6, 6, 5, 5, 5, 5, 5)}
assert all(S == 43 for S, _ in profiles_ge43)
# 2) verificacion aritmetica de la contradiccion para (6^3,5^5)
#    B grados fila/col (2^3,3^5); U tiene 6 columnas, a lo sumo 3 de grado 2
cota_incidencias_Q_en_U = 5 * 1            # cinco Q, cada |Q ∩ U| <= 1
cota_incidencias_por_columnas = (3 * 2 + 3 * 3) - 6  # min suma grados U - 6
assert cota_incidencias_Q_en_U == 5
assert cota_incidencias_por_columnas == 9
assert cota_incidencias_por_columnas > cota_incidencias_Q_en_U
# 3) testigo de 42 unos (MILP, verificado sin 3x3 todo-uno)
Z83_witness_rows = [
    "11110111", "01111001", "00111110", "10101011",
    "01001111", "11011010", "10011101", "11101100"]
Z83 = [[int(c) for c in row] for row in Z83_witness_rows]
assert valid_zar(Z83, 8, 3, 42)
tabla["k3_n8"] = {
    "k": 3, "n": 8, "z": 42, "tau_box": 64 - 42,
    "fuente": "cota de conteo (perfil (6^3,5^5) infactible) + testigo de 42",
    "perfil_filas": sorted((sum(r) for r in Z83), reverse=True),
    "perfil_columnas": sorted((sum(Z83[i][j] for i in range(8)) for j in range(8)), reverse=True),
    "testigo_matriz": Z83,
    "prueba_cota": {
        "perfiles_KST_suma_43": [list(p) for p in sorted(set(solo43))],
        "perfiles_KST_suma_44_o_mas": 0,
        "incidencias_Q_en_U_max": cota_incidencias_Q_en_U,
        "incidencias_Q_en_U_min_por_columnas": cota_incidencias_por_columnas,
        "contradiccion": "9 > 5 => perfil (6^3,5^5) infactible => z <= 42"
    }
}

# --- tabla ordenada y verificacion tau_box = n^2 - z ---
rows = sorted(tabla.values(), key=lambda r: (r["k"], r["n"]))
for r in rows:
    assert r["tau_box"] == r["n"] * r["n"] - r["z"]

resumen_k = {}
for k in (2, 3, 4):
    rk = [r for r in rows if r["k"] == k]
    resumen_k[str(k)] = {
        "n": [r["n"] for r in rk],
        "z": [r["z"] for r in rk],
        "tau_box": [r["tau_box"] for r in rk],
    }

out = {
    "N_rango": "k=2: n=3..7; k=3: n=4..8; k=4: n=4..8",
    "identidad": "tau_box(K_n^k) = n^2 - z(n,n;k,k)",
    "tabla": rows,
    "resumen_por_k": resumen_k,
    "nuevos": {
        "z(8,8;3,3)": 42,
        "tau_box(K_8^3)": 22,
        "z(7,7;4,4)": 42,
        "tau_box(K_5^4)": 3,
        "tau_box(K_6^4)": 5,
        "tau_box(K_6^3)": 10,
    },
    "lecturas": [
        "La diagonal no es óptima para k=4 en n<=7: tau_box(K_5^4)=3 < 5, "
        "tau_box(K_6^4)=5 < 6, tau_box(K_7^4)=7 = 2n-7; en n=8 salta a 13.",
        "tau_box(K_n^3) crece 5,10,16,22 en n=5..8; el valor nuevo n=8 es 22.",
        "La cota KST sola es insuficiente en (8,3): deja 43, y la obstrucción "
        "de perfil (6^3,5^5) por doble conteo de incidencias en B la corta a 42.",
        "z(7,7;4,4)=42 coincide con z(8,8;3,3)=42: dos uniformidades distintas "
        "en la misma frontera numerica, con estructuras extremales diferentes."
    ]
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
for r in rows:
    print(f"k={r['k']} n={r['n']}: z={r['z']} tau_box={r['tau_box']} ({r['fuente']})")

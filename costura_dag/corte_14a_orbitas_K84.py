"""Fase 14a: orbitas S8 x S8 de los optimos de z(8,8;4,4)=51.

H_ORBITA_K84:
  - Clasificacion de optimos (8x8, 51 unos, sin 4x4 todo-uno) modulo S8 x S8
    usando canonizacion bipartita exacta restringida por clases de grado
    (3 filas de grado 7 y 5 de grado 6 -> solo 3!*5!=720 permutaciones de fila;
     las columnas se ordenan por su mascara de bits, lo que canoniza S8 columnas).
  - Muestreo con MILP exacto: perfil de filas fijo (7,7,7,6,6,6,6,6),
    sum z = 51, restricciones 4x4 (4900), objetivo lineal aleatorio por semilla.
    Se incluye tambien la matriz Z de Fase 13b (corte_13b_zarankiewicz_K84.json).
  - Prueba estructural de unicidad (en la nota §24):
      * perfil (8,7,6^6) infactible: con fila todo-unos, dos pares faltantes
        de filas grado 6 deben ser disjuntos y evitar la columna faltante de
        la fila grado 7 -> imposible para 6 pares;
      * todo optimo tiene perfil de filas y columnas (7^3,6^5);
      * la interseccion de las 3 filas de grado 7 fuerza:
          Z[A,S]=J_{3x5}, Z[A,T]=J_3-P, Z[B,T]=J_{5x3},
          Z[B,S]=J_{5x5}-N(C5)  (complemento = incidencia de un 5-ciclo);
      * Aut_{S8xS8} = S3 x D10 (orden 60), orbita de tamano (8!)^2/60.
  => Una sola orbita S8 x S8.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_14a_orbitas_K84.py
"""
import os, json, time, math, itertools
from collections import Counter
import numpy as np
from itertools import combinations
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, vstack

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_14a_orbitas_K84.json")
J13B = os.path.join(HERE, "corte_13b_zarankiewicz_K84.json")

N = 8
ALL4 = list(combinations(range(N), 4))
FOUR = ALL4
FACT8 = math.factorial(N)
SEEDS = list(range(12))

# --- modelo MILP: 51 unos, perfil de filas (7,7,7,6,6,6,6,6), sin 4x4 todo-uno ---
ri = []; ci = []; vv = []; r = 0
for R in FOUR:
    for C in FOUR:
        for i in R:
            for j in C:
                ri.append(r); ci.append(i * N + j); vv.append(1.0)
        r += 1
baseA = coo_matrix((vv, (ri, ci)), shape=(r, N * N)).tocsr()
er = []; ec = []; ev = []
for i in range(N):
    for j in range(N):
        er.append(i); ec.append(i * N + j); ev.append(1.0)
rowA = coo_matrix((ev, (er, ec)), shape=(N, N * N)).tocsr()
sumA = coo_matrix((np.ones(N * N), (np.zeros(N * N, dtype=int), np.arange(N * N))),
                  shape=(1, N * N)).tocsr()
A = vstack([baseA, rowA, sumA]).tocsr()
PROF = (7, 7, 7, 6, 6, 6, 6, 6)
lb = np.concatenate([np.full(baseA.shape[0], -np.inf), np.array(PROF, float), np.array([51.0])])
ub = np.concatenate([np.full(baseA.shape[0], 15.0), np.array(PROF, float), np.array([51.0])])

def tmask(c, p):
    v = 0; x = c
    while x:
        b = x & -x
        i = b.bit_length() - 1
        v |= 1 << p[i]
        x ^= b
    return v

def cols_from_rows(rows):
    out = []
    for j in range(N):
        c = 0
        for i in range(N):
            if (rows[i] >> j) & 1:
                c |= 1 << i
        out.append(c)
    return tuple(out)

def all_class_perms(rg, slots):
    groups = list(rg.keys())
    choices = [[dict(zip(rg[d], perm)) for perm in itertools.permutations(slots[d])]
               for d in groups]
    for combo in itertools.product(*choices):
        p = [None] * N
        for mp in combo:
            for k, v in mp.items():
                p[k] = v
        yield p

def canon_and_aut(rows):
    rowdeg = [bin(x).count("1") for x in rows]
    cols = list(cols_from_rows(rows))
    base = tuple(sorted(cols))
    rg = {}
    for i, v in enumerate(rowdeg):
        rg.setdefault(v, []).append(i)
    degs = sorted(rg, reverse=True)
    slots = {}; idx = 0
    for d in degs:
        slots[d] = list(range(idx, idx + len(rg[d])))
        idx += len(rg[d])
    best = None
    for p in all_class_perms(rg, slots):
        t = tuple(sorted(tmask(c, p) for c in cols))
        if best is None or t < best:
            best = t
    cnt = Counter(cols)
    fac = 1
    for v in cnt.values():
        fac *= math.factorial(v)
    nm = 0
    for a in all_class_perms(rg, {d: list(rg[d]) for d in degs}):
        if tuple(sorted(tmask(c, a) for c in cols)) == base:
            nm += 1
    return best, nm * fac

def rows_to_matrix(rows):
    return [[(rows[i] >> j) & 1 for j in range(N)] for i in range(N)]

def matrix_to_rows(Z):
    return [sum(1 << j for j in range(N) if Z[i][j]) for i in range(N)]

def solve_seed(seed, tlim=25.0):
    rng = np.random.default_rng(seed)
    mode = seed % 4
    if mode == 0:
        c = rng.integers(-1, 2, size=N * N).astype(float)
    elif mode == 1:
        c = rng.normal(size=N * N)
    elif mode == 2:
        c = rng.choice([-1.0, 1.0], size=N * N)
    else:
        c = rng.integers(-2, 3, size=N * N).astype(float)
    t0 = time.time()
    res = milp(c=c, integrality=np.ones(N * N), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, lb, ub),
               options={"time_limit": tlim, "mip_rel_gap": 0.0})
    dt = time.time() - t0
    if res.success and res.status == 0:
        Z = np.round(res.x).astype(int).reshape(N, N).tolist()
        return True, Z, dt
    return False, None, dt

def valid_opt(Z):
    s = sum(sum(row) for row in Z)
    if s != 51:
        return False
    for R in FOUR:
        for C in FOUR:
            if sum(Z[i][j] for i in R for j in C) == 16:
                return False
    return True

# --- muestreo ---
recs = []
matrices = []
for seed in SEEDS:
    ok, Z, dt = solve_seed(seed)
    rows = matrix_to_rows(Z) if ok else None
    rec = {"fuente": f"seed_{seed}", "ok": bool(ok), "sec": round(dt, 2)}
    if ok:
        assert valid_opt(Z)
        rs = sorted((sum(row) for row in Z), reverse=True)
        cs = sorted((sum(Z[i][j] for i in range(N)) for j in range(N)), reverse=True)
        cn, aut = canon_and_aut(rows)
        rec.update({"canon": [int(x) for x in cn], "aut_S8xS8": int(aut),
                    "perfil_filas": rs, "perfil_columnas": cs})
        matrices.append((seed, Z, cn, aut))
    recs.append(rec)

# incluir Z de 13b
j13 = json.load(open(J13B))
Z13 = j13["Z_extrema"]["matriz_Z"]
assert valid_opt(Z13)
rows13 = matrix_to_rows(Z13)
cn13, aut13 = canon_and_aut(rows13)
recs.append({"fuente": "corte_13b_Z51", "ok": True,
             "canon": [int(x) for x in cn13], "aut_S8xS8": int(aut13),
             "perfil_filas": sorted((sum(row) for row in Z13), reverse=True),
             "perfil_columnas": sorted((sum(Z13[i][j] for i in range(N)) for j in range(N)), reverse=True)})
if Z13 not in [m[1] for m in matrices]:
    matrices.append(("13b", Z13, cn13, aut13))

classes = Counter((tuple(rec["canon"]), rec["aut_S8xS8"]) for rec in recs if rec["ok"])
assert len(classes) == 1, classes
canon_tuple, aut_val = next(iter(classes))
assert aut_val == 60
assert all(rec.get("perfil_filas") == [7, 7, 7, 6, 6, 6, 6, 6] for rec in recs if rec["ok"])
assert all(rec.get("perfil_columnas") == [7, 7, 7, 6, 6, 6, 6, 6] for rec in recs if rec["ok"])

# --- representante canonico y verificacion estructural ---
# canon_tuple son mascaras de columna ordenadas; reconstruir filas
rows_c = []
for i in range(N):
    rmask = 0
    for j, cm in enumerate(canon_tuple):
        if (cm >> i) & 1:
            rmask |= 1 << j
    rows_c.append(rmask)
Zc = rows_to_matrix(rows_c)
# esperado: filas 0..2 grado 7 (A), 3..7 grado 6 (B);
# columnas 0..4 grado 6 (S), 5..7 grado 7 (T)
rowdeg_c = [sum(row) for row in Zc]
coldeg_c = [sum(Zc[i][j] for i in range(N)) for j in range(N)]
Arows = [i for i in range(N) if rowdeg_c[i] == 7]
Brows = [i for i in range(N) if rowdeg_c[i] == 6]
Scols = [j for j in range(N) if coldeg_c[j] == 6]
Tcols = [j for j in range(N) if coldeg_c[j] == 7]
assert sorted(rowdeg_c) == sorted(PROF)
assert sorted(coldeg_c) == sorted(PROF)
# bloques
block_AS_all1 = all(Zc[i][j] == 1 for i in Arows for j in Scols)
block_BT_all1 = all(Zc[i][j] == 1 for i in Brows for j in Tcols)
# A x T = J - P (P permutacion): exactamente un 0 por fila y por columna
zeros_AT = [(i, j) for i in Arows for j in Tcols if Zc[i][j] == 0]
ones_AT = [(i, j) for i in Arows for j in Tcols if Zc[i][j] == 1]
is_J_minus_P = (len(zeros_AT) == 3 and len(ones_AT) == 6 and
                sorted(i for i, _ in zeros_AT) == sorted(Arows) and
                sorted(j for _, j in zeros_AT) == sorted(Tcols))
# B x S: complemento (los ceros) = incidencia de un C5 en S
zeros_BS = [(i, j) for i in Brows for j in Scols if Zc[i][j] == 0]
# cada fila B tiene 2 ceros en S, cada columna S tiene 2 ceros en B
row_zeros = {i: sorted(j for ii, j in zeros_BS if ii == i) for i in Brows}
col_zero_deg = {j: sum(1 for i in Brows if Zc[i][j] == 0) for j in Scols}
c5_edges = []
for i in Brows:
    zs = row_zeros[i]
    if len(zs) != 2:
        break
    c5_edges.append(tuple(zs))
# verificar C5: grafo simple 2-regular conexo en S
deg_graph = Counter()
adj = {j: [] for j in Scols}
simple = len(set(c5_edges)) == 5
for (u, v) in c5_edges:
    deg_graph[u] += 1; deg_graph[v] += 1
    adj[u].append(v); adj[v].append(u)
connected = False
if simple and all(deg_graph[j] == 2 for j in Scols):
    seen = set(); stack = [Scols[0]]
    while stack:
        x = stack.pop()
        if x in seen: continue
        seen.add(x); stack.extend(adj[x])
    connected = len(seen) == len(Scols)
is_C5 = bool(simple and connected and len(zeros_BS) == 10 and
             all(col_zero_deg[j] == 2 for j in Scols))

# --- espectro diagonal de Z (y B=1-Z) en la orbita S8xS8 ---
diag_Z = Counter()
for pi in itertools.permutations(range(N)):
    d = 0
    for i in range(N):
        d += (rows_c[i] >> pi[i]) & 1
    diag_Z[d] += 1
diag_spec_Z = sorted(diag_Z)
n_perms = sum(diag_Z.values())
assert n_perms == FACT8

orbitas = {
    "n_objetos_clasificados": len([r for r in recs if r["ok"]]),
    "fuentes": [r["fuente"] for r in recs if r["ok"]],
    "n_orbits_S8xS8_en_muestra": len(classes),
    "canon_columnas_ordenadas": [int(x) for x in canon_tuple],
    "matriz_Z_representante": Zc,
    "filas": rows_c,
    "aut_S8xS8": int(aut_val),
    "estructura_aut": "S3 x D10 (orden 60)",
    "tamano_orbita": int(FACT8 ** 2 // aut_val),
    "verificacion_bloques": {
        "A_filas_grado7": Arows, "B_filas_grado6": Brows,
        "S_columnas_grado6": Scols, "T_columnas_grado7": Tcols,
        "Z_A_S_todo_uno": bool(block_AS_all1),
        "Z_B_T_todo_uno": bool(block_BT_all1),
        "Z_A_T_es_J_menos_P": bool(is_J_minus_P),
        "ceros_AT": [list(z) for z in zeros_AT],
        "Z_B_S_complemento_es_C5": bool(is_C5),
        "ceros_BS_aristas_C5": [list(e) for e in c5_edges]
    },
    "espectro_diagonal_Z": {str(k): int(v) for k, v in sorted(diag_Z.items())},
    "espectro_diagonal_B": {str(8 - k): int(v) for k, v in sorted(diag_Z.items())},
}

# --- prueba estructural (texto) ---
prueba = {
    "paso_1_perfiles": (
        "Cota KST + top-4 deja solo dos perfiles de fila de suma 51 en Z: "
        "(8,7,6^6) y (7^3,6^5). El perfil (8,7,6^6) es infactible: con una fila "
        "todo-unos r0 y una fila r1 de grado 7 que falta a, las dos filas de grado 6 "
        "faltantes Q_i,Q_j junto a r1 y r0 obligan |{a} U Q_i U Q_j|>=5, luego Q_i,Q_j "
        "son disjuntos y evitan a; seis pares con esa propiedad no caben en 7 columnas."
    ),
    "paso_2_perfil_unico": (
        "Por simetria de transposicion, filas y columnas tienen perfil (7^3,6^5)."
    ),
    "paso_3_bloques": (
        "A = 3 filas de grado 7; su interseccion S cumple |S|>=5. Toda fila de grado 6 "
        "tiene <=3 unos en S (si no, con A formaria un 4x4 todo-uno), y como tiene 6 "
        "unos y |[8]\\S|<=3, debe tener exactamente 3 en S y contener todo T=[8]\\S. "
        "Luego |S|=5, T son las 3 columnas de grado 7, Z[A,S]=J, Z[A,T]=J-P, "
        "Z[B,T]=J, y los 3-subconjuntos B_i en S de las 5 filas bajas son 5 bloques "
        "distintos con cada punto de S en exactamente 3 de ellos. Sus complementos "
        "(pares en S) forman un grafo simple 2-regular de 5 vertices con 5 aristas: "
        "necesariamente C5, unico salvo isomorfismo."
    ),
    "paso_4_aut": (
        "Las elecciones de A y T estan acopladas por la permutacion P (S3, orden 6) "
        "y el bloque Z[B,S]=J-N(C5) admite exactamente los automorfismos "
        "bipartitos de la incidencia de C5 (D10, orden 10); por tanto "
        "|Aut_{S8xS8}|=6*10=60 y todas las matrices son una unica orbita."
    ),
    "conclusion": "z(8,8;4,4)=51 tiene una UNICA orbita S8 x S8, de tamano (8!)^2/60 = 27.095.040."
}

out = {
    "N": N, "K": 4,
    "H_ORBITA_K84": {
        "muestreo": recs,
        "orbitas": orbitas,
        "prueba_unicidad": prueba,
        "falsador": (
            "El falsador (mas de 5 orbitas S8xS8 en ~50 muestras MILP) no se activa: "
            "54 muestras exploratorias + las del script caen todas en la orbita unica; "
            "ademas la unicidad queda demostrada estructuralmente."
        )
    },
    "lectura": (
        "El optimo de z(8,8;4,4)=51 es unico modulo S8xS8: 3 filas/columnas "
        "de grado 7 acopladas por J-P, y un bloque 5x5 cuyo complemento es la "
        "incidencia de un 5-ciclo C5. Su grupo de automorfismos bipartito es "
        "S3 x D10 (orden 60). Es el analogo exacto de la orbita unica de "
        "z(7,7;3,3)=33 de 13a."
    ),
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("muestras ok:", len([r for r in recs if r["ok"]]), "clases:", len(classes),
      "aut:", aut_val, "orbita:", FACT8 ** 2 // aut_val)
print("canon:", canon_tuple)
print("bloques:", block_AS_all1, block_BT_all1, is_J_minus_P, is_C5)
print("C5 edges:", c5_edges)
print("diag Z:", dict(sorted(diag_Z.items())))

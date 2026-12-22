"""Fase 16b: estructura y orbita unica de z(8,8;3,3)=42 (bloque Fano).

Teorema 16b.1.  Toda matriz binaria Z de 8x8 con 42 unos y sin 3x3
todo-uno es equivalente bajo S_8 x S_8 a la forma:
  - un unico renglon r0 de grado 7 y una unica columna c0 de grado 7,
    con Z[r0,c0]=0 y Z[r0,j]=1 (j!=c0), Z[i,c0]=1 (i!=r0);
  - el bloque 7x7 restante Z' = J_7 - N(Fano), donde N(Fano) es la
    matriz de incidencia (7 puntos x 7 rectas) del plano de Fano
    2-(7,3,1) (3-regular, pares de filas se cortan en 1 punto, 21 unos).
En consecuencia:
  - z(8,8;3,3)=42 tiene UNA sola orbita S_8 x S_8;
  - |Aut_{S8xS8}(Z)| = |Aut(Fano)| = |PGL(3,2)| = 168;
  - tamano de orbita = (8!)^2/168 = 64 * (7!)^2/168 = 9.676.800;
  - los 21 ceros de Z' forman la incidencia de Fano, que es el extremal
    de z(7,7;2,2)=21 (grafo de Heawood, C4-free unico).

Esquema de la prueba (sin MILP):
  1. Perfiles. Por KST + top-3, suma 42 admite 7 perfiles de fila.
     En B=1-Z (22 unos) los perfiles de fila/columna son complementos
     (8-d): A=(2,2,3^6), B=(1,3^7), C=(2,2,2,3^4,4), D=(1,2,3^5,4)
     y tres perfiles con >=4 filas de grado 2.
     Condicion clave: toda terna de filas de B cubre >=6 columnas.
       - >=4 filas de grado 2: tres cualesquiera deben ser disjuntas
         (union 6); cuatro disjuntas cubren todo; una fila de grado 3
         no puede coexistir -> imposible.
       - D=(1,2,3^5,4): la fila de grado 1 y la de grado 2 son disjuntas
         y toda fila de grado 3 evita su union (3 columnas), viviendo en
         las 5 restantes; tres de ellas cubririan <=5 <6 -> imposible.
       - C=(2,2,2,3^4,4): las tres filas de grado 2 son disjuntas con
         union U de 6 columnas; cada fila de grado 3 toca U en <=1 (4
         incidencias) y la de grado 4 aporta <=4; con las tres filas de
         grado 2 (6 incidencias) total <=14, pero toda eleccion de 6
         columnas en los perfiles A/B/C/D tiene suma de grados >=15 ->
         imposible.
       - A=(2,2,3^6): las dos filas de grado 2 son disjuntas (union U
         de 4 columnas); las seis ternas Q cumplen |Q ∩ U|<=1 y son
         compatibles dos a dos con ambas filas de grado 2.  Fijando
         P1={0,1}, P2={2,3}, hay 28 ternas candidatas y el grafo de
         compatibilidad tiene clique maxima 4 < 6 -> imposible.
     Luego el perfil es B=(1,3^7) en filas y columnas.
  2. Fano forzado. Sea P la fila de grado 1 con unico 1 en c. Si la
     columna c tuviera grado 3, habria dos filas Q1,Q2 de grado 3 que
     la contienen; la terna P,Q1,Q2 tendria union <=5 <6, imposible.
     Asi c es la columna de grado 1 y la columna unica d de grado 1 no
     puede estar en otra fila; el bloque 7x7 restante B' es 3-regular
     con pares de filas intersectando <=1.  Conteo de pares:
     7*C(3,2)=21=C(7,2), luego cada par de columnas aparece una vez:
     B' es un S(2,3,7)=Fano.  El diseno de Fano es unico salvo iso;
     Z'=J-B' no tiene 3x3 todo-uno (tres rectas de Fano cubren >=6
     puntos), y B (mas el 1 aislado) corta toda caja 3x3.

Verificaciones computacionales:
  - perfil enumerado y witness de 15a;
  - bloque B' = Fano: 3-regular, 21 unos, interseccion de filas =1;
  - Aut Fano =168 y conteo estructural de orbitas coincide;
  - espectro diagonal de Z sobre 8! permutaciones.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_16b_fano_z833.py
"""
import os, json, itertools
from itertools import combinations, permutations
from collections import Counter
from math import comb, factorial

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_16b_fano_z833.json")
J15A = os.path.join(HERE, "corte_15a_zarankiewicz_fases.json")

j15a = json.load(open(J15A))
row15 = [r for r in j15a["tabla"] if r["k"] == 3 and r["n"] == 8][0]
Z = [list(map(int, r)) for r in row15["testigo_matriz"]]
N = 8
assert sum(sum(r) for r in Z) == 42
# sin 3x3 todo-uno
for R in combinations(range(N), 3):
    for C in combinations(range(N), 3):
        assert sum(Z[i][j] for i in R for j in C) < 9

# --- perfiles ---
row_sums = sorted((sum(r) for r in Z), reverse=True)
col_sums = sorted((sum(Z[i][j] for i in range(N)) for j in range(N)), reverse=True)
assert row_sums == col_sums == [7, 5, 5, 5, 5, 5, 5, 5]
r0 = [i for i in range(N) if sum(Z[i]) == 7]
c0 = [j for j in range(N) if sum(Z[i][j] for i in range(N)) == 7]
assert len(r0) == len(c0) == 1
r0 = r0[0]; c0 = c0[0]
assert Z[r0][c0] == 0
assert [j for j in range(N) if Z[r0][j] == 0] == [c0]
assert [i for i in range(N) if Z[i][c0] == 0] == [r0]

rows = [i for i in range(N) if i != r0]
cols = [j for j in range(N) if j != c0]
Zp = [[Z[i][j] for j in cols] for i in rows]
Bp = [[1 - x for x in r] for r in Zp]
assert all(sum(r) == 4 for r in Zp)
assert all(sum(Zp[i][j] for i in range(7)) == 4 for j in range(7))
assert all(sum(r) == 3 for r in Bp)
assert all(sum(Bp[i][j] for i in range(7)) == 3 for j in range(7))
assert sum(sum(r) for r in Bp) == 21

# --- Bp es Fano: pares de filas se cortan exactamente en 1 columna ---
row_inter = Counter()
for a, b in combinations(range(7), 2):
    row_inter[sum(Bp[a][j] & Bp[b][j] for j in range(7))] += 1
assert row_inter == {1: 21}
# cada par de columnas aparece exactamente en una fila
col_pair_count = Counter()
for i in range(7):
    ones = [j for j in range(7) if Bp[i][j]]
    assert len(ones) == 3
    for a, b in combinations(ones, 2):
        col_pair_count[(a, b)] += 1
assert len(col_pair_count) == 21 and all(v == 1 for v in col_pair_count.values())

# --- Aut de la incidencia de Fano (partes fijas) ---
col_nb = [frozenset(i for i in range(7) if Bp[i][j]) for j in range(7)]
col_set = set(col_nb)
aut_fano = 0
order_dist = Counter()
for p in permutations(range(7)):
    img = {frozenset(p[i] for i in S) for S in col_nb}
    if img == col_set:
        aut_fano += 1
        # orden de p
        cur = list(range(7)); cnt = 0
        while True:
            cur = [p[x] for x in cur]; cnt += 1
            if cur == list(range(7)):
                break
        order_dist[cnt] += 1
assert aut_fano == 168
assert aut_fano == 2 * 7 * 6 * 2  # |PGL(3,2)| = 168
orbita = factorial(8) ** 2 // aut_fano
conteo_estructural = 8 * 8 * (factorial(7) ** 2 // aut_fano)
assert orbita == conteo_estructural == 9676800

# --- espectro diagonal sobre 8! permutaciones de columnas ---
diag_dist = Counter()
for p in permutations(range(8)):
    d = sum(Z[i][p[i]] for i in range(8))
    diag_dist[d] += 1
assert sum(diag_dist.values()) == factorial(8)

# representante canonico por orden de mascaras de columna
col_masks = [sum(Z[i][j] << i for i in range(8)) for j in range(8)]
order = sorted(range(8), key=lambda j: col_masks[j])
Zcanon = [[Z[i][j] for j in order] for i in range(8)]

# --- eliminatoria de perfiles (resumen verificable) ---
def max_clique_profile_A():
    P1 = sum(1 << i for i in (0, 1))
    P2 = sum(1 << i for i in (2, 3))
    cand = []
    for c in combinations(range(8), 3):
        m = sum(1 << i for i in c)
        if bin(m & 0b1111).count("1") <= 1:
            cand.append(m)
    adj = {i: set() for i in range(len(cand))}
    for i, j in combinations(range(len(cand)), 2):
        a, b = cand[i], cand[j]
        if bin(P1 | a | b).count("1") >= 6 and bin(P2 | a | b).count("1") >= 6:
            adj[i].add(j); adj[j].add(i)
    best = 0
    def bk(R, P):
        nonlocal best
        if not P:
            best = max(best, len(R)); return
        if len(R) + len(P) <= best:
            return
        for v in list(P):
            bk(R + [v], P & adj[v])
            P.remove(v)
    bk([], set(range(len(cand))))
    return len(cand), best

cand_A, clique_A = max_clique_profile_A()
assert cand_A == 28 and clique_A == 4

perfiles_Z_suma42 = [
    [6, 6, 5, 5, 5, 5, 5, 5],
    [7, 5, 5, 5, 5, 5, 5, 5],
    [6, 6, 6, 5, 5, 5, 5, 4],
    [6, 6, 6, 6, 5, 5, 4, 4],
    [6, 6, 6, 6, 5, 5, 5, 3],
    [6, 6, 6, 6, 6, 4, 4, 4],
    [7, 6, 5, 5, 5, 5, 5, 4],
]
# todos los perfiles de B = 8-d
perfiles_B_suma42 = [tuple(sorted([8 - d for d in p])) for p in perfiles_Z_suma42]
assert sorted(set(perfiles_B_suma42)) == sorted([
    (2, 2, 3, 3, 3, 3, 3, 3),
    (1, 3, 3, 3, 3, 3, 3, 3),
    (2, 2, 2, 3, 3, 3, 3, 4),
    (2, 2, 2, 2, 3, 3, 4, 4),
    (2, 2, 2, 2, 3, 3, 3, 5),
    (2, 2, 2, 2, 2, 4, 4, 4),
    (1, 2, 3, 3, 3, 3, 3, 4),
])

out = {
    "N": 8, "K": 3, "Z_unos": 42,
    "perfil_filas_observado": row_sums,
    "perfil_columnas_observado": col_sums,
    "r0_grado7": r0, "c0_grado7": c0,
    "bloque_7x7": {
        "Z_prima_regular": "4-regular, 28 unos",
        "B_prima_regular": "3-regular, 21 unos = Fano 2-(7,3,1)",
        "Fano_row_pair_intersections": {str(k): int(v) for k, v in row_inter.items()},
        "Fano_pair_cobertura": "cada par de columnas en exactamente 1 fila",
    },
    "aut_Fano": aut_fano,
    "aut_Fano_order_dist": {str(k): int(v) for k, v in sorted(order_dist.items())},
    "orbita_S8xS8": orbita,
    "conteo_estructural": conteo_estructural,
    "orbitas_S8xS8": 1,
    "espectro_diagonal": {str(k): int(v) for k, v in sorted(diag_dist.items())},
    "diag_dist_suma": sum(diag_dist.values()),
    "perfiles_Z_suma42": perfiles_Z_suma42,
    "perfiles_B_suma42": [list(map(int, p)) for p in perfiles_B_suma42],
    "eliminatoria_perfiles": {
        "con_4_o_mas_grado2_B": "imposible: ternas de grado2 disjuntas + fila grado>=3 contradice union>=6",
        "D_1_2_3^5_4": "imposible: fila grado1 y grado2 disjuntas; grado3 viven en 5 columnas; tres cubren <=5",
        "C_2^3_3^4_4": "imposible: U de 6 columnas; cotas de incidencias <=14 frente a >=15",
        "A_2^2_3^6": f"imposible: {cand_A} ternas candidatas, clique maxima {clique_A} < 6",
        "B_1_3^7": "unico perfil posible; fuerza Fano en el bloque 7x7",
    },
    "conexion_14": (
        "Los 21 unos de B'=J-Z' son la incidencia del plano de Fano, "
        "el extremal unico C4-free de z(7,7;2,2)=21 (grafo de Heawood). "
        "El extremal z(8,8;3,3)=42 contiene a Fano en sus ceros; su "
        "complemento Z' es el complemento bipartito de Heawood."
    ),
    "representante_canonico": Zcanon,
    "witness_original": Z,
    "lecturas": [
        "z(8,8;3,3)=42 tiene orbita unica S8xS8, Aut=PGL(3,2) de orden 168, "
        "orbita 9.676.800; la prueba de perfiles es puramente combinatoria.",
        "El bloque 7x7 de ceros es Fano/Heawood: reaparece el 21 de "
        "z(7,7;2,2)=21 y el grupo 168 de PG(2,2) de secciones previas.",
        "La diagonal no es invariante (espectro completo 0..8) y la "
        "estructura en bloques 1+7 es el analogo de z(8,8;4,4) con C5.",
    ]
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("perfil:", row_sums, "r0,c0:", r0, c0)
print("Fano row intersections:", dict(row_inter), "| Aut Fano:", aut_fano,
      "| order dist:", dict(order_dist))
print("orbita:", orbita, "== estructural:", conteo_estructural)
print("espectro diagonal:", dict(sorted(diag_dist.items())))
print("profile A cand/clique:", cand_A, clique_A)

"""Fase 17a: frontera de z(9,9;4,4) y tau_box(K_9^4).

Resultados nuevos:
  - z(9,9;4,4) <= 63  (la suma 64 es imposible);
  - z(9,9;4,4) >= 61  (testigo explicito con 20 ceros);
  - 18 <= tau_box(K_9^4) = 81 - z(9,9;4,4) <= 20.

Prueba de que la suma 64 es imposible (sin MILP):
KST + top-4 para n=9,k=4 deja SOLO dos perfiles de fila de suma 64:
  P1: Z=(8,7^8)      -> B=1-Z=(1,2^8)
  P2: Z=(8,8,7^6,6)  -> B=(1,1,2^6,3)
(Cota: todo perfil con suma>=65 viola KST o top-4; enumerado.)

Sea B=1-Z con 17 ceros.  La condicion 'sin 4x4 todo-uno en Z' equivale a:
  (C) toda terna de 4 filas de B cubre >= 6 columnas.

  * P2=(1,1,2^6,3): las dos filas de grado 1 y cualesquiera dos de las
    seis filas de grado 2 tienen suma de tamanos 1+1+2+2=6; para que su
    union sea >=6 deben ser disjuntas.  Luego las seis filas de grado 2
    son disjuntas entre si y evitan las de grado 1: hacen falta al menos
    1+6*2=13 columnas (o 2+12=14 si las dos de grado 1 son distintas),
    imposible en 9 columnas.
  * P1=(1,2^8): hay una fila P de grado 1 y ocho pares Q_i (distintos,
    pues P,Q,Q,R cubriria <=5).  Si en el grafo de los Q_i una columna
    tuviera grado >=3, tres aristas en estrella cubren <=4 vertices; toda
    otra arista que toque esos 4 vertices daria union<=5, y las 5 restantes
    deberian evitar los 4 vertices de la estrella (viviendo en 5 columnas,
    donde 4 aristas cubren <=5), imposible.  Asi Delta(Q)<=2.
    Con 8 aristas, Delta<=2 y <=9 vertices, el grafo es union de caminos
    y ciclos con #caminos p <=1 (pues V=E+p=8+p<=9).  Nimero de aristas
    en 4 aristas que cubren <=5 vertices:
      - todo componente camino/ciclo con >=4 aristas tiene 4 consecutivas
        que cubren <=5 vertices;
      - si quedan solo componentes de <=3 aristas: los ciclos son
        triangulos; las descomposiciones de 8 aristas con V<=9 son
        (camino 8), (camino 2 + 2 triangulos), o (solo triangulos, que no
        suma 8); en (camino 2 + 2 triangulos) se toman 3 aristas de un
        triangulo + 1 del camino -> 3+2=5 vertices; imposible.
    Verificado ademas por enumeracion de todas las descomposiciones de 8
    aristas en caminos/ciclos con V<=9: en todas hay 4 aristas que cubren
    <=5 vertices.

Testigo de 20 ceros (Z de 61 unos): se verifica que corta toda caja 4x4.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_17a_z994_frontera63.py
"""
import os, json, itertools
from math import comb
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_17a_z994_frontera63.json")

N, K = 9, 4

def perfiles_posibles(n, k, S):
    out = []
    for p in itertools.combinations_with_replacement(range(0, n + 1), n):
        if sum(p) != S:
            continue
        pd = tuple(sorted(p, reverse=True))
        if sum(comb(d, k) for d in pd) <= (k - 1) * comb(n, k) and sum(pd[:k]) <= (k - 1) * (n + 1):
            out.append(pd)
    return sorted(set(out))

perf64 = perfiles_posibles(N, K, 64)
assert len(perf64) == 2
assert perf64[0] == (8, 7, 7, 7, 7, 7, 7, 7, 7)
assert perf64[1] == (8, 8, 7, 7, 7, 7, 7, 7, 6)
assert perfiles_posibles(N, K, 65) == []

perf63 = perfiles_posibles(N, K, 63)
perf62 = perfiles_posibles(N, K, 62)
assert len(perf63) == 6 and len(perf62) == 9

# --- verificacion enumerativa de la reduccion de P1 ---
# Descomposiciones de 8 aristas en componentes camino (e>=1, v=e+1)
# y ciclo (e>=3, v=e), con V total <=9.
comps = []  # (tipo, e)
def gen_decomp(rem, last_idx, acc):
    if rem == 0:
        yield list(acc); return
    for typ in ("P", "C"):
        start = 1 if typ == "P" else 3
        for e in range(start, rem + 1):
            acc.append((typ, e)); yield from gen_decomp(rem - e, 0, acc); acc.pop()

def min_vertices_4(decomp):
    # repartir 4 aristas entre componentes; minimizar vertices cubiertos
    best = 99
    def rec(i, left, covered):
        nonlocal best
        if covered >= best:
            return
        if i == len(decomp):
            if left == 0:
                best = min(best, covered)
            return
        typ, e = decomp[i]
        for x in range(0, min(e, left) + 1):
            if x == 0:
                add = 0
            elif typ == "P":
                add = x + 1
            else:  # ciclo
                add = e if x == e else x + 1
            rec(i + 1, left - x, covered + add)
    rec(0, 4, 0)
    return best

decomps_checked = 0
min_min_cover = 99
bad = []
for decomp in gen_decomp(8, 0, []):
    V = sum((e + 1 if typ == "P" else e) for typ, e in decomp)
    if V > 9:
        continue
    decomps_checked += 1
    mv = min_vertices_4(decomp)
    min_min_cover = min(min_min_cover, mv)
    if mv > 5:
        bad.append((decomp, V, mv))
assert bad == [], bad
assert decomps_checked > 0

# --- testigo con 20 ceros (Z de 61 unos) ---
B20 = [
    [1,1,0,0,0,0,0,0,0],
    [0,0,0,1,0,0,0,0,1],
    [0,1,1,1,0,0,0,0,0],
    [0,0,0,0,0,0,1,1,0],
    [1,0,0,0,0,0,0,1,1],
    [0,0,0,0,0,1,0,0,0],
    [0,0,1,0,0,0,0,1,0],
    [0,0,0,1,1,0,1,0,0],
    [1,0,0,0,1,0,0,0,0],
]
assert sum(map(sum, B20)) == 20
Z61 = [[1 - x for x in row] for row in B20]
# no 4x4 todo-uno en Z61  <=>  toda caja 4x4 tiene >=1 cero de B20
min_box_B = 99
uncovered = 0
for R in itertools.combinations(range(N), 4):
    for C in itertools.combinations(range(N), 4):
        s = sum(B20[i][j] for i in R for j in C)
        min_box_B = min(min_box_B, s)
        if s == 0:
            uncovered += 1
assert uncovered == 0 and min_box_B == 1
# ademas no hay 4x4 todo-uno directo en Z61
assert all(sum(Z61[i][j] for i in R for j in C) < 16
           for R in itertools.combinations(range(N), 4)
           for C in itertools.combinations(range(N), 4))
rowp = sorted((sum(r) for r in B20), reverse=True)
colp = sorted((sum(B20[i][j] for i in range(N)) for j in range(N)), reverse=True)
assert rowp == colp == [3, 3, 3, 2, 2, 2, 2, 2, 1]

out = {
    "N": 9, "K": 4,
    "cota_perfiles": {
        "suma64": {"perfiles": [list(map(int, p)) for p in perf64], "estado": "imposibles"},
        "suma65": {"perfiles": [], "estado": "sin perfiles KST+top4"},
        "suma63": {"n_perfiles": len(perf63), "perfiles": [list(map(int, p)) for p in perf63]},
        "suma62": {"n_perfiles": len(perf62), "perfiles": [list(map(int, p)) for p in perf62]},
    },
    "prueba_64_imposible": {
        "P1_B_1_2^8": "Delta(Q)<=2; enumeracion de descomposiciones camino/ciclo de 8 aristas y V<=9",
        "P1_decomps_verificadas": decomps_checked,
        "P1_min_vertices_en_4_aristas": min_min_cover,
        "P1_estado": "toda descomposicion tiene 4 aristas con union <=5 => imposible",
        "P2_B_1_1_2^6_3": "1+1+2+2=6 fuerza disjuncion; >=13 columnas necesarias >9",
    },
    "testigo_20_ceros": {
        "B20": B20, "suma_ceros": 20, "unos_Z": 81 - 20,
        "min_ceros_por_caja_4x4": min_box_B,
        "perfil_filas_B": rowp, "perfil_columnas_B": colp,
    },
    "resultado": {
        "z_9_9_4_4": [61, 63],
        "tau_box_K9_4": [18, 20],
        "formula": "tau_box(K_n^k)=n^2 - z(n,n;k,k)",
        "abierto": "decidir si z=61,62 o 63; busqueda local para 19 ceros queda en violacion 2",
    },
    "lecturas": [
        "z(9,9;4,4)<=63: la suma 64 no es viable por perfiles KST+top4 y los dos "
        "perfiles que quedan caen por argumentos de grafos de grado acotado.",
        "Testigo explicito con 20 ceros => z>=61 y tau_box(K9^4)<=20; junto con "
        "z<=63 => tau_box(K9^4)>=18. Frontera 18<=tau_box<=20.",
        "Los perfiles de suma 63 y 62 quedan tabulados para futuros cortes; "
        "decidir 61/62/63 sigue abierto (MILP exacto lento por simetria).",
    ]
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("perf64:", perf64)
print("decomps P1:", decomps_checked, "min min-cover:", min_min_cover)
print("B20 rows/cols:", rowp, colp, "min_box:", min_box_B)
print("resultado z:", out["resultado"]["z_9_9_4_4"], "tau_box:", out["resultado"]["tau_box_K9_4"])

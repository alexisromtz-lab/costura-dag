"""Fase 18c: cierre exacto de z(9,9;4,4) y tau_box(K_9^4) en B = 1 - Z.

Objetivo: decidir 18 vs 19 ceros en B (Z con 62/63 unos) y con ello
z(9,9;4,4) y tau_box(K_9^4) = 81 - z(9,9;4,4).

Reduccion exacta:
  Z no tiene 4x4 todo-uno  <=>  B=1-Z no tiene 4x4 todo-cero  <=>
  para toda 4-tupla de filas R, |union_{i in R} supp(B_i)| >= 6  <=>
  para todo U de 5 columnas, #{i : supp(B_i) subset U} <= 3.

Busqueda exhaustiva (corte_18c_z994_B_exacta.c, dos verificadores):
  - mode 0: contadores sobre los 126 subconjuntos U de 5 columnas;
  - mode 1: comprobacion directa |union de 4 filas| >= 6.
Se fija por simetria de columnas el soporte de una fila de grado maximo
al prefijo {0,...,d1-1} y se ordenan filas por grado no creciente y, a
igual grado, por mascara no decreciente.  Esto cubre una copia canonica
de toda orbita S9 x S9.

Perfiles de fila: para una suma w se enumeran TODOS los perfiles
(particiones de w en 9 partes en 0..9); se descartan solo los que violan
la condicion necesaria d7+d8+d9+d10 >= 6 (cuatro filas mas pequenas;
su union es <= suma < 6).  Para w=19 quedan 9 perfiles; para w=18, 6.

Resultado:
  * w=19: 0 soluciones en los 9 perfiles (agotamiento completo);
  * w=18: 0 soluciones en los 6 perfiles (monotonia ya lo forzaba);
  * w=20: testigo explicito con perfil (3,3,3,2,2,2,2,2,1), verificado.
Por monotonia (anadir unos a B preserva la condicion), w<=19 imposible.
Luego min w = 20 y:
    boxed z(9,9;4,4) = 81 - 20 = 61,
    boxed tau_box(K_9^4) = 20.
Esto cierra la frontera 61 <= z <= 63 y 18 <= tau_box <= 20 de 27.1.

Compilacion: gcc -O3 -std=c11 (Apple clang 17).  Ejecucion pineada:
  /usr/bin/python3 -B corte_18c_z994_B_exacta.py
"""
import os, re, json, time, subprocess
from itertools import combinations_with_replacement
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
C_SRC = os.path.join(HERE, "corte_18c_z994_B_exacta.c")
BIN = os.path.join(HERE, "z994_search_exact")
OUT = os.path.join(HERE, "corte_18c_z994_B_exacta.json")

def perfiles_factibles(w):
    # todas las particiones no decrecientes de w en 9 partes en [0,9]
    todos = []
    for p in combinations_with_replacement(range(10), 9):
        if sum(p) == w:
            todos.append(p)
    # condicion necesaria: las cuatro filas mas pequenas suman >= 6
    validos = [tuple(reversed(p)) for p in todos if sum(p[:4]) >= 6]
    return sorted(set(todos)), sorted(validos)

def compila():
    subprocess.run(["gcc", "-O3", "-std=c11", "-o", BIN, C_SRC], check=True)
    return BIN

def ejecuta(mode, prof, cap=2000000000):
    cmd = [BIN, str(mode)] + [str(x) for x in prof] + [str(cap)]
    r = subprocess.run(cmd, capture_output=True, text=True, check=True)
    out = r.stdout.strip().splitlines()
    m = re.search(r"RESULT mode=\d+ sum=\d+ prof=([\d,]+) nodes=(\d+) sols=(\d+) aborted=(\d+)", out[0])
    assert m, out
    prof_out = tuple(int(x) for x in m.group(1).split(","))
    assert prof_out == tuple(prof)
    res = {"nodes": int(m.group(2)), "sols": int(m.group(3)),
           "aborted": bool(int(m.group(4)))}
    assert not res["aborted"], ("abortado", mode, prof, res)
    if res["sols"] > 0:
        f = re.search(r"FOUND((?: [0-9a-f]{3}){9})", out[1])
        res["found_hex"] = f.group(1).strip().split()
    return res

# --------------------------------------------------------------- ejecucion
t0 = time.time()
compila()

resumen = {}
detalle = {}
for w in (19, 18):
    todos, validos = perfiles_factibles(w)
    assert len(validos) in (9, 6), (w, len(validos))
    if w == 19:
        assert len(validos) == 9
    if w == 18:
        assert len(validos) == 6
    filas = []
    for p in validos:
        r_union = ejecuta(1, p)   # verificador directo de union
        r_five = ejecuta(0, p)    # verificador por 5-conjuntos
        assert r_union["sols"] == r_five["sols"] == 0, (w, p, r_union, r_five)
        assert r_union["nodes"] == r_five["nodes"], (w, p, r_union, r_five)
        filas.append({
            "perfil": list(p), "nodes": r_union["nodes"],
            "sols": 0, "nodes_five": r_five["nodes"],
            "coinciden_verificadores": True,
        })
    resumen[w] = {
        "n_perfiles_todos": len(todos),
        "n_perfiles_factibles": len(validos),
        "soluciones": 0,
        "perfiles": filas,
    }
    detalle[w] = [list(p) for p in validos]
# w=18 imposible por monotonia de w=19; lo comprobamos tambien directamente
assert all(f["sols"] == 0 for w in (19, 18) for f in resumen[w]["perfiles"])

# --------------------------------------------------------------- testigo w=20
# Testigo fresco obtenido en esta sesion por busqueda canonica en el perfil
# (3,3,3,2,2,2,2,2,1) (mascaras hex de fila sobre columnas 0..8).
masks_hex = ["007", "019", "02a", "00c", "041", "060", "082", "090", "100"]
B20 = [[1 if (int(h, 16) >> j) & 1 else 0 for j in range(9)] for h in masks_hex]
assert sum(sum(r) for r in B20) == 20
# perfil filas/columnas
pr = sorted((sum(r) for r in B20), reverse=True)
pc = sorted((sum(B20[i][j] for i in range(9)) for j in range(9)), reverse=True)
assert pr == pc == [3, 3, 3, 2, 2, 2, 2, 2, 1]
# condicion: toda 4 filas union >= 6, y min ceros por caja 4x4 en Z es 1
min_union = 9
max_en_5set = 0
import itertools
for R in itertools.combinations(range(9), 4):
    u = set()
    for i in R:
        for j in range(9):
            if B20[i][j]:
                u.add(j)
    assert len(u) >= 6
    min_union = min(min_union, len(u))
for U in itertools.combinations(range(9), 5):
    us = set(U)
    c = sum(1 for i in range(9)
            if all(j in us for j in range(9) if B20[i][j]))
    assert c <= 3
    max_en_5set = max(max_en_5set, c)
# Z = 81 - 20 = 61; toda caja 4x4 tiene >=1 uno de Z
Z61 = [[1 - B20[i][j] for j in range(9)] for i in range(9)]
assert sum(sum(r) for r in Z61) == 61
min_uno_caja = 16
for R in itertools.combinations(range(9), 4):
    for C in itertools.combinations(range(9), 4):
        s = sum(Z61[i][j] for i in R for j in C)
        assert s >= 1
        min_uno_caja = min(min_uno_caja, s)

# --------------------------------------------------------------- salida
t_total = round(time.time() - t0, 2)
out = {
    "objetivo": "decidir z(9,9;4,4) en B=1-Z (minimo de ceros w que corta toda caja 4x4)",
    "reduccion": {
        "equivalencia1": "Z sin 4x4 todo-uno <=> B=1-Z sin 4x4 todo-cero",
        "equivalencia2": "toda 4 filas de B unen >=6 columnas",
        "equivalencia3": "todo U de 5 columnas contiene <=3 soportes de fila de B",
        "monotonia": "si existe B con w unos, existe con w+1 (anadir unos preserva); w<=19 imposible si w=19 imposible",
    },
    "perfiles": detalle,
    "barrido_exhaustivo": resumen,
    "testigo_w20": {
        "masks_hex": masks_hex,
        "B20": B20,
        "perfil_filas": pr, "perfil_columnas": pc,
        "min_union_4_filas": min_union,
        "max_soportes_en_5_columnas": max_en_5set,
        "Z_unos": 61, "min_unos_por_caja_4x4": min_uno_caja,
        "origen": "busqueda canonica completa en perfil (3,3,3,2,2,2,2,2,1), esta sesion",
    },
    "resultado": {
        "z_9_9_4_4": 61,
        "tau_box_K9_4": 20,
        "ceros_minimos_B": 20,
        "cierre_intervalo_27_1": "61 <= z(9,9;4,4) <= 63  ->  z=61; 18 <= tau_box(K_9^4) <= 20 -> tau_box=20",
    },
    "verificacion": {
        "dos_verificadores_independientes": "mode 1 (union directa de 4 filas) coincide nodo a nodo con mode 0 (contadores de 5-conjuntos) en los 15 perfiles",
        "agotamiento_completo": True,
        "perfiles_w19": 9, "perfiles_w18": 6,
        "soluciones_w19": 0, "soluciones_w18": 0,
        "compilador": "Apple clang 17 / gcc -O3 -std=c11",
        "tiempo_total_s": t_total,
    },
    "conclusiones": [
        "No existe B con 19 ceros que corte toda caja 4x4 en Z; por monotonia tampoco con <=19.",
        "El testigo fresco con 20 ceros da Z con 61 unos y toda caja 4x4 con >=1 uno.",
        "Por tanto z(9,9;4,4)=61 y tau_box(K_9^4)=20 exactos: cierre completo de 27.1.",
    ],
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("perfiles w=19:", len(detalle[19]), "w=18:", len(detalle[18]))
for w in (19, 18):
    print("w=%d nodes:" % w,
          [(tuple(f["perfil"]), f["nodes"]) for f in resumen[w]["perfiles"]])
print("testigo w20 profile:", pr, "min_union:", min_union, "max_5set:", max_en_5set,
      "min_box_Z:", min_uno_caja)
print("RESULTADO: z(9,9;4,4) =", out["resultado"]["z_9_9_4_4"],
      " tau_box(K_9^4) =", out["resultado"]["tau_box_K9_4"])
print("tiempo total s:", t_total)
try:
    os.remove(BIN)
except OSError:
    pass

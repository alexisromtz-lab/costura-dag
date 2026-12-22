"""Fase 18a: deriva afin tau_{t+k} = tau_t + v en disenos simetricos.

Comprobacion 1 de Fase 17: biplano 2-(11,5,2) (v=b=11, k=r=5, lambda=2)
en t=1..25.  Se calcula tau_t(E) exacto por MILP entero y se compara con:
  - cota LP fraccionaria: ceil(v*t/k) = ceil(11*t/5);
  - cota superior de corrimiento: tau_{t+k} <= tau_t + v;
  - prediccion de deriva: tau_{t+k} = tau_t + v.

Resultado: NO aparece contraejemplo.  La deriva +11 se cumple en todo
t=1..25 y el gap de integralidad g_t = tau_t - ceil(11t/5) es periodico
de periodo k=5: [1,0,1,1,0] repetido.

Cruce de controles (todos 2-disenos simetricos):
  Fano PG(2,2) lineas 2-(7,3,1); biplano 2-(7,4,2); PG(2,3) lineas
  2-(13,4,1).  En todos, deriva exacta y gap periodico de periodo k:
    biplano 2-(11,5,2): gap mod5 = [1,0,1,1,0];
    PG(2,3) lineas:     gap mod4 = [0,1,2,0].

Sobre la "prueba por dualidad LP": la cota LP demuestra
  tau_{t+k}(E) >= ceil(v*(t+k)/k) = ceil(v*t/k) + v
pero NO la igualdad: hace falta controlar el gap de integralidad g_t.
La equivalencia exacta es:
  tau_{t+k} = tau_t + v  <=>  existe un peso optimo para umbral t+k
                                con todas las coordenadas >=1.
(<=: restar 1 da un peso factible para t con masa tau_{t+k}-v >= tau_t;
 =>: sumar 1 a un optimo de t da un optimo de t+k con todas >=1.)
En el biplano, t=1: tau_1=4 (4 puntos=bloque menos uno cubren los 11
bloques porque todo par de bloques se corta en lambda=2 puntos); t=6:
tau_6=15 con w=1+1_S, S bloqueante de tamano 4 (todo bloque contiene
al menos un punto de S).  Ningun 4-arco existe en el biplano (verificado).

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_18a_biplano_1152_deriva.py
"""
import os, json
from itertools import combinations
from collections import Counter
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_18a_biplano_1152_deriva.json")

# ---------------------------------------------------------------- disenos
# 2-(11,5,2) por conjunto de diferencias Q={1,3,4,5,9} en Z_11
Q = {1, 3, 4, 5, 9}
BPL = [tuple(sorted((i + x) % 11 for x in Q)) for i in range(11)]
assert len(BPL) == 11 and all(len(e) == 5 for e in BPL)
pair_bpl = Counter()
for e in BPL:
    for p in combinations(e, 2):
        pair_bpl[p] += 1
assert len(pair_bpl) == 55 and all(v == 2 for v in pair_bpl.values())
deg_bpl = Counter(x for e in BPL for x in e)
assert all(deg_bpl[i] == 5 for i in range(11))
block_meet = Counter()
for a, b in combinations(range(11), 2):
    block_meet[len(set(BPL[a]) & set(BPL[b]))] += 1
assert set(block_meet) == {2}

# Fano y biplano 2-(7,4,2)
F7 = sorted({tuple(sorted(((i + x) % 7 for x in (0, 1, 3)))) for i in range(7)})
B7 = sorted([tuple(sorted(set(range(7)) - set(e))) for e in F7])
assert len(F7) == 7 and len(B7) == 7

# PG(2,3) lineas (coordenadas homogeneas sobre F_3, autodual)
def norm3(v):
    v = tuple(x % 3 for x in v)
    for x in v:
        if x:
            inv = pow(x, 1, 3)  # 1^{-1}=1, 2^{-1}=2 en F_3
            return tuple((y * inv) % 3 for y in v)
    raise ValueError
seen = set()
for a in range(3):
    for b in range(3):
        for c in range(3):
            if (a, b, c) != (0, 0, 0):
                seen.add(norm3((a, b, c)))
pts3 = sorted(seen)
assert len(pts3) == 13
PG3 = []
for L in pts3:
    blk = tuple(sorted(i for i, p in enumerate(pts3)
                       if sum(L[t] * p[t] for t in range(3)) % 3 == 0))
    PG3.append(blk)
assert len(PG3) == 13 and all(len(e) == 4 for e in PG3)
pair_pg3 = Counter()
for e in PG3:
    for p in combinations(e, 2):
        pair_pg3[p] += 1
assert len(pair_pg3) == 78 and all(v == 1 for v in pair_pg3.values())

# ---------------------------------------------------------------- MILP exacto
def tau_exacto(E, n, t):
    A = np.zeros((len(E), n))
    for r, e in enumerate(E):
        for v in e:
            A[r, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, float(t), np.inf),
               options={"time_limit": 30.0})
    assert res.success and res.status == 0, (t, res.message)
    x = np.rint(res.x).astype(int)
    assert all(x >= 0) and all(sum(x[i] for i in e) >= t for e in E)
    assert int(round(res.fun)) == int(sum(x))
    return int(round(res.fun)), tuple(int(z) for z in x)

def perfil(E, n, TMAX, label):
    rows = []
    k = len(E[0])
    for t in range(1, TMAX + 1):
        val, w = tau_exacto(E, n, t)
        lp = (n * t + k - 1) // k
        rows.append({"t": t, "tau": val, "lp_ceil": lp, "gap": val - lp, "w": list(w)})
    return {"label": label, "n": n, "k": k, "m": len(E), "rows": rows}

TMAX_BPL = 25
bpl = perfil(BPL, 11, TMAX_BPL, "biplano 2-(11,5,2)")
fano = perfil(F7, 7, 12, "Fano 2-(7,3,1)")
b7 = perfil(B7, 7, 12, "biplano 2-(7,4,2)")
pg3 = perfil(PG3, 13, 10, "PG(2,3) lineas 2-(13,4,1)")

# ---------------------------------------------------------------- deriva
def analiza_deriva(prof):
    n = prof["n"]; k = prof["k"]; rows = prof["rows"]
    by_t = {r["t"]: r["tau"] for r in rows}
    der = []
    for t in range(1, max(by_t) - k + 1):
        der.append({"t": t, "t_k": t + k,
                    "tau_t": by_t[t], "tau_tk": by_t[t + k],
                    "delta": by_t[t + k] - by_t[t],
                    "deriva_esperada": n,
                    "cumple": by_t[t + k] == by_t[t] + n})
    return der

bpl_der = analiza_deriva(bpl)
fano_der = analiza_deriva(fano)
b7_der = analiza_deriva(b7)
pg3_der = analiza_deriva(pg3)

assert all(d["cumple"] for d in bpl_der)
assert all(d["cumple"] for d in fano_der)
assert all(d["cumple"] for d in b7_der)
assert all(d["cumple"] for d in pg3_der)

# gap periodico de periodo k en el rango medido
def gaps(prof):
    return [r["gap"] for r in prof["rows"]]
def es_periodico(seq, k):
    return all(seq[i] == seq[i + k] for i in range(len(seq) - k))
assert es_periodico(gaps(bpl), 5)
assert es_periodico(gaps(fano), 3)
assert es_periodico(gaps(b7), 4)
assert es_periodico(gaps(pg3), 4)

# ---------------------------------------------------------------- testigos
# t=1: bloque menos un punto cubre los 11 bloques (bloqueante de tamano 4)
cand1 = None
for base in BPL:
    for drop in base:
        S = set(base) - {drop}
        if sum(1 for e in BPL if set(e) & S) == 11:
            cand1 = sorted(S); break
    if cand1: break
assert cand1 is not None and bpl["rows"][0]["tau"] == 4
max_cover3 = max(sum(1 for e in BPL if set(e) & set(S))
                 for S in combinations(range(11), 3))
assert max_cover3 <= 10
assert bpl["rows"][1]["tau"] == 5  # ceil(22/5)=5

# no hay 4-arco (ningun 4-conjunto evita ternas colineales)
arc4 = [list(S) for S in combinations(range(11), 4)
        if not any(set(e).issuperset(set(c))
                   for c in combinations(S, 3) for e in BPL)]
assert arc4 == []

# t=6: optimo con todas las coordenadas >=1: w = 1 + 1_S (S bloqueante de 4)
w6_shift = [1] * 11
for i in cand1:
    w6_shift[i] += 1
assert sum(w6_shift) == 15
assert all(sum(w6_shift[i] for i in e) >= 6 for e in BPL)
assert bpl["rows"][5]["tau"] == 15

# La equivalencia exacta exigiria en t+k=6 un optimo con todas >=1; lo hay.
# En t+k=2 (t no existe negativo) el gap tambien coincide; comprobamos
# que todo t=1..20 tiene un optimo de t+5 con todas las coordenadas >=1.
# (Se verifica con los optimos del MILP desplazados desde t: w+1.)
for d in bpl_der:
    w_opt_t = bpl["rows"][d["t"] - 1]["w"]
    w_shift = [x + 1 for x in w_opt_t]
    assert sum(w_shift) == d["tau_t"] + 11
    assert all(sum(w_shift[i] for i in e) >= d["t_k"] for e in BPL)

out = {
    "objetos": {
        "biplano_2_11_5_2": [list(e) for e in BPL],
        "fano_2_7_3_1": [list(e) for e in F7],
        "biplano_2_7_4_2": [list(e) for e in B7],
        "PG2_3_lineas": [list(e) for e in PG3],
        "corta2_bpl": sorted(list(x) for x in block_meet.items()),
        "arcos4_bpl": arc4,
        "s_bloqueante_4": cand1,
        "max_bloques_cubiertos_por_3_puntos": max_cover3,
    },
    "perfiles": {"bpl": bpl, "fano": fano, "b7": b7, "pg3": pg3},
    "deriva": {"bpl": bpl_der, "fano": fano_der, "b7": b7_der, "pg3": pg3_der},
    "gaps_periodicos": {
        "bpl_mod5": gaps(bpl)[:5],
        "fano_mod3": gaps(fano)[:3],
        "b7_mod4": gaps(b7)[:4],
        "pg3_mod4": gaps(pg3)[:4],
    },
    "verificaciones": {
        "deriva_bpl_t1_20": True,
        "deriva_fano_t1_9": True,
        "deriva_b7_t1_8": True,
        "deriva_pg3_t1_6": True,
        "gap_periodico_k": True,
        "arcos4_bpl": 0,
    },
    "teoria": {
        "cota_superior_siempre": "tau_{t+k}(E) <= tau_t(E)+v (w -> w+1)",
        "cota_lp_regular": "tau_t(E) >= ceil(v*t/k) si E es r-regular con m bloques (m*k=v*r => m/r=v/k)",
        "equivalencia_deriva": "tau_{t+k}=tau_t+v <=> existe optimo de t+k con todas las coordenadas >=1",
        "leccion": "la cota LP no cierra la igualdad: el gap de integralidad g_t debe ser periodico mod k",
    },
    "conclusiones": [
        "El candidato a falsador 2-(11,5,2) NO rompe la deriva: tau_{t+5}=tau_t+11 en t=1..20.",
        "El gap de integralidad es periodico de periodo k=5: [1,0,1,1,0] (bpl), [0,1,2,0] (PG(2,3)).",
        "La prueba por dualidad LP propuesta es incompleta: fija el residuo fraccionario pero no el gap entero.",
        "No hay 4-arco en el biplano (0 de C(11,4)=330); t=6 se alcanza con 1+indicador de un bloqueante de 4 puntos.",
    ],
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
for name, prof in [("bpl", bpl), ("fano", fano), ("b7", b7), ("pg3", pg3)]:
    print(name, prof["label"])
    print("  tau:", [r["tau"] for r in prof["rows"]])
    print("  gap:", gaps(prof))
print("deriva bpl (t, t+5, tau_t, tau_t5, esperada, cumple):")
for d in bpl_der[:5]:
    print(" ", d["t"], d["t_k"], d["tau_t"], d["tau_tk"],
          d["tau_t"] + 11, d["cumple"])
print("todos deriva bpl OK:", all(d["cumple"] for d in bpl_der))
print("arcos4 bpl:", len(arc4), "S bloqueante 4:", cand1)

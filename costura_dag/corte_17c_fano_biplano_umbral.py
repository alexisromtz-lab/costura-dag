"""Fase 17c: perfil umbral del plano de Fano y de su biplano complementario.

El bloque de ceros de z(8,8;3,3)=42 (16b) es la incidencia del plano de
Fano F = 2-(7,3,1): 7 rectas (ternas) sobre 7 puntos.  Su complemento
B = {complementos de rectas} es 2-(7,4,2), el biplano de orden 2 (7
bloques de tamano 4, cada par de puntos en 2 bloques).  Ambos tienen
grupo de automorfismos PGL(3,2) de orden 168 y son unicos salvo isomorfismo.

Leyes de perfil umbral (verificadas por MILP exacto en t=1..24):
  tau_t(F) = tau_t(K_7^3) - 2 * [t == 1 (mod 3)],
  tau_t(B) = tau_t(K_7^4) - 1 * [t mod 4 in {1,2}],
donde tau_t(K_n^k) = t + (n-k) ceil(t/k) (16a).  En particular:
  tau_t(F) = t + 4 ceil(t/3) - 2*[t==1 mod3],
  tau_t(B) = t + 3 ceil(t/4) - 1*[t mod4 in {1,2}].

Techo dual general (16a):
  B_t(7,3) = tau_t(K_7^3) + tau_t(K_7^4),
  delta_t = B_t - (tau_t(F)+tau_t(B))
          = 2*[t==1 mod3] + [t mod4 in {1,2}]  in {0,1,2,3}.
El deficit dual de la geometria de Fano es, por tanto, suma de dos
relojes modulares de periodos 3 y 4 (lcm 12).

Conexion: F son los 21 ceros del bloque 7x7 de z(8,8;3,3)=42; B son sus
28 unos (Z'=J-N(Fano)); el perfil umbral recupera la geometria de PG(2,2).
Proyeccion conjetural: para PG(2,q) (v=q^2+q+1, k=q+1) se espera un
patron modular analogo con periodo k y complemento k'=v-k.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_17c_fano_biplano_umbral.py
"""
import os, json, itertools
from itertools import combinations, permutations
from collections import Counter
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_17c_fano_biplano_umbral.json")

F = sorted({tuple(sorted(((i + x) % 7 for x in (0, 1, 3)))) for i in range(7)})
assert len(F) == 7 and all(len(e) == 3 for e in F)
BIP = sorted([tuple(sorted(set(range(7)) - set(e))) for e in F])
assert len(BIP) == 7 and all(len(e) == 4 for e in BIP)

# Fano 2-(7,3,1): cada par una vez
pair_f = Counter()
for e in F:
    for p in combinations(e, 2):
        pair_f[p] += 1
assert len(pair_f) == 21 and all(v == 1 for v in pair_f.values())
# Biplano 2-(7,4,2): cada par dos veces
pair_b = Counter()
for e in BIP:
    for p in combinations(e, 2):
        pair_b[p] += 1
assert len(pair_b) == 21 and all(v == 2 for v in pair_b.values())

# Aut de la incidencia de Fano (partes fijas) y del biplano = 168
blk = [frozenset(e) for e in F]
blkset = set(blk)
aut_fano = 0
for p in permutations(range(7)):
    img = {frozenset(p[x] for x in e) for e in blk}
    if img == blkset:
        aut_fano += 1
assert aut_fano == 168
bip_blk = [frozenset(e) for e in BIP]
bip_set = set(bip_blk)
aut_bip = 0
for p in permutations(range(7)):
    if {frozenset(p[x] for x in e) for e in bip_blk} == bip_set:
        aut_bip += 1
assert aut_bip == 168

def taut(E, n, t):
    A = np.zeros((len(E), n))
    for r, e in enumerate(E):
        for v in e:
            A[r, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, float(t), np.inf),
               options={"time_limit": 10.0})
    assert res.success and res.status == 0, res.message
    return int(round(res.fun))

def Kf(n, k, t):
    return t + (n - k) * ((t + k - 1) // k)

TMAX = 24
rows = []
for t in range(1, TMAX + 1):
    a = taut(F, 7, t)
    b = taut(BIP, 7, t)
    gapF = 2 if t % 3 == 1 else 0
    gapB = 1 if (t % 4) in (1, 2) else 0
    K3 = Kf(7, 3, t)
    K4 = Kf(7, 4, t)
    assert a == K3 - gapF, (t, a, K3, gapF)
    assert b == K4 - gapB, (t, b, K4, gapB)
    Bt = K3 + K4
    d = Bt - (a + b)
    assert d == gapF + gapB
    rows.append({
        "t": t, "tau_t_Fano": a, "tau_t_Biplano": b,
        "gap_Fano": gapF, "gap_Biplano": gapB,
        "tau_t_K7_3": K3, "tau_t_K7_4": K4,
        "B_t": Bt, "delta_t": d,
        "residuo_mod3": t % 3, "residuo_mod4": t % 4,
    })

out = {
    "objetos": {
        "Fano_2_7_3_1": [list(e) for e in F],
        "biplano_2_7_4_2": [list(e) for e in BIP],
        "aut_Fano": aut_fano,
        "aut_biplano": aut_bip,
    },
    "leyes": {
        "Fano": "tau_t(F)=tau_t(K_7^3)-2*[t==1 mod3]",
        "biplano": "tau_t(B)=tau_t(K_7^4)-1*[t mod4 in {1,2}]",
        "tau_t_K7_3": "t+4*ceil(t/3)",
        "tau_t_K7_4": "t+3*ceil(t/4)",
        "deficit_dual": "delta_t = 2*[t==1 mod3] + [t mod4 in {1,2}]",
        "periodo": "lcm(3,4)=12",
        "verificado": "MILP exacto t=1..24",
    },
    "perfil_t1_24": rows,
    "resumen_t1_12": [
        {"t": r["t"], "F": r["tau_t_Fano"], "Bip": r["tau_t_Biplano"],
         "suma": r["tau_t_Fano"] + r["tau_t_Biplano"],
         "B_t": r["B_t"], "delta": r["delta_t"]}
        for r in rows[:12]
    ],
    "conexion": (
        "F (rectas de Fano) son los 21 ceros del bloque 7x7 de "
        "z(8,8;3,3)=42; el biplano B=complemento de F son sus 28 unos "
        "(Z'=J-N(Fano)).  El perfil umbral de este bloque codifica la "
        "geometria de PG(2,2) en dos relojes modulares (mod3 y mod4)."
    ),
    "proyeccion": (
        "Conjetura: para el plano proyectivo PG(2,q) (v=q^2+q+1, k=q+1) "
        "y su diseno complementario, tau_t se desvia de tau_t(K_v^k) por "
        "un patron modular de periodo k (y k'=v-k en el complemento), "
        "generalizando los residuos 1 mod3 (Fano) y {1,2} mod4 (biplano)."
    ),
    "lecturas": [
        "Las rectas de Fano tienen perfil tau_t(F)=tau_t(K7^3)-2*[t==1 mod3]; "
        "el biplano complementario tau_t(B)=tau_t(K7^4)-[t mod4 in {1,2}]. "
        "Verificado t=1..24.",
        "El deficit dual delta_t de Fano/biplano es suma de dos indicadores "
        "modulares (periodos 3 y 4), con valores 0,1,2,3; en t=3 es 0 "
        "(ambos lados saturan el techo dual de 16a).",
        "Fano aporta un ejemplo no trivial de diseno donde el perfil umbral "
        "se desvia del completo K_n^k por 1 o 2 en residuos especificos.",
    ]
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("Aut Fano/Bip:", aut_fano, aut_bip)
print("resumen t1..12:")
for r in out["resumen_t1_12"]:
    print(" ", r)

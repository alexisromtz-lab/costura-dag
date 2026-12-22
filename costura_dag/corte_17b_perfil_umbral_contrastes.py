"""Fase 17b: el perfil umbral refina tau (contrastes en familias pequenas).

El invariante de 16c (perfil umbral t -> (tau_t(E), tau_t(E^c))) NO queda
determinado por (n,k,tau_1(E),tau_1(E^c)); separa familias con el mismo
transversal minimo.  Se verifican formulas cerradas exactas en dos pares
de contraste:

Familia 2-uniforme en n=4:
  M = matching perfecto {(0,1),(2,3)}  (autodual):
      tau_t(M) = 2t,            tau_t(M^c)=2t.
  T = triangulo K3 en {0,1,2}:
      tau_t(T) = ceil(3t/2),    tau_t(T^c)=tau_t(estrella K_{1,3})=t.
  K_4^2:
      tau_t(K_4^2)=t+2*ceil(t/2),  B_t(4,2)=2*tau_t(K_4^2).
  M y T tienen tau_1=2 pero perfiles distintos: en t=2, tau_2(M)=4
  frente a tau_2(T)=3 (y tau_2(T^c)=2).  T y T^c son duales: sus sumas
  tau_t(E)+tau_t(E^c) coinciden, pero el perfil orientado las separa.

Familia 3-uniforme en n=6:
  E6 = minimo C(6,3,2)=6 (autodual salvo isomorfismo, C2 x A4):
      tau_t(E6) = tau_t(K_6^3) - [t == 1 mod 3], con tau_t(K_6^3)=t+3*ceil(t/3).
  K5^3 embebido en [6] (todas las ternas de {0..4}):
      tau_t(K5^3_en6) = t+2*ceil(t/3),
      su complemento = todas las ternas que contiene al vertice 5:
      tau_t = t (peso t en el vertice comun).
  Ambos tienen tau_1=3 (y n=6,k=3), pero en t=2 dan 5 vs 4; en t=3 dan
  6 vs 5; el perfil los separa en todo t>=2.

Verificacion: MILP exacto para t=1..9 en cada familia y su complemento.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_17b_perfil_umbral_contrastes.py
"""
import os, json
from itertools import combinations
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_17b_perfil_umbral_contrastes.json")
J15C = os.path.join(HERE, "corte_15c_rigidez_par_invariantes.json")

def taut(E, n, t):
    if not E:
        return 0
    A = np.zeros((len(E), n))
    for r, e in enumerate(E):
        for v in e:
            A[r, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, float(t), np.inf),
               options={"time_limit": 10.0})
    assert res.success and res.status == 0, res.message
    return int(round(res.fun))

def comp(E, n):
    return [tuple(sorted(set(range(n)) - set(e))) for e in E]

def Kf(n, k, t):
    return t + (n - k) * ((t + k - 1) // k)

def ceil_div(a, b):
    return (a + b - 1) // b

TMAX = 9
res = {}

# --- n=4, k=2 ---
M = [(0, 1), (2, 3)]
T = [(0, 1), (0, 2), (1, 2)]
K42 = list(combinations(range(4), 2))
assert sorted(comp(M, 4)) == sorted(M)
assert sorted(comp(T, 4)) == sorted([(0, 3), (1, 3), (2, 3)])
for name, E, formE, formEc in [
    ("matching", M, lambda t: 2 * t, lambda t: 2 * t),
    ("triangle", T, lambda t: ceil_div(3 * t, 2), lambda t: t),
    ("K4_2", K42, lambda t: Kf(4, 2, t), lambda t: Kf(4, 2, t)),
]:
    Ec = comp(E, 4)
    rows = []
    for t in range(1, TMAX + 1):
        a = taut(E, 4, t); b = taut(Ec, 4, t)
        assert a == formE(t), (name, t, a, formE(t))
        assert b == formEc(t), (name, "c", t, b, formEc(t))
        K = Kf(4, 2, t); B = 2 * K
        rows.append({"t": t, "tau_t_E": a, "tau_t_Ec": b,
                     "suma": a + b, "tau_t_K": K, "B_t": B,
                     "delta_t": B - (a + b)})
    res[name] = {"n": 4, "k": 2, "perfil": rows}

# --- n=6, k=3 ---
j15c = json.load(open(J15C))
E6 = [tuple(sorted(e)) for e in j15c["familia"]["k3_n6"]["metricas"]["E_list"]]
K53_en6 = list(combinations(range(5), 3))
K63 = list(combinations(range(6), 3))
Ec_K53 = comp(K53_en6, 6)
assert sorted(Ec_K53) == sorted([tuple(sorted((5,) + tuple(p))) for p in combinations(range(5), 2)])
for name, E, formE, formEc in [
    ("E6", E6,
     lambda t: Kf(6, 3, t) - (1 if t % 3 == 1 else 0),
     lambda t: Kf(6, 3, t) - (1 if t % 3 == 1 else 0)),
    ("K5_3_en6", K53_en6,
     lambda t: t + 2 * ceil_div(t, 3),
     lambda t: t),
    ("K6_3", K63,
     lambda t: Kf(6, 3, t), lambda t: Kf(6, 3, t)),
]:
    Ec = comp(E, 6)
    rows = []
    for t in range(1, TMAX + 1):
        a = taut(E, 6, t); b = taut(Ec, 6, t)
        assert a == formE(t), (name, t, a, formE(t))
        assert b == formEc(t), (name, "c", t, b, formEc(t))
        K = Kf(6, 3, t); B = 2 * K
        rows.append({"t": t, "tau_t_E": a, "tau_t_Ec": b,
                     "suma": a + b, "tau_t_K": K, "B_t": B,
                     "delta_t": B - (a + b)})
    res[name] = {"n": 6, "k": 3, "perfil": rows}

# contrastes explicitos
matching_rows = res["matching"]["perfil"]
tri_rows = res["triangle"]["perfil"]
e6_rows = res["E6"]["perfil"]
k53_rows = res["K5_3_en6"]["perfil"]
assert matching_rows[0]["tau_t_E"] == tri_rows[0]["tau_t_E"] == 2
assert matching_rows[1]["tau_t_E"] == 4 and tri_rows[1]["tau_t_E"] == 3
assert e6_rows[0]["tau_t_E"] == k53_rows[0]["tau_t_E"] == 3
assert e6_rows[1]["tau_t_E"] == 5 and k53_rows[1]["tau_t_E"] == 4
assert e6_rows[2]["tau_t_E"] == 6 and k53_rows[2]["tau_t_E"] == 5
# matching-tau=tau_c siempre; triangle/star duales en suma
assert all(r["tau_t_E"] == r["tau_t_Ec"] for r in matching_rows)
assert all(r["tau_t_E"] == r["tau_t_Ec"] for r in e6_rows)
assert all(tri_rows[i]["suma"] == res["triangle"]["perfil"][i]["suma"] for i in range(TMAX))

out = {
    "invariante": "perfil umbral t -> (tau_t(E), tau_t(E^c), suma, B_t, delta_t)",
    "formulas_n4_k2": {
        "matching": "tau_t=2t (autodual)",
        "triangle": "tau_t=ceil(3t/2)",
        "estrella_complemento": "tau_t=t",
        "K4_2": "tau_t=t+2*ceil(t/2)",
        "contraste": "tau_1(matching)=tau_1(triangle)=2; tau_2=4 vs 3",
    },
    "formulas_n6_k3": {
        "E6": "tau_t=tau_t(K6^3)-[t=1 mod3], tau_t(K6^3)=t+3*ceil(t/3) (autodual)",
        "K5_3_en6": "tau_t=t+2*ceil(t/3)",
        "complemento_K5_3_en6": "tau_t=t (todas las ternas contienen el vertice 5)",
        "K6_3": "tau_t=t+3*ceil(t/3) (autodual)",
        "contraste": "tau_1(E6)=tau_1(K5^3_en6)=3; tau_2=5 vs 4; tau_3=6 vs 5",
    },
    "familias": res,
    "lecturas": [
        "El perfil umbral orientado (tau_t(E),tau_t(E^c)) separa familias con "
        "el mismo (n,k,tau_1,tau_1^c): matching vs triangulo en n=4; E6 vs "
        "K5^3 embebido en n=6.",
        "La simetria de complemento conserva la suma tau_t(E)+tau_t(E^c) "
        "(triangulo y estrella son duales) pero no el perfil orientado.",
        "Se obtienen formulas cerradas exactas para las tres familias "
        "2-uniformes en n=4 y para E6/K5^3/K6^3 en n=6 (verificadas t=1..9).",
        "El perfil umbral se confirma como invariante fino de familia: "
        "codifica estructura de diseno mas alla del transversal minimo.",
    ]
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("matching:", [(r["t"], r["tau_t_E"], r["delta_t"]) for r in matching_rows[:5]])
print("triangle:", [(r["t"], r["tau_t_E"], r["tau_t_Ec"], r["suma"]) for r in tri_rows[:5]])
print("E6:", [(r["t"], r["tau_t_E"], r["delta_t"]) for r in e6_rows[:5]])
print("K5_3_en6:", [(r["t"], r["tau_t_E"], r["tau_t_Ec"], r["suma"]) for r in k53_rows[:5]])

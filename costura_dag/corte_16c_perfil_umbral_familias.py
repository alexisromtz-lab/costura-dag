"""Fase 16c: perfil umbral dual en familias (invariante nuevo).

Para una familia E k-uniforme en [n], definir su perfil umbral:
  t -> (tau_t(E), tau_t(E^c), B_t(n,k), delta_t(E)),
para t=1,2,... con tau_t el cubrimiento de peso umbral t y
B_t(n,k)=tau_t(K_n^k)+tau_t(K_n^{n-k}) el techo dual general (16a):
  tau_t(K_n^k)=t+(n-k)ceil(t/k),
  B_t(n,k)=2t+(n-k)ceil(t/k)+k ceil(t/(n-k)),
  delta_t(E)=B_t(n,k)-(tau_t(E)+tau_t(E^c)) >= 0.

Ley de perfil umbral de la familia minima E_k en n=2k (k=2,3,4):
  E_2 = matching perfecto (2 aristas en 4),
  E_3 = cubrimiento minimo C(6,3,2)=6 (objeto C2 x A4 de 15c),
  E_4 = SQS(8)=AG(3,2).
Los tres son autoduales salvo isomorfismo (tau_t(E_k)=tau_t(E_k^c)) y:
  tau_t(E_k) = tau_t(K_{2k}^k) - 1   si  t = 1 (mod k),
             = tau_t(K_{2k}^k)         en otro caso.
Como consecuencia, con n=2k:
  delta_t(E_k) = 2  si t = 1 (mod k),
                 0  en otro caso.
Verificado por MILP exacto en t=1..8 para k=2,3,4.  Para E=K_n^k el
deficit es identicamente delta_t(K_n^k)=0 (satura el techo B_t).

Observacion de familia: el patron de residuos t mod k es un invariante
nuevo con periodo k; recupera el patron de dualidad de 15c en t=3:
k=2 -> delta_3=2 (3=1 mod2), k=3 -> delta_3=0, k=4 -> delta_3=0.
En t=3, E14 y K8^4 comparten tau_3=7 (y W_3), pero el perfil completo
en t los separa en t=1 (4 vs5) y t=5 (12 vs13).

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_16c_perfil_umbral_familias.py
"""
import os, json
from itertools import combinations
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_16c_perfil_umbral_familias.json")
J13C = os.path.join(HERE, "corte_13c_rigidez_mixta_n8.json")
J15C = os.path.join(HERE, "corte_15c_rigidez_par_invariantes.json")

def tau_t_K(n, k, t):
    return t + (n - k) * ((t + k - 1) // k)

def B_t(n, k, t):
    return tau_t_K(n, k, t) + tau_t_K(n, n - k, t)

def tau_t_milp(E, n, t):
    if not E:
        return 0
    A = np.zeros((len(E), n))
    for r, e in enumerate(E):
        for v in e:
            A[r, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, float(t), np.inf),
               options={"time_limit": 20.0})
    assert res.success and res.status == 0, (t, res.message)
    return int(round(res.fun))

def comp_fam(E, n):
    return [tuple(sorted(set(range(n)) - set(e))) for e in E]

j13 = json.load(open(J13C))
E14 = [tuple(e) for e in j13["H_RIGIDEZ_K84"]["E14"]["E_list"]]
j15c = json.load(open(J15C))
E6 = [tuple(e) for e in j15c["familia"]["k3_n6"]["metricas"]["E_list"]]

familias = {
    "E2_matching_n4_k2": ([(0, 1), (2, 3)], 4, 2),
    "E3_C632_n6_k3": (E6, 6, 3),
    "E4_SQS8_n8_k4": (E14, 8, 4),
}

TMAX = 8
perfil = {}
for name, (E, n, k) in familias.items():
    E = [tuple(sorted(e)) for e in E]
    Ec = comp_fam(E, n)
    rows = []
    for t in range(1, TMAX + 1):
        a = tau_t_milp(E, n, t)
        ac = tau_t_milp(Ec, n, t)
        K = tau_t_K(n, k, t)
        B = B_t(n, k, t)
        expected_a = K - (1 if (t % k) == 1 else 0)
        assert a == ac == expected_a, (name, t, a, ac, expected_a, K)
        d = B - (a + ac)
        expected_d = 2 if (t % k) == 1 else 0
        assert d == expected_d, (name, t, d, expected_d)
        rows.append({
            "t": t, "tau_t_E": a, "tau_t_Ec": ac,
            "tau_t_K": K, "B_t": B, "delta_t": d,
            "residuo_mod_k": t % k,
        })
    perfil[name] = {
        "n": n, "k": k, "m": len(E),
        "E_igual_a_Ec": (sorted(E) == sorted(Ec)),
        "tau_t_simetrico": True,
        "ley": "tau_t(E)=tau_t(K)-1 sii t==1 mod k; delta_t=2 sii t==1 mod k",
        "perfil": rows,
    }

# K_n^k satura identicamente (delta_t=0)
K_table = {}
for (n, k) in [(4, 2), (6, 3), (8, 4), (8, 3), (7, 4), (8, 5)]:
    row = []
    for t in range(1, 7):
        K = tau_t_K(n, k, t)
        Kc = tau_t_K(n, n - k, t)
        B = B_t(n, k, t)
        row.append({"t": t, "tau_t_K": K, "tau_t_Kc": Kc,
                    "B_t": B, "delta_t_K": B - (K + Kc)})
    # nota: K^c=K_n^{n-k}, delta_t(K)=B_t - (tau_t(K_n^k)+tau_t(K_n^{n-k})) = 0
    assert all(r["delta_t_K"] == 0 for r in row)
    K_table[f"n{n}_k{k}"] = row

out = {
    "definicion": "perfil umbral t -> (tau_t(E), tau_t(Ec), B_t(n,k), delta_t(E))",
    "ley_familia_minima_n2k": (
        "Para k=2,3,4 y E_k minimo en n=2k (matching, C(6,3,2)=6, SQS(8)): "
        "tau_t(E_k)=tau_t(K_{2k}^k)-1 si t=1 mod k, igual si no; "
        "delta_t(E_k)=2 si t=1 mod k, 0 si no."
    ),
    "familias_minimas": perfil,
    "K_n_k_saturacion": K_table,
    "lecturas": [
        "El perfil umbral con periodo k aparece como invariante nuevo de la "
        "familia minima autodual n=2k: los deficits delta_t solo pueden ser "
        "0 o 2 en los extremales, con residuo 1 mod k.",
        "Recupera y explica la tabla de 15c en t=3: E2 (k=2) tiene 3=1 mod2 "
        "y delta_3=2; E3 (k=3) tiene 0; E4 (k=4) tiene 0.",
        "E14 y K8^4 comparten tau_3=7 y W_3, pero se separan en el perfil "
        "completo: t=1 da 4 vs 5; t=5 da 12 vs 13.",
        "B_t(n,k)=n+2t en el rango estable (16a): los perfiles permiten "
        "proyectar de forma limpia n=9,k=4 con techos 11,13,15,17,19... "
        "y comparar familias a distintos umbrales.",
        "Conjetura abierta: la ley tau_t(E_k)=tau_t(K)-[t=1 mod k] para "
        "k>=5 (E5 en n=10) y su prueba estructural via AG/SQS(10) si existe."
    ]
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
for name, d in perfil.items():
    print(name, [(r["t"], r["tau_t_E"], r["tau_t_K"], r["delta_t"]) for r in d["perfil"]])
print("K table K8_4:", K_table["n8_k4"])

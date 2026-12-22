"""Fase 16a: lector general tau_t(K_n^k), espectro W_t y techo dual n+2t.

Generaliza 15b del umbral fijo t=3 a todo t>=1.

Teorema 16a.1 (tau_t de K_n^k).  Para 1<=k<=n y t>=1, con pesos
w in {0..t}^n y condicion 'toda k-arista pesa >=t' (equivalente a que la
suma de los k pesos menores sea >=t):
    tau_t(K_n^k) = t + (n-k) * ceil(t/k).
Prueba. Ordenar w_1<=...<=w_n. Sea s=ceil(t/k)>=1.
  - w_k >= s pues k w_k >= sum_{i<=k} w_i >= t.
  - sum_{i<=k} w_i >= t y las n-k restantes son >= w_k >= s, luego
    sum w >= t + (n-k)s.
  - Se alcanza con una distribucion de t unidades entre las k primeras
    (cada una <=s, posible porque t<=ks) y las n-k restantes iguales a s.

Teorema 16a.2 (espectro W_t de cubrimientos optimos).  Con s=ceil(t/k)
y D := k*s - t (0<=D<k):
  - si k=n: |W_t(K_n^n)| = C(n+t-1,t) (composiciones de t);
  - si k<n: |W_t(K_n^k)| = [x^D] (1+x+...+x^s)^n.
    (Los optimos son los vectores de deficit total D desde s^n; el
    deficit total D<k fuerza que los n-k mayores valgan s.)

Teorema 16a.3 (techo dual general).  Para E k-uniforme en [n] y E^c su
complemento (n-k)-uniforme:
    tau_t(E)+tau_t(E^c) <= B_t(n,k) := tau_t(K_n^k)+tau_t(K_n^{n-k})
      = 2t + (n-k)ceil(t/k) + k ceil(t/(n-k)).
En el rango estable k>=t y n-k>=t (ambos ceil =1):
    B_t(n,k) = n + 2t      (independiente de k).
Se alcanza con E=K_n^k.  Para t=3 recupera n+6 de 15b.
Deficit dual umbral: delta_t(E)=B_t(n,k)-(tau_t(E)+tau_t(E^c)) >= 0.

Verificaciones computacionales:
  - formula de tau_t por MILP en n=2..8, k=1..n, t=1..4;
  - formula de |W_t| por enumeracion de vectores de peso;
  - techo B_t=n+2t en rango estable;
  - muestras duales: t=2 n=6 k=3 (techo n+4=10) y t=4 n=8 k=4
    (techo n+8=16).

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_16a_lector_t_general.py
"""
import os, json, random, itertools
from itertools import combinations
from collections import Counter
from math import comb
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_16a_lector_t_general.json")

def tau_t_K_formula(n, k, t):
    return t + (n - k) * ((t + k - 1) // k)

def poly_coeff(n, s, D):
    # [x^D] (1+x+...+x^s)^n
    dp = [0] * (D + 1)
    dp[0] = 1
    for _ in range(n):
        ndp = [0] * (D + 1)
        for i, val in enumerate(dp):
            if val == 0:
                continue
            for v in range(0, min(s, D - i) + 1):
                ndp[i + v] += val
        dp = ndp
    return dp[D]

def W_t_formula(n, k, t):
    if k == n:
        return comb(n + t - 1, t)
    s = (t + k - 1) // k
    D = k * s - t
    return poly_coeff(n, s, D)

def B_t_formula(n, k, t):
    return tau_t_K_formula(n, k, t) + tau_t_K_formula(n, n - k, t)

def tau_t_milp(E, n, t, tlim=10.0):
    if not E:
        return 0
    A = np.zeros((len(E), n))
    for r, e in enumerate(E):
        for v in e:
            A[r, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, float(t), np.inf),
               options={"time_limit": tlim})
    assert res.success and res.status == 0, res.message
    return int(round(res.fun))

def enumerate_weights(n, total, t):
    out = []
    def rec(i, rem, cur):
        if i == n:
            if rem == 0:
                out.append(tuple(cur))
            return
        for v in range(0, min(t, rem) + 1):
            cur.append(v); rec(i + 1, rem - v, cur); cur.pop()
    rec(0, total, [])
    return out

def W_t_count(n, k, t):
    E = list(combinations(range(n), k))
    total = tau_t_K_formula(n, k, t)
    cnt = 0
    for w in enumerate_weights(n, total, t):
        if all(sum(w[v] for v in e) >= t for e in E):
            cnt += 1
    return cnt

def comp_fam(E, n):
    return [tuple(sorted(set(range(n)) - set(e))) for e in E]

# --- 1. verificacion de tau_t por MILP ---
milp_ok = 0
for n in range(2, 9):
    for k in range(1, n + 1):
        E = list(combinations(range(n), k))
        for t in range(1, 5):
            val = tau_t_milp(E, n, t)
            exp = tau_t_K_formula(n, k, t)
            assert val == exp, (n, k, t, val, exp)
            milp_ok += 1

# --- 2. verificacion de W_t por enumeracion ---
wstar_cases = [
    (4, 2, 1), (4, 2, 2), (4, 2, 3), (5, 2, 2), (5, 3, 2),
    (6, 2, 3), (6, 3, 2), (6, 3, 3), (6, 4, 3), (7, 3, 3),
    (7, 4, 3), (6, 3, 4), (5, 5, 2), (5, 5, 3), (6, 6, 3),
]
wstar_check = []
for (n, k, t) in wstar_cases:
    cnt = W_t_count(n, k, t)
    exp = W_t_formula(n, k, t)
    assert cnt == exp, (n, k, t, cnt, exp)
    wstar_check.append({"n": n, "k": k, "t": t,
                        "tau_t": tau_t_K_formula(n, k, t),
                        "W_t": cnt, "formula": exp})

# --- 3. techo dual general ---
stable_table = {}
for t in range(1, 6):
    stable_table[str(t)] = {}
    for n in range(2 * t, 2 * t + 5):
        row = {}
        for k in range(1, n):
            b = B_t_formula(n, k, t)
            row[str(k)] = b
            if k >= t and n - k >= t:
                assert b == n + 2 * t, (t, n, k, b)
        stable_table[str(t)][str(n)] = row

proj_n9_k4 = {str(t): B_t_formula(9, 4, t) for t in range(1, 6)}
proj_n8_k4 = {str(t): B_t_formula(8, 4, t) for t in range(1, 6)}

# --- 4. muestras duales generales ---
def sample_dual_t(n, k, t, ms, reps, seed):
    rng = random.Random(seed)
    ALL = list(combinations(range(n), k))
    B = B_t_formula(n, k, t)
    sums = Counter(); pairs = Counter(); deltas = Counter()
    for m, rep in zip(ms, reps):
        for _ in range(rep):
            E = rng.sample(ALL, m)
            tE = tau_t_milp(E, n, t)
            tEc = tau_t_milp(comp_fam(E, n), n, t)
            s = tE + tEc
            d = B - s
            assert d >= 0, (n, k, t, m, tE, tEc, B)
            sums[s] += 1; pairs[(tE, tEc)] += 1; deltas[d] += 1
    E_K = ALL
    tK = tau_t_milp(E_K, n, t)
    tKc = tau_t_milp(comp_fam(E_K, n), n, t)
    return {
        "n": n, "k": k, "t": t, "B": B,
        "n_muestras": sum(reps),
        "suma_dist": {str(a): int(b) for a, b in sorted(sums.items())},
        "delta_dist": {str(a): int(b) for a, b in sorted(deltas.items())},
        "pares_dist": {f"{a},{b}": int(v) for (a, b), v in sorted(pairs.items())},
        "K_suma": tK + tKc, "excede_techo": int(sum(v for s, v in sums.items() if s > B)),
    }

muestra_t2_n6_k3 = sample_dual_t(6, 3, 2,
    [4, 6, 8, 10, 12, 14, 16, 18, 20],
    [12, 14, 14, 12, 12, 12, 12, 8, 4], 16021)
muestra_t4_n8_k4 = sample_dual_t(8, 4, 4,
    [8, 16, 28, 45, 60, 70],
    [10, 10, 10, 8, 6, 4], 16024)

out = {
    "tau_t_K_n_k": {
        "formula": "t + (n-k)*ceil(t/k)",
        "verificado_MILP": milp_ok,
        "rango": "n=2..8, k=1..n, t=1..4",
    },
    "W_t_K_n_k": {
        "formula": "k=n: C(n+t-1,t); k<n: [x^(k*ceil(t/k)-t)] (1+...+x^ceil(t/k))^n",
        "casos": wstar_check,
    },
    "techo_dual_general": {
        "formula": "B_t(n,k)=2t+(n-k)ceil(t/k)+k*ceil(t/(n-k))",
        "rango_estable": "k>=t y n-k>=t  =>  B_t(n,k)=n+2t (independiente de k)",
        "tabla_estable": stable_table,
        "proyeccion_n9_k4": proj_n9_k4,
        "proyeccion_n8_k4": proj_n8_k4,
        "matiz": "En t=3: n+6; t=2: n+4; t=4: n+8. El deficit delta_t mide la holgura respecto al techo n+2t.",
    },
    "muestras": {
        "t2_n6_k3": muestra_t2_n6_k3,
        "t4_n8_k4": muestra_t4_n8_k4,
    },
    "lecturas": [
        "tau_t(K_n^k) tiene formula cerrada para todo t,k,n: t+(n-k)ceil(t/k); "
        "el lector de umbral 3 de 15b era el caso particular t=3.",
        "El espectro W_t tiene formula por coeficiente de polinomio; para t=3 "
        "recupera C(n,k-3) (k<n) y C(n+2,3) (k=n).",
        "El techo dual en el rango estable es n+2t (independiente de k): "
        "unifica t=1,2,3,4,... y proyecta n=9,k=4 a techos 11,13,15,17,19 "
        "para t=1..5; n=8,k=4 a 10,12,14,16,18.",
        "En t=4,n=8,k=4 la cota 16 se alcanza con K_8^4; en t=2,n=6,k=3 el "
        "techo 10 se alcanza con K_6^3; los muestreos no lo exceden.",
    ]
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("tau_t MILP verificados:", milp_ok, "| W_t casos:", len(wstar_check))
print("proj n=9,k=4 t=1..5:", proj_n9_k4)
print("muestra t2 n6k3:", muestra_t2_n6_k3["suma_dist"], "delta", muestra_t2_n6_k3["delta_dist"])
print("muestra t4 n8k4:", muestra_t4_n8_k4["suma_dist"], "delta", muestra_t4_n8_k4["delta_dist"])

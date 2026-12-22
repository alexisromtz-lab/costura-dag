"""Fase 15b: techo dual universal n+6, deficit dual delta y proyeccion n=9.

Teoremas (verificados computacionalmente en el script):

(1) tau_3(K_n^k) exacto (pesos en {0..3}, umbral 3):
      k=1: 3n
      k=2: 2n-1              (n>=2)
      3<=k<=n: n-k+3
    Prueba: ordenar w_1<=...<=w_n; toda k-subconjunto pesa >=3 <=>
    w_1+...+w_k >=3.
      - si w_1>=1: total >= n >= n-k+3 (k>=3).
      - si hay cero y w_k=1: primeros k pesan >=3 con entradas <=1, y los
        n-k restantes >=1 => total >= 3+(n-k)=n-k+3; igualdad solo con
        patron 0^{k-3} 1^{n-k+3} (permutado).
      - si w_k>=2: total >= 3+2(n-k) = n-k+3 + (n-k) >= n-k+3.
    k=2: w_1+w_2>=3; minimo en (1,2,2,...,2) => 2n-1.
    k=1: cada w_i>=3 => 3n.

(2) Espectro de cubrimientos optimos W*(K_n^k) = {w : sum=tau_3, w(e)>=3}:
      k=1: 1 vector (3^n)
      k=2: n vectores (1,2^{n-1})
      3<=k<n: C(n,k-3) vectores 0^{k-3}1^{n-k+3}
      k=n: C(n+2,3) vectores (composiciones de 3 en n partes)

(3) Techo dual. Para E k-uniforme en [n] y E^c su complemento
(n-k)-uniforme:
      tau_3(E) <= tau_3(K_n^k),  tau_3(E^c) <= tau_3(K_n^{n-k})
      => tau_3(E)+tau_3(E^c) <= B(n,k) := tau_3(K_n^k)+tau_3(K_n^{n-k}).
    En el rango estable 3 <= k <= n-3:
      B(n,k) = (n-k+3) + (k+3) = n+6      (independiente de k!).
    B(n,k)=n+6 se alcanza con E=K_n^k (E^c=K_n^{n-k}).
    El 'salto 2n-1 -> 2n-2' observado en n=7 -> n=8 era coincidencia:
    n+6 = 13 en n=7 y 14 en n=8; en n=9 el techo es 15 (no 16).

(4) Deficit dual delta(E) := B(n,k) - (tau_3(E)+tau_3(E^c)) >= 0.
    En n=8,k=4: B=14; capa tau=4 => delta=0 (suma14) o delta>=2
    (suma<=12); delta=1 prohibido por S6a/S6b (13c/14b). En n=8,k=3 y
    n=9,k=4 muestreamos familias para ver el espectro de delta.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_15b_techo_dual_deficit.py
"""
import os, json, time, random, itertools
from itertools import combinations
from collections import Counter
from math import comb
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_15b_techo_dual_deficit.json")

def tau3_K_formula(n, k):
    if k == 1:
        return 3 * n
    if k == 2:
        return 2 * n - 1
    return n - k + 3

def Wstar_K_formula(n, k):
    if k == 1:
        return 1
    if k == n:
        return comb(n + 2, 3)
    if k == 2:
        return n
    return comb(n, k - 3)

def B_formula(n, k):
    return tau3_K_formula(n, k) + tau3_K_formula(n, n - k)

def tau3_milp(E, n):
    if not E:
        return 0
    A = np.zeros((len(E), n))
    for r, e in enumerate(E):
        for v in e:
            A[r, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 3),
               constraints=LinearConstraint(A, 3.0, np.inf),
               options={"time_limit": 10.0})
    assert res.success and res.status == 0, res.message
    return int(round(res.fun))

def tau_h(E, n):
    em = [sum(1 << v for v in e) for e in E]
    best = n + 1
    for S in range(1 << n):
        pc = bin(S).count("1")
        if pc >= best:
            continue
        if all(e & S for e in em):
            best = pc
    return best

def comp_fam(E, n):
    return [tuple(sorted(set(range(n)) - set(e))) for e in E]

def enumerate_weights(n, total):
    out = []
    def rec(i, rem, cur):
        if i == n:
            if rem == 0:
                out.append(tuple(cur))
            return
        for v in range(0, min(3, rem) + 1):
            cur.append(v); rec(i + 1, rem - v, cur); cur.pop()
    rec(0, total, [])
    return out

def Wstar_count(n, k):
    E = list(combinations(range(n), k))
    t3 = tau3_K_formula(n, k)
    cnt = 0
    for w in enumerate_weights(n, t3):
        if all(sum(w[v] for v in e) >= 3 for e in E):
            cnt += 1
    return cnt

# --- 1. verificacion tau_3(K_n^k) y W*(K_n^k) ---
tau_grid = []
for n in range(2, 10):
    for k in range(1, n + 1):
        E = list(combinations(range(n), k))
        val = tau3_milp(E, n)
        assert val == tau3_K_formula(n, k), (n, k, val)
        tau_grid.append((n, k, val))

wstar_cases = [(2, 2), (3, 2), (4, 2), (5, 3), (6, 3), (7, 3),
               (8, 3), (5, 4), (6, 4), (7, 4), (8, 4), (8, 5),
               (4, 4), (5, 5), (6, 6)]
wstar_check = []
for (n, k) in wstar_cases:
    cnt = Wstar_count(n, k)
    exp = Wstar_K_formula(n, k)
    assert cnt == exp, (n, k, cnt, exp)
    wstar_check.append({"n": n, "k": k, "tau_3": tau3_K_formula(n, k),
                        "W_star": cnt, "formula": exp})

# --- 2. tabla del techo dual B(n,k) ---
ceiling_table = {}
for n in range(4, 11):
    row = {}
    for k in range(1, n):
        b = B_formula(n, k)
        row[str(k)] = b
        if 3 <= k <= n - 3:
            assert b == n + 6, (n, k, b)
    ceiling_table[str(n)] = row

# --- 3. muestreo de sumas duales y delta ---
def sample_dual(n, k, ms, reps, seed):
    rng = random.Random(seed)
    ALL = list(combinations(range(n), k))
    sums = Counter(); pairs = Counter(); deltas = Counter()
    tau_dist = Counter(); tau_c_dist = Counter()
    by_m = {}
    samples = []
    Bn = B_formula(n, k)
    for m, rep in zip(ms, reps):
        ms_sums = Counter()
        for _ in range(rep):
            E = rng.sample(ALL, m)
            Ec = comp_fam(E, n)
            t3 = tau3_milp(E, n)
            t3c = tau3_milp(Ec, n)
            s = t3 + t3c
            d = Bn - s
            assert d >= 0, (n, k, m, t3, t3c, Bn)
            sums[s] += 1; pairs[(t3, t3c)] += 1; deltas[d] += 1
            tau_dist[t3] += 1; tau_c_dist[t3c] += 1
            ms_sums[s] += 1
            samples.append({"m": m, "tau": tau_h(E, n), "tau_3": t3,
                            "tau_c": tau_h(Ec, n), "tau_3_c": t3c,
                            "suma": s, "delta": d})
        by_m[str(m)] = {str(a): int(b) for a, b in sorted(ms_sums.items())}
    return {
        "n": n, "k": k, "B(n,k)": Bn, "n_muestras": len(samples),
        "suma_dist": {str(a): int(b) for a, b in sorted(sums.items())},
        "delta_dist": {str(a): int(b) for a, b in sorted(deltas.items())},
        "pares_dist": {f"{a},{b}": int(v) for (a, b), v in sorted(pairs.items())},
        "tau_dist": {str(a): int(b) for a, b in sorted(tau_dist.items())},
        "tau_c_dist": {str(a): int(b) for a, b in sorted(tau_c_dist.items())},
        "por_m": by_m,
        "excede_techo": int(sum(v for s, v in sums.items() if s > Bn)),
        "alcanza_techo": int(sums.get(Bn, 0)),
    }

muestra_8_3 = sample_dual(8, 3,
    [4, 6, 9, 12, 16, 20, 26, 32, 40, 48, 56],
    [15, 20, 20, 20, 20, 20, 20, 20, 15, 10, 5], 15083)
muestra_9_4 = sample_dual(9, 4,
    [5, 8, 12, 18, 26, 36, 48, 62, 80, 100, 126],
    [15, 20, 20, 20, 20, 20, 20, 15, 10, 5, 2], 15094)

# estructuras exactas
K8_3 = list(combinations(range(8), 3))
K9_4 = list(combinations(range(9), 4))
k83_t3 = tau3_milp(K8_3, 8); k83_t3c = tau3_milp(comp_fam(K8_3, 8), 8)
k94_t3 = tau3_milp(K9_4, 9); k94_t3c = tau3_milp(comp_fam(K9_4, 9), 9)

out = {
    "tau3_K_n_k": {
        "formula": "k=1: 3n; k=2: 2n-1; 3<=k<=n: n-k+3",
        "verificado_en": "n=2..9, k=1..n (todos por MILP)",
        "n_casos_verificados": len(tau_grid),
    },
    "Wstar_K_n_k": {
        "formula": "k=1:1; k=2:n; 3<=k<n: C(n,k-3); k=n: C(n+2,3)",
        "casos": wstar_check,
    },
    "techo_dual": {
        "B(n,k)": "tau3(K_n^k)+tau3(K_n^{n-k})",
        "rango_estable": "3 <= k <= n-3  =>  B(n,k)=n+6 (independiente de k)",
        "tabla_n4_a_10": ceiling_table,
        "correccion": (
            "El salto 2n-1 -> 2n-2 en n=7 -> 8 es una coincidencia local: "
            "n+6 vale 13 y 14 en n=7,8; en n=9 el techo correcto es 15, no 16."
        ),
        "alcance": "B(n,k) se alcanza con E=K_n^k en todo n,k.",
    },
    "deficit_delta": {
        "definicion": "delta(E)=B(n,k)-(tau3(E)+tau3(E^c)) >= 0",
        "n8_k4_referencia": (
            "B=14; capa tau=4: suma14 (delta=0) o suma<=12 (delta>=2); "
            "delta=1 prohibido por el teorema S6a/S6b de 13c/14b."
        ),
        "muestra_n8_k3": muestra_8_3,
        "muestra_n9_k4": muestra_9_4,
        "K8_3": {"tau_3": k83_t3, "tau_3_c": k83_t3c,
                 "suma": k83_t3 + k83_t3c, "delta": B_formula(8, 3) - (k83_t3 + k83_t3c)},
        "K9_4": {"tau_3": k94_t3, "tau_3_c": k94_t3c,
                 "suma": k94_t3 + k94_t3c, "delta": B_formula(9, 4) - (k94_t3 + k94_t3c)},
    },
    "lecturas": [
        "tau_3(K_n^k)=n-k+3 en el rango k>=3: la cota universal de un "
        "k-uniforme es 3 mas que el numero de ceros n-k (patron 0^{k-3}1^{n-k+3}).",
        "El techo dual en el rango estable es n+6, no 2n-1 ni 2n-2: la "
        "aparente paridad n=7/8 era el cruce de dos rectas en n=7 y n=8.",
        "W*(K_n^k) es un invariante de familia con formula cerrada; "
        "E14 y K_8^4 comparten W* (8 patrones 0^1 1^7), pero los separa D=1 vs 6.",
        "En n=9,k=4 (no autodual k=4<->5) el muestreo alcanza suma 15 = n+6 "
        "y nunca 16; la proyeccion confirma el techo n+6.",
        "delta(E) mide la holgura estrategica: delta=0 es saturacion dual "
        "(E=K_n^k la realiza); delta=1 es la frontera fina ausente en la "
        "capa tau=4 de n=8 4-uniforme."
    ]
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
print("tau3 grid ok:", len(tau_grid), "W* casos ok:", len(wstar_check))
print("K8_3:", k83_t3, k83_t3c, k83_t3+k83_t3c)
print("K9_4:", k94_t3, k94_t3c, k94_t3+k94_t3c)
print("muestra 8,3:", muestra_8_3["suma_dist"], "delta", muestra_8_3["delta_dist"])
print("muestra 9,4:", muestra_9_4["suma_dist"], "delta", muestra_9_4["delta_dist"])
print("techo n=9,k=4:", B_formula(9,4), "n=10,k=5:", B_formula(10,5))

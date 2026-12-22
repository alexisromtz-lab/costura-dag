"""Corte 4: cota exacta D <= 3 para tau=3 y extremales D=3.

Teorema:
  - Si tau(H)=3, cualquier transversal T de tamano 3 da T x T de 9 celdas,
    que corta todo producto e x f. Luego tau_box(H) <= tau(H)^2 = 9.
  - tau_3 = 5 implica patron (1^5), cuyo core tiene tau_box <= 5, luego D=0.
  - Por tanto, si D>0 entonces tau_3 >= 6 y D = tau_box - tau_t <= 9 - 6 = 3.
  - Capas: tau_3=6 -> D<=3; tau_3=7 -> D<=2; tau_3=8 -> D<=1; tau_3=9 -> D<=0.

Extremales D=3:
  - El core debe tener tau_box >= 9 y suma optima 6. Solo el patron (1^6)
    tiene core con tau_box >= 9 (core K_6^3 completo: 10; (2,1^4): 8).
  - Se realizan D=3 con 18 aristas en n=14 (A3 = 18 triples de 6, 8 ceros)
    y con 18 aristas en n=15 (A3 = 18 triples, 9 ceros).
  - Un core de 17 triples conserva tau_box=9, pero su realizacion con ceros
    baja a tau_box=8 (D=2).
"""
from __future__ import annotations

import itertools
import json
import os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
FULL_TRIPLES = list(itertools.combinations(range(6), 3))


def partitions(n, maxp=None):
    if maxp is None:
        maxp = n
    if n == 0:
        yield ()
        return
    for x in range(min(n, maxp), 0, -1):
        for rest in partitions(n - x, x):
            yield (x,) + rest


def core_edges(v):
    k = len(v)
    res = []
    for mask in range(1, 1 << k):
        w = sum(v[i] for i in range(k) if (mask >> i) & 1)
        if w < 3:
            continue
        if all(w - v[i] < 3 for i in range(k) if (mask >> i) & 1):
            res.append(mask)
    return res


def tau_box_generic(N, edges, time_limit=None):
    """ILP exacto: min transversal en V x V para todos los e x f."""
    n = N * N
    rows = []
    for e in edges:
        for f in edges:
            row = np.zeros(n)
            for i in e:
                for j in f:
                    row[i * N + j] = 1
            rows.append(row)
    A = np.array(rows)
    opts = {}
    if time_limit is not None:
        opts["time_limit"] = time_limit
    res = milp(
        np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(A, np.ones(len(rows)), np.full(len(rows), np.inf)),
        options=opts or None,
    )
    if not res.success:
        raise RuntimeError(f"ILP tau_box fallo: {res.message}")
    return int(round(res.fun))


def tau_fib_generic(N, edges, t):
    A = np.zeros((len(edges), N))
    for idx, e in enumerate(edges):
        for v in e:
            A[idx, v] = 1
    res = milp(
        np.ones(N),
        integrality=np.ones(N),
        bounds=Bounds(np.zeros(N), np.full(N, t)),
        constraints=LinearConstraint(A, np.full(len(edges), t), np.full(len(edges), np.inf)),
    )
    if not res.success:
        raise RuntimeError("ILP tau_fib fallo")
    return int(round(res.fun))


def tau_h_brute(N, edges, max_k=4):
    for k in range(1, max_k + 1):
        for comb in itertools.combinations(range(N), k):
            sc = set(comb)
            if all(sc.intersection(e) for e in edges):
                return k
    return None


def build_core_realization(A3):
    """Cada pareja complementaria de triples en A3 comparte un cero propio."""
    S = set(A3)
    full = set(FULL_TRIPLES)
    pairs = []
    for t in sorted(full):
        if t not in S:
            continue
        c = tuple(sorted(set(range(6)) - set(t)))
        if c in S and t < c:
            pairs.append((t, c))
    zmap = {}
    for idx, (a, b) in enumerate(pairs):
        zmap[a] = zmap[b] = 6 + idx
    E = []
    for t in sorted(A3):
        e = list(t)
        if t in zmap:
            e.append(zmap[t])
        E.append(tuple(sorted(set(e))))
    return 6 + len(pairs), E, len(pairs)


def certificate(N, edges):
    th = tau_h_brute(N, edges)
    tt = tau_fib_generic(N, edges, th)
    tb = tau_box_generic(N, edges)
    return {
        "N": N,
        "m": len(edges),
        "edges": [list(e) for e in edges],
        "tau": th,
        "tau_t": tt,
        "tau_box": tb,
        "D": tb - tt,
    }


def main():
    out = {
        "cota_exacta": {
            "lema_TxT": "tau(H)=3 => T de tamano 3 => T x T de 9 celdas corta todo e x f => tau_box <= 9",
            "capa_tau3_5": "tau_3=5 => solo patron (1^5) => tau_box <= 5 => D=0",
            "corolario": "D>0 => tau_3>=6 => D = tau_box - tau_t <= 9 - 6 = 3; maximo exacto D=3",
            "cotas_por_capa": {"5": "D=0", "6": "D<=3", "7": "D<=2", "8": "D<=1", "9": "D<=0"},
        },
        "cores_particiones": {},
        "extremales_D3": {},
        "core_17_no_realiza": {},
    }

    for s in (5, 6):
        rows = []
        for p in partitions(s):
            ce = core_edges(p)
            ce_tuples = [tuple(i for i in range(len(p)) if (mask >> i) & 1) for mask in ce]
            tb = tau_box_generic(len(p), ce_tuples)
            if tb - s >= 0:
                rows.append({"particion": list(p), "soporte": len(p), "m_core": len(ce),
                             "tau_box_core": tb, "cota_D": tb - s})
        out["cores_particiones"][str(s)] = rows

    # 18 triples: borrar dos triples con interseccion 2 -> n=14, 8 ceros
    A3_18_inter2 = [t for t in FULL_TRIPLES if t not in [(0, 1, 2), (0, 1, 3)]]
    N14, E18a, z8 = build_core_realization(A3_18_inter2)
    out["extremales_D3"]["18_aristas_n14"] = certificate(N14, E18a)
    out["extremales_D3"]["18_aristas_n14"]["zeros"] = z8

    # 18 triples: borrar una pareja complementaria completa -> n=15, 9 ceros
    A3_18_pair = [t for t in FULL_TRIPLES if t not in [(0, 1, 2), (3, 4, 5)]]
    N15, E18b, z9 = build_core_realization(A3_18_pair)
    out["extremales_D3"]["18_aristas_n15"] = certificate(N15, E18b)
    out["extremales_D3"]["18_aristas_n15"]["zeros"] = z9

    # core 17 (tb=9) que al realizarse baja a tb=8: solo certificado resumido
    A3_17 = [
        (0, 1, 3), (0, 1, 4), (0, 1, 5), (0, 2, 3), (0, 2, 5), (0, 3, 4), (0, 3, 5),
        (0, 4, 5), (1, 2, 3), (1, 2, 5), (1, 3, 4), (1, 3, 5), (1, 4, 5), (2, 3, 4),
        (2, 3, 5), (2, 4, 5), (3, 4, 5),
    ]
    N13, E17, z7 = build_core_realization(A3_17)
    out["core_17_no_realiza"] = certificate(N13, E17)
    out["core_17_no_realiza"]["zeros"] = z7
    out["core_17_no_realiza"]["core_tau_box"] = 9

    path = os.path.join(HERE, "corte_4_cota_exacta_D.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito", path)
    print("18 n14:", out["extremales_D3"]["18_aristas_n14"]["tau"], out["extremales_D3"]["18_aristas_n14"]["tau_t"],
          out["extremales_D3"]["18_aristas_n14"]["tau_box"], out["extremales_D3"]["18_aristas_n14"]["D"])
    print("18 n15:", out["extremales_D3"]["18_aristas_n15"]["tau"], out["extremales_D3"]["18_aristas_n15"]["tau_t"],
          out["extremales_D3"]["18_aristas_n15"]["tau_box"], out["extremales_D3"]["18_aristas_n15"]["D"])
    print("17 n13:", out["core_17_no_realiza"]["tau"], out["core_17_no_realiza"]["tau_t"],
          out["core_17_no_realiza"]["tau_box"], out["core_17_no_realiza"]["D"])


if __name__ == "__main__":
    main()

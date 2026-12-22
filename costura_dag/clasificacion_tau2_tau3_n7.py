"""Clasificacion completa de 3-uniformes tau=2, tau_2=3 en n=7.

Argumento: si tau_2=3 existe T de 3 vertices con |e cap T|>=2 para toda arista.
Como {a,b} es transversal (tau=2), toda arista contiene a o b.
Casos por |T cap {a,b}|:
  - 2: T={a,b,w}; toda arista a+S o b+S debe contener w; C libre.
  - 1: T={a,x,y}; B' solo puede ser {x,y}; A' pares que tocan {x,y};
       C solo con w in {x,y}.
  - 0: reduce a <=5 vertices activos (ya cubierto por barrido n<=6).
Se evalua tau_box (<=4 por esquinas) y se busca tau_box=4 (D=1).
"""
from __future__ import annotations

import itertools
import json

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def tau_h(E, V):
    for v in V:
        if all(v in e for e in E):
            return 1
    for a, b in itertools.combinations(V, 2):
        if all(a in e or b in e for e in E):
            return 2
    for T in itertools.combinations(V, 3):
        Ts = set(T)
        if all(Ts & set(e) for e in E):
            return 3
    return len(V)


def tau_fib(E, n, t):
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, t, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def tau_box(E, n):
    V = [(i, j) for i in range(n) for j in range(n)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e1 in E:
        for e2 in E:
            row = np.zeros(len(V))
            for i in e1:
                for j in e2:
                    row[idx[(i, j)]] = 1.0
            rows.append(row)
    A = np.array(rows)
    res = milp(c=np.ones(len(V)), integrality=np.ones(len(V)), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, 1, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def activos(E):
    return sorted(set().union(*map(set, E)))


def canon_case(objs, perms):
    best = None
    for p in perms:
        c = tuple(sorted(tuple(sorted(p[x] for x in o)) for o in objs))
        if best is None or c < best:
            best = c
    return best


def main():
    # Caso 2: T={a,b,w}. W={w,x0,x1,x2,x3}, U size4.
    W = list(range(5))  # 0=w, 1..4 = U
    a, b = 5, 6
    star = [(0, i) for i in range(1, 5)]
    nonempty_masks = [m for m in range(1, 1 << 4)]
    perms = []
    for pu in itertools.permutations(range(1, 5)):
        p = {0: 0, 5: 5, 6: 6}
        for i, v in zip(range(1, 5), pu):
            p[i] = v
        perms.append(p)
    vistos = {}
    for ma in nonempty_masks:
        Ap = [star[i] for i in range(4) if (ma >> i) & 1]
        for mb in nonempty_masks:
            Bp = [star[i] for i in range(4) if (mb >> i) & 1]
            for cm in range(1 << len(W)):
                C = [W[i] for i in range(len(W)) if (cm >> i) & 1]
                E = [tuple(sorted((a, *S))) for S in Ap]
                E += [tuple(sorted((b, *S))) for S in Bp]
                E += [tuple(sorted((a, b, w))) for w in C]
                if len(set(E)) != len(E):
                    continue
                key = canon_case(E, perms)
                if key not in vistos:
                    vistos[key] = E
    print("Caso |T cap {a,b}|=2: clases bajo S4 =", len(vistos))
    hall2 = []
    D_dist2 = {}
    for E in vistos.values():
        V = activos(E)
        k = len(V)
        remap = {v: i for i, v in enumerate(V)}
        Er = [tuple(sorted(remap[v] for v in e)) for e in E]
        t = tau_h(Er, list(range(k)))
        if t != 2:
            continue
        tt = tau_fib(Er, k, t)
        if tt != 3:
            # por construccion deberia ser 3, pero comprobamos
            print("raro tt", tt, Er)
        tb = tau_box(Er, k)
        D = tb - tt
        D_dist2[(k, tt, tb, D)] = D_dist2.get((k, tt, tb, D), 0) + 1
        if D > 0:
            hall2.append({"k": k, "E": Er, "t": t, "tau_t": tt, "tau_box": tb, "D": D})
            print("HALLADO caso2:", hall2[-1])
    print("  distribucion (k,tt,tb,D):", D_dist2, "hallados:", len(hall2))

    # Caso 1: T={a,x,y}; W={x,y,u0,u1,u2}; a,b=5,6.
    # B' fijo {(0,1)}; A' subconj conjunto de pares que tocan {0,1}; C subset {0,1}.
    W1 = list(range(5))
    x, y = 0, 1
    pares_tocan = [p for p in itertools.combinations(W1, 2) if x in p or y in p]
    assert len(pares_tocan) == 7
    # generar todas las A' nonempty 127 y C 4 -> 508, dedupe bajo S2 en {0,1} y S3 en U
    perms1 = []
    for pxy in [(0, 1), (1, 0)]:
        for pu in itertools.permutations(range(2, 5)):
            p = {0: pxy[0], 1: pxy[1], 5: 5, 6: 6}
            for i, v in zip(range(2, 5), pu):
                p[i] = v
            perms1.append(p)
    vistos1 = {}
    for ma in range(1, 1 << 7):
        Ap = [pares_tocan[i] for i in range(7) if (ma >> i) & 1]
        for cm in range(4):
            C = [xy for i, xy in enumerate([x, y]) if (cm >> i) & 1]
            E = [tuple(sorted((a, *S))) for S in Ap]
            E += [tuple(sorted((b, x, y)))]
            E += [tuple(sorted((a, b, w))) for w in C]
            key = canon_case(E, perms1)
            vistos1[key] = E
    print("Caso |T cap {a,b}|=1: clases =", len(vistos1))
    hall1 = []
    D_dist1 = {}
    for E in vistos1.values():
        V = activos(E)
        k = len(V)
        remap = {v: i for i, v in enumerate(V)}
        Er = [tuple(sorted(remap[v] for v in e)) for e in E]
        t = tau_h(Er, list(range(k)))
        if t != 2:
            # si t=1 etc, D=0; contar y seguir
            D_dist1[(k, t, None, None, 0)] = D_dist1.get((k, t, None, None, 0), 0) + 1
            continue
        tt = tau_fib(Er, k, t)
        tb = tau_box(Er, k)
        D = tb - tt
        D_dist1[(k, t, tt, tb, D)] = D_dist1.get((k, t, tt, tb, D), 0) + 1
        if D > 0:
            hall1.append({"k": k, "E": Er, "t": t, "tau_t": tt, "tau_box": tb, "D": D})
            print("HALLADO caso1:", hall1[-1])
    print("  distribucion:", D_dist1, "hallados:", len(hall1))

    out = {"caso2_clases": len(vistos), "caso2_hallados": hall2, "caso2_dist": {str(k): v for k, v in D_dist2.items()},
           "caso1_clases": len(vistos1), "caso1_hallados": hall1, "caso1_dist": {str(k): v for k, v in D_dist1.items()}}
    with open("clasificacion_tau2_tau3_n7.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()

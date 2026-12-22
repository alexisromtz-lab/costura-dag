"""Chequeo asimetrico K_n boxtimes F7 y valores exactos de D."""
from __future__ import annotations

import itertools

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def fano_edges():
    return [(0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2)]


def completo_edges(n):
    return list(itertools.combinations(range(n), 2))


def tau_h(E, n):
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, 1, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def tau_fib(E, n, t):
    A = np.zeros((len(E), n))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1.0
    res = milp(c=np.ones(n), integrality=np.ones(n), bounds=Bounds(0, t),
               constraints=LinearConstraint(A, t, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def tau_box(E1, n1, E2, n2):
    V = [(i, j) for i in range(n1) for j in range(n2)]
    idx = {x: k for k, x in enumerate(V)}
    rows = []
    for e1 in E1:
        for e2 in E2:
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


def main():
    F = fano_edges()
    tF = tau_h(F, 7)
    print("tau(F7) =", tF)
    print("n  tKn  tF  tau_t  tau1tau2  tau_box  D  min-1")
    for n in range(4, 9):
        K = completo_edges(n)
        t1 = tau_h(K, n)
        t2 = tF
        tt = max(tau_fib(K, n, t2), tau_fib(F, 7, t1))
        tb = tau_box(K, n, F, 7)
        D = tb - tt
        print(f"{n:2d} {t1:4d} {t2:3d} {tt:6d} {t1*t2:9d} {tb:8d} {D:2d} {min(t1,t2)-1:5d}")
        if n % 2 == 0:
            pass


if __name__ == "__main__":
    main()

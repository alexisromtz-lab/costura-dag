"""Verificacion numerica de las afirmaciones de Gemini sobre D (defecto de realizabilidad).

Incluye:
  1. ex(K_{n,n}, C4) exacto via ILP -> tau(K_n boxtimes K_n) = n^2 - ex.
  2. tau_{n-1}(K_n) y D(n) para n = 3..8.
  3. Busqueda de H intersecante con D(H,H) > 0 (posible falsador de 'intersecante => D=0').
"""
from __future__ import annotations

import itertools
import math
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


def ex_c4_ilp(n: int) -> int:
    """Maximo numero de 1s en una matriz n x n sin rectangulo 2x2 de 1s."""
    # variables x_{i,j}, i,j in 0..n-1, binarias
    nv = n * n
    rows = []
    ub = []
    for i in range(n):
        for k in range(i + 1, n):
            for j in range(n):
                for l in range(j + 1, n):
                    row = np.zeros(nv)
                    row[i * n + j] = 1
                    row[i * n + l] = 1
                    row[k * n + j] = 1
                    row[k * n + l] = 1
                    rows.append(row)
                    ub.append(3.0)
    A = np.array(rows)
    res = milp(c=-np.ones(nv), integrality=np.ones(nv),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.array(ub)))
    assert res.success, res.message
    return int(round(-res.fun))


def tau_k_complete(n: int, t: int) -> int:
    """tau_t(K_n): min sum n_a, n_a>=0 int, n_a+n_b>=t para todo par."""
    # minimo: un valor piso(t/2) y el resto techo(t/2)
    a = t // 2
    b = (t + 1) // 2
    return a + (n - 1) * b


def main():
    print("== K_n boxtimes K_n: ex(C4) y D(n)")
    print("n  tau(Kn)  tau_t   ex(Kn,n,C4)  tau_box   D=box-t  min(tau)-1  viola?")
    for n in range(3, 9):
        t1 = n - 1
        tt = tau_k_complete(n, t1)
        ex = ex_c4_ilp(n)
        tb = n * n - ex
        D = tb - tt
        tope = min(t1, t1) - 1
        print(f"{n:2d} {t1:7d} {tt:7d} {ex:12d} {tb:9d} {D:8d} {tope:10d}  {'SI' if D > tope else 'no'}")
        sys.stdout.flush()


if __name__ == "__main__":
    main()

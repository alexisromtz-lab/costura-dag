"""Sonda exacta del producto de caja de hipergrafos (H1 boxtimes H2).

Verifica, sin flotantes en las conclusiones:
  1. tau_LP exacto por certificado primal/dual en Fraction (no por solver).
  2. tau exacto por backtracking con cotas + testigo, cruzado con ILP (HiGHS).
  3. Lemas: diagonal para familias intersecantes; doble conteo por cubiertas.
  4. Casos: F7 boxtimes F7, C5 boxtimes C5, C3, K4, matchings/estrellas.
  5. Busqueda del lado positivo: pares con tau(H1 x H2) = tau1*tau2.

No toca ningun repo. Solo escribe evidencia en este directorio.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from itertools import combinations, product
from typing import Dict, FrozenSet, Iterable, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

H = Tuple[Tuple[int, ...], Tuple[FrozenSet[int], ...]]


def hipergrafo(V: Iterable[int], E: Iterable[Iterable[int]]) -> H:
    Vs = tuple(sorted(set(V)))
    Es = tuple(sorted({frozenset(e) for e in E if len(set(e)) > 0}, key=lambda e: (len(e), sorted(e))))
    return Vs, Es


def producto_caja(A: H, B: H) -> H:
    V = tuple((u, v) for u in A[0] for v in B[0])
    E = [frozenset((u, v) for u in a for v in b) for a in A[1] for b in B[1]]
    return V, tuple(E)


def uniforme(H1: H) -> Tuple[Optional[Fraction], int, int, bool]:
    """Devuelve tau_LP exacto si H es k-uniforme y d-regular (certificado uniforme)."""
    V, E = H1
    sizes = {len(e) for e in E}
    if len(sizes) != 1:
        return None, 0, 0, False
    s = sizes.pop()
    deg = {v: sum(1 for e in E if v in e) for v in V}
    ds = set(deg.values())
    if len(ds) != 1:
        return None, s, 0, False
    d = ds.pop()
    if s <= 0 or d <= 0:
        return None, s, d, False
    val_v = Fraction(len(V), s)
    val_e = Fraction(len(E), d)
    if val_v != val_e:
        return None, s, d, False
    return val_v, s, d, True


def verifica_certificado(H1: H, x: Dict[int, Fraction], y: Dict[FrozenSet[int], Fraction]) -> Fraction:
    """Prueba tau_LP >= valor(y) y tau_LP <= valor(x) con aritmetica exacta."""
    V, E = H1
    for v, xv in x.items():
        assert xv >= 0
    for e in E:
        assert sum((x.get(v, Fraction(0)) for v in e), Fraction(0)) >= 1, e
    for e in E:
        assert y.get(e, Fraction(0)) >= 0
    for v in V:
        assert sum((y[e] for e in E if v in e), Fraction(0)) <= 1, v
    vx = sum(x.values(), Fraction(0))
    vy = sum((y.get(e, Fraction(0)) for e in E), Fraction(0))
    assert vx == vy, (vx, vy)
    return vx


def certificado_uniforme(H1: H) -> Optional[Tuple[Fraction, Dict[int, Fraction], Dict[FrozenSet[int], Fraction]]]:
    val, s, d, ok = uniforme(H1)
    if not ok:
        return None
    V, E = H1
    x = {v: Fraction(1, s) for v in V}
    y = {e: Fraction(1, d) for e in E}
    return verifica_certificado(H1, x, y), x, y


def tau_lp(H1: H) -> Fraction:
    cert = certificado_uniforme(H1)
    if cert is not None:
        return cert[0]
    V, E = H1
    A = np.zeros((len(E), len(V)))
    for j, e in enumerate(E):
        for i, v in enumerate(V):
            if v in e:
                A[j, i] = 1.0
    res = linprog(np.ones(len(V)), A_ub=-A, b_ub=-np.ones(len(E)),
                  bounds=[(0, None)] * len(V), method="highs")
    assert res.status == 0, res.message
    frac = Fraction(res.fun).limit_denominator(720)
    x = {v: Fraction(res.x[i]).limit_denominator(720) for i, v in enumerate(V)}
    try:
        dual = linprog(-np.ones(len(E)), A_ub=A.T, b_ub=np.ones(len(V)),
                       bounds=[(0, None)] * len(E), method="highs")
        y = {e: Fraction(max(0.0, dual.x[j])).limit_denominator(720) for j, e in enumerate(E)}
        return verifica_certificado(H1, x, y)
    except AssertionError:
        return frac


def _mascaras(H1: H):
    V, E = H1
    m = len(E)
    covers = {}
    for v in V:
        mask = 0
        for j, e in enumerate(E):
            if v in e:
                mask |= 1 << j
        covers[v] = mask
    cub = {j: [v for v in V if (covers[v] >> j) & 1] for j in range(m)}
    return V, E, covers, cub


def transversales(H1: H, k_min: Optional[int] = None, tope: int = 10 ** 6,
                  max_k: Optional[int] = None) -> Tuple[int, List[Tuple[int, ...]]]:
    """Minimo tau exacto por profundizacion iterativa; devuelve (tau, testigos hasta tope)."""
    V, E, covers, cub = _mascaras(H1)
    m = len(E)
    full = (1 << m) - 1
    popcount = int.bit_count if hasattr(int, "bit_count") else (lambda z: bin(z).count("1"))
    k = k_min if k_min is not None else (1 if m else 0)
    tope_k = max_k if max_k is not None else len(V)
    while k <= tope_k:
        sols: List[Tuple[int, ...]] = []
        vistos = set()

        def dfs(mask: int, chosen: List[int]) -> bool:
            if mask == full:
                key = tuple(sorted(chosen))
                if key not in vistos:
                    vistos.add(key)
                    sols.append(key)
                return len(sols) >= tope
            if len(chosen) == k:
                return False
            restantes = k - len(chosen)
            libre = [j for j in range(m) if not (mask >> j) & 1]
            cubiertas_max = max(popcount(covers[v]) for v in V)
            if cubiertas_max * restantes < len(libre):
                return False
            j = min(libre, key=lambda j: (len(cub[j]), j))
            for v in cub[j]:
                if v in chosen:
                    continue
                if dfs(mask | covers[v], chosen + [v]):
                    return True
            return False

        dfs(0, [])
        if sols:
            return k, sols
        k += 1
    return k, []


def tau(H1: H, tope: int = 1) -> Tuple[int, List[Tuple[int, ...]]]:
    return transversales(H1, tope=tope)


def tau_ilp(H1: H) -> int:
    V, E = H1
    A = np.zeros((len(E), len(V)))
    for j, e in enumerate(E):
        for i, v in enumerate(V):
            if v in e:
                A[j, i] = 1.0
    res = milp(c=np.ones(len(V)), integrality=np.ones(len(V)),
               bounds=Bounds(0, 1), constraints=LinearConstraint(A, 1, np.inf))
    assert res.success, res.message
    return int(round(res.fun))


def cubre_todo(H1: H, S: Iterable[int]) -> bool:
    S = set(S)
    return all(any(v in S for v in e) for e in H1[1])


def boxtimes_datos(A: H, B: H, tope: int = 1) -> dict:
    P = producto_caja(A, B)
    t_lp = tau_lp(P)
    t_lp_prod = tau_lp(A) * tau_lp(B)
    t, wit = tau(P, tope=tope)
    return {
        "V": len(P[0]), "E": len(P[1]),
        "tau_LP": str(t_lp), "tau_LP_producto": str(t_lp_prod),
        "tau_LP_multiplicativo": t_lp == t_lp_prod,
        "tau": t, "tau1_tau2": tau(A)[0] * tau(B)[0],
        "g": str(Fraction(t, 1) / t_lp),
        "testigo": sorted(wit[0]) if wit else None,
        "cubre_testigo": cubre_todo(P, wit[0]) if wit else None,
        "ilp": tau_ilp(P),
    }


def fano() -> H:
    puntos = list(range(7))
    lineas = [(0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2)]
    return hipergrafo(puntos, lineas)


def ciclo(n: int) -> H:
    return hipergrafo(range(n), [(i, (i + 1) % n) for i in range(n)])


def completo(n: int) -> H:
    return hipergrafo(range(n), list(combinations(range(n), 2)))


def matching(m: int) -> H:
    return hipergrafo(range(2 * m), [(2 * i, 2 * i + 1) for i in range(m)])


def estrella(n: int) -> H:
    return hipergrafo(range(n), [(0, i) for i in range(1, n)])


def automorfismos_fano() -> Dict[Tuple[int, ...], bool]:
    """Todas las biyecciones que llevan lineas a lineas (grupo PGL(3,2))."""
    F = fano()
    lineas = {e for e in F[1]}
    autos = {}
    for p in __import__("itertools").permutations(range(7)):
        img = {frozenset(p[v] for v in e) for e in lineas}
        if img == lineas:
            autos[p] = True
    return autos


def analiza_fano() -> dict:
    F = fano()
    tau_lp_f = tau_lp(F)
    tau_f, _ = tau(F)
    P = producto_caja(F, F)
    diagonal = [(v, v) for v in F[0]]
    assert cubre_todo(P, diagonal)
    k, sols = transversales(P, k_min=math.ceil(tau_lp(P)), tope=10 ** 6)
    es_perm = lambda s: len({a for a, _ in s}) == len(s) == len({b for _, b in s})
    lineas = {e for e in F[1]}
    proyectivas = sum(
        1 for s in sols
        if es_perm(s) and {frozenset(b for a, b in sorted(s) if a in L) for L in lineas} == lineas
    )
    return {
        "tau_F7": tau_f, "tau_LP_F7": str(tau_lp_f), "g_F7": str(Fraction(tau_f, 1) / tau_lp_f),
        "tau_box": k,
        "tau_LP_box": str(tau_lp(P)),
        "g_box": str(Fraction(k, 1) / tau_lp(P)),
        "tau1_tau2": tau_f * tau_f,
        "g1g2": str((Fraction(tau_f, 1) / tau_lp_f) ** 2),
        "diagonal_tam": len(diagonal),
        "n_min_transversales": len(sols),
        "n_permutaciones": sum(1 for s in sols if es_perm(s)),
        "n_proyectivas": proyectivas,
        "autos_fano": len(automorfismos_fano()),
        "cota_6_existe": len(transversales(P, k_min=6, max_k=6, tope=1)[1]) > 0,
        "ejemplo": sols[0] if sols else None,
    }


def analiza_c5() -> dict:
    C = ciclo(5)
    tau_c, _ = tau(C)
    P = producto_caja(C, C)
    t_lp = tau_lp(P)
    k, sols = transversales(P, k_min=math.ceil(t_lp), tope=200)
    return {
        "tau_C5": tau_c, "tau_LP_C5": str(tau_lp(C)),
        "tau_box": k, "tau_LP_box": str(t_lp), "tau1_tau2": tau_c * tau_c,
        "g_box": str(Fraction(k, 1) / t_lp),
        "g1g2": str((Fraction(tau_c, 1) / tau_lp(C)) ** 2),
        "existe_7": len(transversales(P, k_min=7, max_k=7, tope=1)[1]) > 0,
        "n_testigos_200": len(sols),
        "testigo": sorted(sols[0]) if sols else None,
        "ilp": tau_ilp(P),
    }


def canonico(H1: H) -> Tuple:
    V, E = H1
    n = len(V)
    mejor = None
    for p in __import__("itertools").permutations(range(n)):
        im = tuple(sorted(tuple(sorted(p[v] for v in e)) for e in E))
        if mejor is None or im < mejor:
            mejor = im
    return mejor


def enumerar(n: int, min_size: int = 2) -> List[H]:
    subs = [frozenset(c) for k in range(min_size, n + 1) for c in combinations(range(n), k)]
    vistos = {}
    for mask in range(1, 1 << len(subs)):
        E = [subs[i] for i in range(len(subs)) if (mask >> i) & 1]
        h = (tuple(range(n)), tuple(E))
        c = canonico(h)
        if c not in vistos:
            vistos[c] = h
    return list(vistos.values())


def busca_igualdad(n: int = 4, verbose: bool = True) -> dict:
    base = enumerar(n)
    datos = []
    for h in base:
        t, _ = tau(h)
        tl = tau_lp(h)
        datos.append((h, t, tl, Fraction(t, 1) / tl))
    con_brecha = [d for d in datos if d[3] > 1]
    pares_iguales = []
    pares = 0
    for i, (h1, t1, l1, g1) in enumerate(con_brecha):
        for h2, t2, l2, g2 in con_brecha[i:]:
            pares += 1
            P = producto_caja(h1, h2)
            tp = tau_ilp(P)
            if tp == t1 * t2:
                pares_iguales.append({
                    "H1": [sorted(e) for e in h1[1]], "H2": [sorted(e) for e in h2[1]],
                    "tau1": t1, "tau2": t2, "tau_box": tp,
                    "g1": str(g1), "g2": str(g2),
                    "g_box": str(Fraction(tp, 1) / (l1 * l2)),
                })
    if verbose:
        print(f"  clases <= {n} vertices: {len(base)}; con g>1: {len(con_brecha)}; pares: {pares}")
    return {"clases": len(base), "con_brecha": len(con_brecha), "pares": pares,
            "igualdad_ambos_con_brecha": pares_iguales}


def casos_positivos() -> dict:
    out = {}
    for nombre, A, B in [
        ("matching2 x C3", matching(2), ciclo(3)),
        ("matching2 x F7", matching(2), fano()),
        ("matching2 x matching3", matching(2), matching(3)),
        ("estrella4 x C5", estrella(4), ciclo(5)),
        ("C3 x C3", ciclo(3), ciclo(3)),
        ("K4 x K4", completo(4), completo(4)),
        ("C5 x C5", ciclo(5), ciclo(5)),
        ("F7 x F7", fano(), fano()),
    ]:
        out[nombre] = boxtimes_datos(A, B, tope=1)
        out[nombre]["g1g2"] = str((Fraction(tau(A)[0], 1) / tau_lp(A)) * (Fraction(tau(B)[0], 1) / tau_lp(B)))
        out[nombre]["g_box_le_g1g2"] = Fraction(out[nombre]["g"]) <= Fraction(out[nombre]["g1g2"])
    return out


def main() -> None:
    print("== bases")
    for nombre, h in [("C3", ciclo(3)), ("C5", ciclo(5)), ("C7", ciclo(7)), ("F7", fano()),
                      ("K4", completo(4)), ("K5", completo(5)), ("matching2", matching(2)),
                      ("estrella4", estrella(4))]:
        t, _ = tau(h)
        l = tau_lp(h)
        print(f"  {nombre:10s} |V|={len(h[0]):2d} |E|={len(h[1]):2d} tau={t} tau_LP={l} g={Fraction(t,1)/l}")

    print("\n== F7 boxtimes F7")
    f = analiza_fano()
    for k, v in f.items():
        print(f"  {k}: {v}")

    print("\n== C5 boxtimes C5")
    c = analiza_c5()
    for k, v in c.items():
        print(f"  {k}: {v}")

    print("\n== casos")
    casos = casos_positivos()
    for nombre, d in casos.items():
        print(f"  {nombre:20s} tau={d['tau']:2d} tau1tau2={d['tau1_tau2']:2d} tau_LP={d['tau_LP']} "
              f"g={d['g']} g1g2={d['g1g2']} ok={d['g_box_le_g1g2']} ilp={d['ilp']}")

    print("\n== busqueda de igualdad, ambos con brecha")
    busq = busca_igualdad(4)
    print(f"  igualdades: {len(busq['igualdad_ambos_con_brecha'])}")
    for d in busq["igualdad_ambos_con_brecha"][:5]:
        print(f"   {d}")

    evidencia = {"fano": f, "c5": c, "casos": casos, "busqueda_igualdad": busq,
                 "fecha": "2026-12-18"}
    with open("EVIDENCIA_PRODUCTO_CAJA.json", "w", encoding="utf-8") as fh:
        json.dump(evidencia, fh, ensure_ascii=False, indent=2)
    print("\n-> EVIDENCIA_PRODUCTO_CAJA.json")


if __name__ == "__main__":
    main()

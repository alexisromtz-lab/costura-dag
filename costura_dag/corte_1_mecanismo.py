"""Corte 1: mecanismo del falsador n=7.

(a) Enumera TODOS los vectores enteros n (sum=6) con A n >= 3.
(b) Para todo par (r,c) de vectores optimos, prueba si existe matriz 0/1 X
    con margenes r,c que corta todo producto e x f (transversal de tamano 6).
    Incluye pares r != c para distinguir simetria de realizabilidad.
(c) Registra si los margenes son realizables (Gale-Ryser / DFS) y cuantas
    matrices cumplen margenes pero fallan los rectangulos.
"""
from __future__ import annotations

import itertools
import json
from collections import Counter

E = [(0, 1, 2, 3), (0, 1, 5, 6), (0, 2, 3, 5), (0, 4, 6),
     (1, 2, 3, 5, 6), (1, 3, 4), (2, 4, 5), (2, 4, 6), (3, 4, 5, 6)]
N = 7
T = 3


def masks_of_edges():
    ms = []
    for e in E:
        m = 0
        for v in e:
            m |= 1 << v
        ms.append(m)
    return ms


EM = masks_of_edges()


def cover_ok(vec):
    for m in EM:
        s = 0
        for v in range(N):
            if (m >> v) & 1:
                s += vec[v]
        if s < T:
            return False
    return True


def enum_vectors(total):
    out = []

    def rec(i, rem, cur):
        if i == N:
            if rem == 0:
                v = tuple(cur)
                if cover_ok(v):
                    out.append(v)
            return
        for x in range(rem + 1):
            cur.append(x)
            rec(i + 1, rem - x, cur)
            cur.pop()

    rec(0, total, [])
    return out


def zeros(v):
    return tuple(i for i, x in enumerate(v) if x == 0)


def mul2(v):
    return tuple(i for i, x in enumerate(v) if x >= 2)


def active_edge_mask():
    return EM


def rect_constraints():
    rects = []
    for e in E:
        for f in E:
            cell = 0
            for i in e:
                for j in f:
                    cell |= 1 << (i * N + j)
            rects.append(cell)
    return rects


RECTS = rect_constraints()


def enumerate_matrices(r, c, limit=None):
    """Enumera matrices 0/1 con filas r, columnas c. Devuelve lista de masks 49 bits."""
    out = []
    row_options = []
    for i in range(N):
        row_options.append(list(itertools.combinations(range(N), r[i])))
    colrem = list(c)

    def rec(i, mask):
        if limit is not None and len(out) >= limit:
            return
        if i == N:
            out.append(mask)
            return
        # poda: suma restante de columnas debe igualar filas restantes
        if any(x < 0 for x in colrem):
            return
        for cols in row_options[i]:
            ok = True
            for j in cols:
                if colrem[j] <= 0:
                    ok = False
                    break
            if not ok:
                continue
            for j in cols:
                colrem[j] -= 1
            nm = mask
            for j in cols:
                nm |= 1 << (i * N + j)
            rec(i + 1, nm)
            for j in cols:
                colrem[j] += 1
            if limit is not None and len(out) >= limit:
                return

    rec(0, 0)
    return out


def hits_all(mask):
    for rm in RECTS:
        if not (mask & rm):
            return False
    return True


def main():
    vecs = {s: enum_vectors(s) for s in range(0, 7)}
    opt_total = min(s for s, vs in vecs.items() if vs)
    opt = vecs[opt_total]
    print("min suma tau_3 =", opt_total, "| num vectores optimos =", len(opt))
    print("vectores optimos:")
    for v in opt:
        print("  ", v, "zeros=", zeros(v), "mult>=2=", mul2(v))
    all_have_mult2 = all(mul2(v) for v in opt)
    any_01 = any(all(x in (0, 1) for x in v) for v in opt)
    print("todos con mult>=2:", all_have_mult2, "| algun 0/1:", any_01)

    # pares de margenes
    pairs = [(r, c) for r in opt for c in opt]
    feas_margins = 0
    feas_sym_margins = 0
    feas_hit = []
    sym_self_hit = []
    total_matrices = 0
    by_pair_stats = []
    for r, c in pairs:
        mats = enumerate_matrices(r, c)
        realizable = len(mats) > 0
        if realizable:
            feas_margins += 1
        hits = 0
        sym_hits = 0
        for m in mats:
            if hits_all(m):
                hits += 1
                if r == c:
                    sym_ok = True
                    for i in range(N):
                        for j in range(N):
                            if ((m >> (i * N + j)) & 1) != ((m >> (j * N + i)) & 1):
                                sym_ok = False
                                break
                        if not sym_ok:
                            break
                    if sym_ok:
                        sym_hits += 1
        total_matrices += len(mats)
        if hits:
            feas_hit.append({"r": r, "c": c, "num_matrices": len(mats), "hits": hits})
        if r == c:
            if realizable:
                feas_sym_margins += 1
            if sym_hits:
                sym_self_hit.append({"r": r, "sym_hits": sym_hits})
        by_pair_stats.append({
            "r": r, "c": c, "r_eq_c": r == c,
            "n_matrices": len(mats), "realizable": realizable, "hits": hits,
        })

    print("pares (r,c):", len(pairs), "| realizables por margenes:", feas_margins)
    print("matrices 0/1 con margenes:", total_matrices)
    print("pares con transversal tam 6:", len(feas_hit), feas_hit[:3])
    print("pares r=c realizables:", feas_sym_margins, "| simetricos que cortan:", len(sym_self_hit))

    # resumen por soporte (zeros) de r,c
    zero_hist = Counter((zeros(r), zeros(c)) for r, c in pairs if enumerate_matrices(r, c))
    hit_zero_hist = Counter((zeros(r), zeros(c)) for item in feas_hit for r, c in [(item["r"], item["c"])])

    # cuantos rectangulos falla cada una de las 168 matrices (r,c)=(v,v)
    if len(opt) == 1:
        v = opt[0]
        mats = enumerate_matrices(v, v)
        missed_hist = Counter()
        rect_hit_by_all = [0] * len(RECTS)
        for m in mats:
            miss = 0
            for ri, rm in enumerate(RECTS):
                if not (m & rm):
                    miss += 1
                    rect_hit_by_all[ri] += 1
            missed_hist[miss] += 1
        always_missed = sum(1 for x in rect_hit_by_all if x == len(mats))
        missed_info = {
            "missed_hist": dict(sorted(missed_hist.items())),
            "min_missed": min(missed_hist),
            "max_missed": max(missed_hist),
            "rectangles_always_missed": always_missed,
        }
    else:
        missed_info = None

    # Comprobar tambien: matrices que satisfacen SOLO margenes + que cada
    # margen es cubrimiento (automatico) vs rectangulos.
    # Distribucion de pares realizables por tipo de vectores.
    vec_type = Counter(v for v in opt)

    out = {
        "E": E,
        "n": N,
        "t": T,
        "min_sum_opt": opt_total,
        "num_opt_vectors": len(opt),
        "opt_vectors": opt,
        "all_opt_have_mult2": all_have_mult2,
        "any_opt_pure_01": any_01,
        "opt_mult_types": {str(k): v for k, v in vec_type.items()},
        "pairs_total": len(pairs),
        "pairs_realizable_margins": feas_margins,
        "pairs_r_eq_c": sum(1 for r, c in pairs if r == c),
        "pairs_r_eq_c_realizable": feas_sym_margins,
        "total_matrices_with_margins": total_matrices,
        "pairs_with_size6_transversal": len(feas_hit),
        "size6_transversals_examples": feas_hit[:10],
        "symmetric_transversals": sym_self_hit,
        "zero_hist_realizable": {str(k): v for k, v in zero_hist.items()},
        "missed_rectangles_stats": missed_info,
    }
    with open("corte_1_mecanismo.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("escrito corte_1_mecanismo.json")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Corte 34c: verificacion independiente (solo stdlib) del corte 34.

Comprueba:
  1. geometria PG(2,9) (91 puntos/rectas, 10 por recta, 10 por punto);
  2. que con n_0>=20 y n_4 in {2,3} solo existen las distribuciones D y E
     (con n_5=...=n_10=0);
  3. la identidad local -r_0+r_2+2r_3+3r_4 = 10+9*x_P y r_0<=10(1-x_P)
     sobre 50 subconjuntos deterministas de 20 puntos;
  4. las simetrias canonicas (incidencia, acciones AGL(1,9), grupo concurrente
     y toro del triangulo);
  5. los recibos JSON del corte 34 (Z_9 y Paley 47) y el testigo K_{19,19};
  6. periodicidad observada tau_24 = tau_1 + 47 en Paley 47.
"""
import json, math, os, random

HERE = os.path.dirname(os.path.abspath(__file__))


def add9(x, y): return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)
def mul9(x, y):
    a, b = x; c, d = y
    return ((a*c + 2*b*d) % 3, (a*d + b*c) % 3)
def inv9(x):
    a, b = x
    n = (a*a + b*b) % 3
    assert n != 0
    iv = 1 if n == 1 else 2
    return ((a*iv) % 3, (-b*iv) % 3)


ZERO9 = (0, 0); ONE9 = (1, 0); MENOS1 = (2, 0)
ELEMS = [(a, b) for a in range(3) for b in range(3)]
NONZERO = [x for x in ELEMS if x != ZERO9]


def build_pg9():
    def norm(v):
        for x in v:
            if x != ZERO9:
                ix = inv9(x)
                return tuple(mul9(ix, y) for y in v)
        return None
    pts = sorted({norm((x, y, z)) for x in ELEMS for y in ELEMS for z in ELEMS
                  if (x, y, z) != (ZERO9, ZERO9, ZERO9)})
    inc = set()
    for pi, p in enumerate(pts):
        for li, l in enumerate(pts):
            s = ZERO9
            for k in range(3):
                s = add9(s, mul9(p[k], l[k]))
            if s == ZERO9:
                inc.add((pi, li))
    return pts, inc


def nrm(v):
    for x in v:
        if x != ZERO9:
            ix = inv9(x)
            return tuple(mul9(ix, y) for y in v)
    return None


def distribuciones_validas():
    sols = []
    for n0 in range(20, 92):
        for n4 in (2, 3):
            def rec(kk, rem, s1, s2, acc):
                if kk > 10:
                    x3 = s2 - s1 + rem
                    n2 = s1 - rem - 2 * x3
                    n1 = rem - n2 - x3
                    if x3 >= 0 and n2 >= 0 and n1 >= 0:
                        d = dict(acc)
                        d.update({0: n0, 1: n1, 2: n2, 3: x3, 4: n4})
                        sols.append(d)
                    return
                for m in range(0, rem // kk + 1):
                    rec(kk + 1, rem - kk * m, s1 - kk * m,
                        s2 - (kk * (kk - 1) // 2) * m, {**acc, kk: m})
            rec(5, 91 - n0 - n4, 200 - 4 * n4, 190 - 6 * n4, {})
    return sols


def main():
    checks = {}
    pts, inc = build_pg9()
    lp = [[pp for pp in range(91) if (pp, ll) in inc] for ll in range(91)]
    pl = [[ll for ll in range(91) if (pp, ll) in inc] for pp in range(91)]
    pares_ok = True
    for a in range(91):
        sela = set(pl[a])
        for b in range(a + 1, 91):
            if len(sela & set(pl[b])) != 1:
                pares_ok = False
                break
        if not pares_ok:
            break
    checks['geometria_pg29'] = (len(pts) == 91 and len(inc) == 910 and
                                all(len(x) == 10 for x in lp) and
                                all(len(x) == 10 for x in pl) and pares_ok)

    sols = distribuciones_validas()
    D = [20, 1, 13, 55, 2]
    E = [20, 0, 16, 52, 3]
    vectors = sorted([s.get(k, 0) for k in range(5)] for s in sols)
    checks['distribuciones_solo_D_E'] = (
        vectors == sorted([D, E]) and
        all(all(s.get(k, 0) == 0 for k in range(5, 11)) for s in sols))
    checks['distribuciones_detalle'] = {'soluciones': vectors}

    rng = random.Random(20261222)
    local_ok = True
    for _ in range(50):
        S = set(rng.sample(range(91), 20))
        for pp in range(91):
            r = [0] * 11
            for ll in pl[pp]:
                kk = sum(1 for q in lp[ll] if q in S)
                r[kk] += 1
            xp = 1 if pp in S else 0
            if sum(r) != 10:
                local_ok = False
            if (-r[0] + sum((kk - 1) * r[kk] for kk in range(2, 11))) \
                    != 10 + 9 * xp:
                local_ok = False
            if r[0] > 10 * (1 - xp):
                local_ok = False
    checks['ecuacion_local_50_muestras'] = local_ok

    def idx(a, b, c): return pts.index(nrm((a, b, c)))
    L_X = idx(ONE9, ZERO9, ZERO9)
    L_Y = idx(ZERO9, ONE9, ZERO9)
    L_Z = idx(ZERO9, ZERO9, ONE9)
    L_XY = idx(ONE9, ONE9, ZERO9)
    P0 = idx(ZERO9, ZERO9, ONE9)
    V13 = idx(ZERO9, ONE9, ZERO9)
    V23 = idx(ONE9, ZERO9, ZERO9)
    A1_1 = idx(ZERO9, ONE9, ONE9)
    A2_1 = idx(ONE9, ZERO9, ONE9)
    B3_1 = idx(ONE9, MENOS1, ONE9)
    checks['simetria_incidencia'] = (
        P0 in lp[L_X] and P0 in lp[L_Y] and P0 in lp[L_XY] and
        V13 in lp[L_X] and V13 in lp[L_Z] and
        V23 in lp[L_Y] and V23 in lp[L_Z] and
        A1_1 in lp[L_X] and A2_1 in lp[L_Y] and B3_1 in lp[L_XY] and
        len({P0, V13, V23, A1_1, A2_1, B3_1}) == 6)

    agl = [(al, be) for al in NONZERO for be in ELEMS]
    pares = [(a, b) for a in ELEMS for b in ELEMS if a != b]
    agl_ok = len(agl) == 72
    if agl_ok:
        a0, b0 = pares[0]
        imgs = {(add9(mul9(al, a0), be), add9(mul9(al, b0), be))
                for al, be in agl}
        agl_ok = imgs == set(pares)
    checks['agl19_2transitiva'] = agl_ok

    conc_ok = True
    for al in NONZERO:
        for b1 in ELEMS:
            for b2 in ELEMS:
                # g = [[1,0,0],[0,1,0],[b2,b1,al]] (a=1, i=al, e=b2, f=b1)
                a = ONE9; e = b2; f = b1; i = al
                for t in ELEMS:
                    # L_X [0:1:t] -> t' = (f + i t)/a = b1 + al t
                    if add9(f, mul9(i, t)) != add9(mul9(al, t), b1):
                        conc_ok = False
                    # L_Y [1:0:t] -> t' = b2 + al t
                    if add9(e, mul9(i, t)) != add9(mul9(al, t), b2):
                        conc_ok = False
                    # L_XY [1:2:t] -> t' = al t + (b2 - b1)
                    z = add9(e, mul9(MENOS1, f))
                    if add9(z, mul9(i, t)) != \
                       add9(mul9(al, t), add9(b2, mul9(MENOS1, b1))):
                        conc_ok = False
    checks['grupo_concurrente_formula'] = conc_ok
    elems = [(al, b1, b2) for al in NONZERO for b1 in ELEMS for b2 in ELEMS]
    checks['grupo_concurrente_orden'] = len(elems) == 648
    trans_ok = True
    for a1 in ELEMS:
        for a2 in ELEMS:
            for a3 in ELEMS:
                den = add9(add9(a3, mul9(MENOS1, a2)), a1)  # a3 - a2 + a1
                if den == ZERO9:
                    continue
                al = inv9(den)
                b1 = mul9(MENOS1, mul9(al, a1))
                b2 = mul9(MENOS1, mul9(al, a2))
                if add9(mul9(al, a1), b1) != ZERO9:
                    trans_ok = False
                if add9(mul9(al, a2), b2) != ZERO9:
                    trans_ok = False
                if add9(mul9(al, a3), add9(b2, mul9(MENOS1, b1))) != ONE9:
                    trans_ok = False
    checks['grupo_concurrente_normaliza_triple'] = trans_ok

    toro_ok = True
    for lx in NONZERO:
        for lz in NONZERO:
            ly = mul9(lx, lz)
            a, b, c = ONE9, lz, ly
            for t in NONZERO:
                if mul9(inv9(b), mul9(c, t)) != mul9(lx, t):
                    toro_ok = False
                if mul9(inv9(a), mul9(c, t)) != mul9(ly, t):
                    toro_ok = False
                if mul9(inv9(a), mul9(b, t)) != mul9(lz, t):
                    toro_ok = False
    checks['toro_triangulo_formula'] = toro_ok

    # 5. recibos Z_9
    z = json.load(open(os.path.join(HERE, 'corte_34a_z9_s20_rectas_fijas.json')))
    res = z['resultados']
    esperados = {'D_p_in', 'D_p_out', 'E_conc_in', 'E_conc_out',
                 'E_tri_r0', 'E_tri_r1', 'E_tri_r2', 'E_tri_r3'}
    checks['z9_34a_recibo'] = (
        set(res) == esperados and
        all(res[c]['status'] == 'INFEASIBLE' for c in esperados) and
        z.get('todos_infeasible') is True and
        z.get('conclusion', '').startswith('s(Z_9)=19'))
    w = json.load(open(os.path.join(HERE, 'corte_33d_Z9_s19_testigo.json')))
    S, T = set(w['S']), set(w['T'])
    checks['z9_testigo_19_19'] = (
        len(S) == 19 and len(T) == 19 and
        all((q, l) not in inc for q in S for l in T))

    # 6. recibo Paley 47
    pal = json.load(open(os.path.join(HERE, 'corte_34b_paley47_quirurgico.json')))
    p = 47; k = 23; lam = 11
    Dq = sorted(x for x in range(1, p) if pow(x, (p - 1) // 2, p) == 1)
    blocks = [set((g + d) % p for d in Dq) for g in range(p)]
    pal_ok = (len(Dq) == k and len(blocks) == p and
              all(len(B) == k for B in blocks))
    ts = [1, 10, 11, 12, 22, 23, 24]
    pred = {1: 1, 10: 1, 11: 0, 12: 2, 22: 1, 23: 0, 24: 1}
    for t in ts:
        r = pal['resultados'].get(str(t))
        if not r or r.get('status') != 0 or not r.get('verified'):
            pal_ok = False
            continue
        x = r['x']
        if len(x) != p or any((not isinstance(v, int)) or v < 0 for v in x):
            pal_ok = False
            continue
        if sum(x) != r['tau']:
            pal_ok = False
        if any(sum(x[j] for j in B) < t for B in blocks):
            pal_ok = False
        cota = math.ceil(p * t / k)
        if r['cota_lp'] != cota or r['g_t'] != r['tau'] - cota:
            pal_ok = False
        if r['g_t'] != pred[t]:
            pal_ok = False
    checks['paley47_recibo'] = pal_ok
    checks['paley47_periodicidad_observada_t24'] = (
        pal['resultados']['24']['tau'] == pal['resultados']['1']['tau'] + 47)
    checks['paley47_tabla'] = {
        str(t): {'tau': pal['resultados'][str(t)]['tau'],
                 'cota_lp': pal['resultados'][str(t)]['cota_lp'],
                 'g_t': pal['resultados'][str(t)]['g_t']}
        for t in ts}

    todas = all(v is True for vv in checks.values()
                if isinstance(vv, bool) for v in [vv])
    checks['todas_ok'] = todas
    with open(os.path.join(HERE, 'corte_34c_verificacion.json'), 'w') as f:
        json.dump(checks, f, indent=1, ensure_ascii=False)
    print(json.dumps(checks, ensure_ascii=False, indent=1))
    return 0 if todas else 1


if __name__ == '__main__':
    raise SystemExit(main())

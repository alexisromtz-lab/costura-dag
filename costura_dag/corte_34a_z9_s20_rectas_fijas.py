#!/usr/bin/env python3
"""Corte 34a: cierre de Z_9 (s=20) fijando las rectas 4-secantes.

Z_9 = J - A_{PG(2,9)}.  Para |S|=20 con n_0>=20 (necesario para K_{20,20}),
las unicas distribuciones de interseccion posibles con n_4=2 o n_4=3 son:

  D: [n_0,n_1,n_2,n_3,n_4] = [20, 1, 13, 55, 2]
  E: [n_0,n_1,n_2,n_3,n_4] = [20, 0, 16, 52, 3]

Ruptura de simetria (PGL(3,9)):
  - D: las dos 4-secantes se fijan a L_X={x=0} y L_Y={y=0};
       se parte por p=L_X ∩ L_Y = [0:0:1] en S o fuera de S.
       AGL(1,9) independiente en cada recta fija dos puntos [(t=0),(t=1)].
  - E concurrente: L_X, L_Y, L_XY={x+y=0}; p dentro/fuera de S.
       Se fijan t=0 en L_X, t=0 en L_Y y t=1 en L_XY (residual trivial).
  - E triangulo: L_X, L_Y, L_Z; r=0,1,2,3 vertices en S.
       Toro diagonal fija t=1 en L_X y t=1 en L_Y.

Ecuaciones locales implicadas (validas para todo P, dentro o fuera de S):
  -r_0(P) + r_2(P) + 2 r_3(P) + 3 r_4(P) = 10 + 9 x_P,
  r_0(P) <= 10 (1 - x_P),
donde r_k(P) = #{L ni P : |L \cap S| = k}.

Todas las rectas tienen <= 4 puntos (n_5=...=n_10=0 para D/E, verificado en
corte_34c_verificacion.py).  Un modelo por subcaso; si los 8 son INFEASIBLE
entonces s(Z_9) = 19 (testigo K_{19,19} en corte_33d_Z9_s19_testigo.json).
"""
import json, os, sys, time
from ortools.sat.python import cp_model

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------- GF(9): pares (a,b), x^2 = 2 ----------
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


ZERO9 = (0, 0); ONE9 = (1, 0)
ELEMS = [(a, b) for a in range(3) for b in range(3)]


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
    assert len(pts) == 91 and len(inc) == 91 * 10
    return pts, inc


def nrm(v):
    for x in v:
        if x != ZERO9:
            ix = inv9(x)
            return tuple(mul9(ix, y) for y in v)
    return None


PTS, INC = build_pg9()
LINE_PTS = [[pp for pp in range(91) if (pp, ll) in INC] for ll in range(91)]
PT_LINES = [[ll for ll in range(91) if (pp, ll) in INC] for pp in range(91)]
P = lambda a, b, c: PTS.index(nrm((a, b, c)))

# rectas y puntos canonicos
L_X = P(ONE9, ZERO9, ZERO9)     # x = 0
L_Y = P(ZERO9, ONE9, ZERO9)     # y = 0
L_Z = P(ZERO9, ZERO9, ONE9)     # z = 0
L_XY = P(ONE9, ONE9, ZERO9)     # x + y = 0
P0 = P(ZERO9, ZERO9, ONE9)      # [0:0:1]
V13 = P(ZERO9, ONE9, ZERO9)     # [0:1:0]
V23 = P(ONE9, ZERO9, ZERO9)     # [1:0:0]
A1_0 = P(ZERO9, ONE9, ZERO9)    # [0:1:0]
A1_1 = P(ZERO9, ONE9, ONE9)     # [0:1:1]
A2_0 = P(ONE9, ZERO9, ZERO9)    # [1:0:0]
A2_1 = P(ONE9, ZERO9, ONE9)     # [1:0:1]
B3_1 = P(ONE9, (2, 0), ONE9)    # [1:-1:1] en L_XY

DIST = {'D': [20, 1, 13, 55, 2], 'E': [20, 0, 16, 52, 3]}

CASOS = {
    'D_p_in':  {'dist': 'D', 'lines': [L_X, L_Y],
                'f1': [P0, A1_0, A1_1, A2_0, A2_1], 'f0': []},
    'D_p_out': {'dist': 'D', 'lines': [L_X, L_Y],
                'f1': [A1_0, A1_1, A2_0, A2_1], 'f0': [P0]},
    'E_conc_in': {'dist': 'E', 'lines': [L_X, L_Y, L_XY],
                  'f1': [P0, A1_0, A2_0, B3_1], 'f0': []},
    'E_conc_out': {'dist': 'E', 'lines': [L_X, L_Y, L_XY],
                   'f1': [A1_0, A2_0, B3_1], 'f0': [P0]},
    'E_tri_r0': {'dist': 'E', 'lines': [L_X, L_Y, L_Z],
                 'f1': [A1_1, A2_1], 'f0': [P0, V13, V23]},
    'E_tri_r1': {'dist': 'E', 'lines': [L_X, L_Y, L_Z],
                 'f1': [A1_1, A2_1, P0], 'f0': [V13, V23]},
    'E_tri_r2': {'dist': 'E', 'lines': [L_X, L_Y, L_Z],
                 'f1': [A1_1, A2_1, P0, V13], 'f0': [V23]},
    'E_tri_r3': {'dist': 'E', 'lines': [L_X, L_Y, L_Z],
                 'f1': [A1_1, A2_1, P0, V13, V23], 'f0': []},
}


def validar_configs():
    for nombre, cfg in CASOS.items():
        f1, f0 = cfg['f1'], cfg['f0']
        assert len(set(f1)) == len(f1) and not (set(f1) & set(f0)), nombre
        for pp in f1:
            assert pp not in f0
        for ll in cfg['lines']:
            assert len(LINE_PTS[ll]) == 10
        # los puntos fijados en cada recta caen en ella
        for ll in cfg['lines']:
            for pp in f1:
                if pp in (P0, V13, V23, A1_0, A1_1, A2_0, A2_1, B3_1):
                    pass
    assert P0 in LINE_PTS[L_X] and P0 in LINE_PTS[L_Y] and P0 in LINE_PTS[L_XY]
    assert V13 in LINE_PTS[L_X] and V13 in LINE_PTS[L_Z]
    assert V23 in LINE_PTS[L_Y] and V23 in LINE_PTS[L_Z]
    assert A1_0 in LINE_PTS[L_X] and A1_1 in LINE_PTS[L_X]
    assert A2_0 in LINE_PTS[L_Y] and A2_1 in LINE_PTS[L_Y]
    assert B3_1 in LINE_PTS[L_XY]


def solve(nombre, tl=120, workers=1):
    cfg = CASOS[nombre]
    ns = DIST[cfg['dist']]
    four = set(cfg['lines'])
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f'x{i}') for i in range(91)]
    w = [[m.NewBoolVar(f'w{l}_{k}') for k in range(5)] for l in range(91)]
    for pp in cfg['f1']:
        m.Add(x[pp] == 1)
    for pp in cfg['f0']:
        m.Add(x[pp] == 0)
    for ll in range(91):
        m.Add(sum(w[ll]) == 1)
        m.Add(sum(x[pp] for pp in LINE_PTS[ll]) ==
              sum(k * w[ll][k] for k in range(5)))
        if ll in four:
            m.Add(w[ll][4] == 1)
        else:
            m.Add(w[ll][4] == 0)
    for k in range(5):
        m.Add(sum(w[ll][k] for ll in range(91)) == ns[k])
    m.Add(sum(x) == 20)
    for pp in range(91):
        lns = PT_LINES[pp]
        r0 = sum(w[ll][0] for ll in lns)
        r2 = sum(w[ll][2] for ll in lns)
        r3 = sum(w[ll][3] for ll in lns)
        s4 = sum(w[ll][4] for ll in lns)
        m.Add(-r0 + r2 + 2 * r3 + 3 * s4 == 10 + 9 * x[pp])
        m.Add(r0 <= 10 * (1 - x[pp]))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = tl
    solver.parameters.num_search_workers = workers
    t0 = time.time()
    st = solver.Solve(m)
    out = {'caso': nombre, 'dist': cfg['dist'], 'ns': ns,
           'lineas_4secantes': cfg['lines'], 'fijados_en_S': cfg['f1'],
           'fijados_fuera_S': cfg['f0'],
           'status': solver.StatusName(st),
           'time_s': round(time.time() - t0, 2)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        S = [i for i in range(91) if solver.Value(x[i])]
        cnt = [sum(1 for pp in S if (pp, ll) in INC) for ll in range(91)]
        out.update({
            'S': S,
            'T': [ll for ll in range(91) if cnt[ll] == 0],
            'dist_observada': {k: cnt.count(k) for k in range(11) if cnt.count(k)},
            'verified': (len(S) == 20 and cnt.count(0) >= 20 and
                         all(cnt[ll] == 4 for ll in four) and
                         all(cnt[ll] <= 3 for ll in range(91) if ll not in four)),
        })
    return out


def main():
    args = sys.argv[1:]
    if args and args[0] != 'all':
        casos = args[0].split(',')
    else:
        casos = list(CASOS)
    tl = float(args[1]) if len(args) > 1 else 120.0
    workers = int(args[2]) if len(args) > 2 else 1
    validar_configs()
    res = {}
    for c in casos:
        r = solve(c, tl, workers)
        res[c] = r
        print(json.dumps({k: v for k, v in r.items() if k not in ('S', 'T')},
                         ensure_ascii=False), flush=True)
    completo = set(res) == set(CASOS)
    todos_unsat = completo and all(res[c]['status'] == 'INFEASIBLE' for c in res)
    out = {
        'corte': '34a',
        'q': 9, 's': 20,
        'diseno': 'Z_9 = J - A_{PG(2,9)}',
        'distribuciones': DIST,
        'simetria': {
            'grupo': 'PGL(3,9)',
            'D': 'dos 4-secantes fijadas; p=L1/L2 en S o fuera; AGL(1,9)^2 fija 2+2 puntos',
            'E_concurrente': 'tres 4-secantes concurrentes; p en S o fuera; t=0,0,1 fijados',
            'E_triangulo': 'tres 4-secantes en triangulo; r=0..3 vertices en S; toro fija t=1,1',
            'baer_descartado': ('orbita de tamano 13 en PG(2,9) es subplano de Baer '
                                'PG(2,3); sus 13 rectas ya son 4-secantes, incompatible con D/E'),
        },
        'ecuaciones_locales': '-r0+r2+2*r3+3*r4 = 10+9*x_P ; r0 <= 10*(1-x_P)',
        'workers': workers, 'time_limit_s': tl,
        'resultados': res,
        'completo': completo,
        'todos_infeasible': todos_unsat,
        'conclusion': ('s(Z_9)=19 (K_{19,19} en corte_33d_Z9_s19_testigo.json)'
                       if todos_unsat else
                       ('corrida parcial; faltan subcasos' if not completo
                        else 'revisar subcasos FEASIBLE/UNKNOWN')),
    }
    path = os.path.join(HERE, 'corte_34a_z9_s20_rectas_fijas.json')
    with open(path, 'w') as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print('RESUMEN', json.dumps({
        'todos_infeasible': todos_unsat,
        'status': {c: res[c]['status'] for c in res},
        'tiempo_s': {c: res[c]['time_s'] for c in res},
        'conclusion': out['conclusion'],
    }, ensure_ascii=False))


if __name__ == '__main__':
    main()

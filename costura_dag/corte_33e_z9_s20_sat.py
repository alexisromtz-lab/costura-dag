#!/usr/bin/env python3
"""Corte 33e: SAT exacto de K_{20,20} en Z_9=PG(2,9) por máxima colinealidad.

Si |S|=20 y n0(S)>=20 (necesario para K20,20), las ecuaciones de diseño
impiden max_linea >= 6 (MILP: max n5<=1, n6..n10=0). Por tanto m=max|L∩S| in {3,4,5}.
Se fija una recta L0 con exactamente m puntos de S, se usan hasta 3 puntos
fijados (PGL(2,9) es 3-transitivo) y, para m=4,5, se ramifica sobre las posiciones
restantes en L0. Ademas se impone sum_{p en L} x_p <= m para toda recta L.
"""
import itertools, json, os, sys, time
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
import corte_33d_z8_z9_particion as z

HERE = os.path.dirname(os.path.abspath(__file__))
pts, lns, inc, _ = z.build_pg(9)
ONE9 = (1, 0); Z9 = (0, 0)
def nrm(v):
    for x in v:
        if x != Z9:
            return tuple(z.mul9(z.inv9(x), y) for y in v)

line_pts = [[p for p in range(91) if (p, l) in inc] for l in range(91)]
# L0: recta z=0; contiene (1,0,0), (0,1,0), (1,1,0)
p1 = pts.index(nrm((ONE9, Z9, Z9)))
p2 = pts.index(nrm((Z9, ONE9, Z9)))
p3 = pts.index(nrm((ONE9, ONE9, Z9)))
L0 = next(l for l in range(91) if p1 in line_pts[l] and p2 in line_pts[l] and p3 in line_pts[l])
mode_global = {'cap3': False}
p4 = pts.index(nrm((Z9, Z9, ONE9)))
assert p4 not in line_pts[L0]
resto_L0 = [p for p in line_pts[L0] if p not in (p1, p2, p3)]
assert len(line_pts[L0]) == 10 and len(resto_L0) == 7


def solve_case(m, extra_fijos, timeout_s=60):
    """m=max colinealidad; extra_fijos = puntos adicionales en L0 ademas de p1,p2,p3."""
    fijos = [p1, p2, p3] + list(extra_fijos)
    assert len(fijos) == m and L0 in [l for l in range(91) if fijos[0] in line_pts[l]]
    fijos_set = set(fijos)
    fijos_tot = fijos + [p4]
    no_fijos_L0 = set(line_pts[L0]) - fijos_set  # deben estar fuera de S
    # x_p = p+1 ; y_l = 92 + l
    Y0 = 92
    top = 91 + 91
    clauses = []
    for p in fijos_tot:
        clauses.append([p + 1])
    for p in no_fijos_L0:
        clauses.append([-(p + 1)])
    # toda recta <= m puntos de S (excepto L0 que ya tiene exactamente m por fijos)
    cap_otras = 3 if (m == 5 or mode_global.get('cap3', False)) else m
    for l in range(91):
        if l == L0:
            continue
        lits = [p + 1 for p in line_pts[l]]
        enc = CardEnc.atmost(lits=lits, bound=cap_otras, top_id=top, encoding=EncType.seqcounter)
        clauses.extend(enc.clauses); top = enc.nv
    # y_l => linea l evita S: (-x_p or -y_l)
    forb_lines = set()
    for p in fijos_tot:
        for l in range(91):
            if p in line_pts[l]:
                forb_lines.add(l)
    for l in forb_lines:
        clauses.append([-(Y0 + l)])
    for l in range(91):
        if l in forb_lines:
            continue
        for p in line_pts[l]:
            clauses.append([-(p + 1), -(Y0 + l)])
    # sum x = 20
    enc = CardEnc.equals(lits=[p + 1 for p in range(91)], bound=20,
                         top_id=top, encoding=EncType.seqcounter)
    clauses.extend(enc.clauses); top = enc.nv
    # sum y = 20 (solo lineas no prohibidas)
    ylits = [Y0 + l for l in range(91) if l not in forb_lines]
    enc = CardEnc.equals(lits=ylits, bound=20, top_id=top, encoding=EncType.seqcounter)
    clauses.extend(enc.clauses); top = enc.nv
    with Solver(name='glucose42', bootstrap_with=clauses) as sol:
        ts = time.time()
        sat = sol.solve()
        dt = round(time.time() - ts, 2)
        out = {'m': m, 'fijos_L0': fijos, 'sat': bool(sat), 'time_s': dt,
               'vars': top, 'clauses': len(clauses),
               'rem_lineas_y': len(ylits)}
        if sat:
            model = set(v for v in sol.get_model() if v > 0)
            S = [p for p in range(91) if p + 1 in model]
            T = [l for l in range(91) if Y0 + l in model]
            cnt = [sum(1 for p in S if (p, l) in inc) for l in range(91)]
            out.update({'S': S, 'T': T,
                        'verified': (len(S) == len(T) == 20 and
                                     all((p, l) not in inc for p in S for l in T)),
                        'n0': cnt.count(0),
                        'dist': {i: cnt.count(i) for i in range(11) if cnt.count(i)}})
        return out


if __name__ == '__main__':
    modo = sys.argv[1] if len(sys.argv) > 1 else '3'
    ruta = os.path.join(HERE, 'corte_33e_z9_s20_sat.json')
    datos = json.load(open(ruta)) if os.path.exists(ruta) else {'casos': []}
    if modo == '3':
        casos = [(3, [])]
    elif modo == '4':
        casos = [(4, [q]) for q in resto_L0]
    elif modo == '5':
        casos = [(5, list(qs)) for qs in itertools.combinations(resto_L0, 2)]
    elif modo.startswith('4:'):
        idx = int(modo.split(':')[1]); casos = [(4, [resto_L0[idx]])]
        ruta = os.path.join(HERE, f'corte_33e_z9_s20_sat_m4_{idx}.json')
        datos = {'casos': []}
    elif modo.startswith('4one:'):
        idx = int(modo.split(':')[1]); casos = [(4, [resto_L0[idx]])]
        mode_global['cap3'] = True
        ruta = os.path.join(HERE, f'corte_33e_z9_s20_sat_m4one_{idx}.json')
        datos = {'casos': []}
    elif modo.startswith('5:'):
        idx = int(modo.split(':')[1]); qs = list(itertools.combinations(resto_L0, 2))[idx]
        casos = [(5, list(qs))]
        ruta = os.path.join(HERE, f'corte_33e_z9_s20_sat_m5_{idx}.json')
        datos = {'casos': []}
    else:
        raise SystemExit('modo 3|4|5|4:i|5:i')
    for m, extra in casos:
        print('caso', m, extra, flush=True)
        r = solve_case(m, extra)
        print(json.dumps({k: v for k, v in r.items() if k not in ('S', 'T')}, ensure_ascii=False), flush=True)
        datos['casos'].append(r)
        with open(ruta, 'w') as f:
            json.dump(datos, f, indent=1, ensure_ascii=False)
        if r.get('sat'):
            print('SAT S', r['S']); print('SAT T', r['T']); print('verified', r['verified'])
            break

#!/usr/bin/env python3
"""Corte 33e: búsqueda de S de 20 puntos en PG(2,9) con >=20 rectas disjuntas.

Maximiza n0(S) = número de rectas que evitan S, |S|=20. Si n0>=20, se obtiene
un K_{20,20} en el complemento de la incidencia (T = 20 rectas disjuntas).
Recocido simulado con intercambio de un punto dentro/fuera de S.
"""
import json, math, os, random, sys, time
from datetime import datetime
import corte_33d_z8_z9_particion as z

HERE = os.path.dirname(os.path.abspath(__file__))
pts, lns, inc, _ = z.build_pg(9)
V = len(pts)  # 91
LINEAS_DE = [set() for _ in range(V)]
for p, l in inc:
    LINEAS_DE[p].add(l)
LINEAS_DE = [tuple(sorted(x)) for x in LINEAS_DE]


def n0_of(S):
    cnt = [0] * V
    for p in S:
        for l in LINEAS_DE[p]:
            cnt[l] += 1
    return sum(1 for c in cnt if c == 0), cnt


def verifica(S, T):
    ok = (len(S) == len(T) == 20 and len(set(S)) == 20 and len(set(T)) == 20 and
          all((p, l) not in inc for p in S for l in T))
    return ok


def corre(seed, seconds, T0=2.0, T1=0.02):
    rnd = random.Random(seed)
    t_end = time.time() + seconds
    best = -1
    bestS = None
    reinicios = 0
    while time.time() < t_end:
        reinicios += 1
        S = set(rnd.sample(range(V), 20))
        cnt = [0] * V
        for p in S:
            for l in LINEAS_DE[p]:
                cnt[l] += 1
        n0 = sum(1 for c in cnt if c == 0)
        t0 = time.time()
        while time.time() < t_end:
            frac = min(1.0, (time.time() - t0) / max(1.0, seconds / 3))
            temp = T0 * ((T1 / T0) ** frac)
            p_out = rnd.choice(tuple(S))
            p_in = rnd.randrange(V)
            while p_in in S:
                p_in = rnd.randrange(V)
            # delta n0 al quitar p_out y añadir p_in
            dn = 0
            for l in LINEAS_DE[p_out]:
                if cnt[l] == 1:
                    dn -= 1   # 1 -> 0
                cnt[l] -= 1
            for l in LINEAS_DE[p_in]:
                if cnt[l] == 0:
                    dn += 1   # 0 -> 1
                cnt[l] += 1
            if dn >= 0 or rnd.random() < math.exp(dn / temp):
                S.remove(p_out); S.add(p_in)
                n0 += dn
            else:
                for l in LINEAS_DE[p_in]:
                    cnt[l] -= 1
                for l in LINEAS_DE[p_out]:
                    cnt[l] += 1
            if n0 > best:
                best = n0; bestS = sorted(S)
                if best >= 20:
                    _, cnt2 = n0_of(bestS)
                    T = [l for l, c in enumerate(cnt2) if c == 0][:20]
                    return best, bestS, T, reinicios
            if time.time() - t0 > seconds / 3:
                break
    _, cnt = n0_of(bestS)
    T = [l for l, c in enumerate(cnt) if c == 0][:20]
    return best, bestS, T, reinicios


if __name__ == '__main__':
    seconds = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261222
    t0 = time.time()
    best, S, T, reinc = corre(seed, seconds)
    ok = (best >= 20 and verifica(S, T))
    out = {'corte': '33e', 'q': 9, 's_objetivo': 20, 'seed': seed,
           'mejor_n0': best, 'reinicios': reinc,
           'tiempo_s': round(time.time() - t0, 1),
           'S': S, 'T': T,
           'verificado_K20': ok,
           'fecha': datetime.now().isoformat(timespec='seconds')}
    ruta = os.path.join(HERE, 'corte_33e_z9_s20_sa.json')
    if ok or not os.path.exists(ruta):
        with open(ruta, 'w') as f:
            json.dump(out, f, indent=1)
    print(json.dumps(out, ensure_ascii=False))

"""Fase 10b3 (refinada): teorema de dualidad por complemento en n=7,
4-uniforme, mediante exhaustión finita de patrones.

Intentos ingenuos previos (falsos) y su corrección:

  A) NO es cierto que sum(v)<=5 cubriendo E (4-uniforme) fuerce tau(E)<=2:
     fallan 21 patrones, todos permutaciones de (0,0,1,1,1,1,1). Para cada
     uno, la familia maximal A_v = {4-conjuntos con >=3 en el 5-conjunto}
     tiene m=25, tau=3, tau_3=5. Caracteriza la capa tau_3=5:
       tau(E)=3 y tau_3(E)=5  <=>  E subset A_v para algun 5-conjunto.
     (La otra dirección: si tau_3(E)=5, un patron de suma 5 que cubre E debe
      ser una de esas 21 permutaciones; y ningun patron de suma <=4 permite
      tau=3, pues no esta entre las 21 fallas.)

  B) NO es cierto que sum(v)<=6 cubriendo E^c (3-uniforme) fuerce tau(E)<=2:
     fallan 567 patrones. Pero para TODOS ellos la familia maximal permitida
     E_allowed = {e : V\\e in A_v} tiene (tau, tau_3) = (3, 5), nunca
     tau_3=6. De ahi el teorema refinado:

TEOREMA. Sea E 4-uniforme en n=7 con tau(E)=3 y tau_3(E)=6. Entonces
    tau_3(E^c) = 7   (y por tanto tau_3(E)+tau_3(E^c) = 13 = 2n-1).

Prueba. tau_3(E^c)<=7 por v=1^7. Si tau_3(E^c)<=6, hay v sum<=6 que cubre
C=E^c, i.e. C subset A_v. Si v no es falla-B, existe par {a,b} fuera de todo
triple de A_v => tau(E)<=2, contradiccion. Si v es falla-B, E subset
E_allowed(v), cuyo tau_3 = 5 => tau_3(E)<=5, contradiccion.  QED.

Capa tau_3=5: observado en 64 subfamilias (56 aleatorias + 8 minimales) que
tau_3(E^c)=6 (suma 11); conjetura abierta.
"""
from __future__ import annotations

import itertools
import json
import os
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
FOUR = [tuple(c) for c in itertools.combinations(range(N), 4)]
TRIP = [tuple(c) for c in itertools.combinations(range(N), 3)]
PAIRS = list(itertools.combinations(range(N), 2))


def vecs_le(summax):
    def rec(i, rem, cur):
        if i == N:
            yield tuple(cur)
            return
        for x in range(min(3, rem) + 1):
            cur.append(x)
            yield from rec(i + 1, rem - x, cur)
            cur.pop()
    yield from rec(0, summax, [])


def wsum(v, e):
    return sum(v[i] for i in e)


def tau_h(E):
    for k in range(1, N + 1):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc & set(e) for e in E):
                return k
    return N


def tau3(E):
    if not E:
        return 0
    A = np.zeros((len(E), N))
    for i, e in enumerate(E):
        for v in e:
            A[i, v] = 1
    r = milp(np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 3),
             constraints=LinearConstraint(A, 3, np.inf),
             options={"time_limit": 60})
    if not r.success:
        raise RuntimeError(r.message)
    return int(round(r.fun))


def main():
    # A: fallas
    Afail = []
    for v in vecs_le(5):
        Av = [e for e in FOUR if wsum(v, e) >= 3]
        ok = any(all((a in e) or (b in e) for e in Av) for a, b in PAIRS)
        if not ok:
            Afail.append(v)
    a_types = Counter(tuple(sorted(v)) for v in Afail)
    a_stats = []
    for typ in a_types:
        v = typ
        Av = [e for e in FOUR if wsum(v, e) >= 3]
        a_stats.append({"patron_ordenado": list(typ), "multiplicidad": a_types[typ],
                        "m_max": len(Av), "tau": tau_h(Av), "tau_3": tau3(Av)})

    # B: fallas y familias maximales permitidas
    Bfail = []
    for v in vecs_le(6):
        Av = [c for c in TRIP if wsum(v, c) >= 3]
        ok = any(all(not ((a in c) and (b in c)) for c in Av) for a, b in PAIRS)
        if not ok:
            Bfail.append(v)
    b_dist = Counter()
    b_bad = 0
    for v in Bfail:
        Av = [c for c in TRIP if wsum(v, c) >= 3]
        Avset = set(Av)
        Eall = [e for e in FOUR if tuple(sorted(set(range(N)) - set(e))) in Avset]
        th = tau_h(Eall)
        t3 = tau3(Eall)
        b_dist[(th, t3)] += 1
        if th >= 3 and t3 >= 6:
            b_bad += 1

    out = {
        "N": N,
        "A_fallas": {
            "n": len(Afail),
            "tipos_ordenados": [list(t) for t in a_types],
            "por_tipo": a_stats,
            "lectura": "las fallas son permutaciones de (0,0,1,1,1,1,1); A_v max m=25, tau=3, tau_3=5",
        },
        "B_fallas": {
            "n": len(Bfail),
            "dist_tau_tau3_familia_maxima": [
                {"tau": k[0], "tau_3": k[1], "cuenta": v}
                for k, v in sorted(b_dist.items())
            ],
            "contraejemplos_tau3_6": b_bad,
        },
        "teorema": {
            "enunciado": "E 4-uniforme n=7, tau(E)=3 y tau_3(E)=6 => tau_3(E^c)=7 (y suma 13)",
            "prueba": "exhaustion de patrones A/B; |B_fallas| con tau_3(Eall)=5",
            "valido": b_bad == 0,
        },
        "capa_tau3_5": "tau(E)=3, tau_3(E)=5 <=> E subset A_v (>=3 en un 5-conjunto); tau_box=5, D=0; tau_3(E^c)=6 observado (conjetura)",
    }
    path = os.path.join(HERE, "corte_10b3_teorema_patrones.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("A fallas:", len(Afail), "tipos:", a_stats)
    print("B fallas:", len(Bfail), "dist:", dict(b_dist), "contraej t3=6:", b_bad)
    print("escrito", path)


if __name__ == "__main__":
    main()

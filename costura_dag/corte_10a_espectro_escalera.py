"""Fase 10a: espectro de cubrimientos optimos en las 76 orbitas S6 de la
escalera K_6^3 (m=15..20).

Para cada orbita representativa (hipergrafo realizado E de 4-uniforme con
vertices 0..5 y ceros) se enumeran TODOS los cubrimientos 3-fold de suma 6
(el minimo tau_3=6 en toda la escalera) y se registra:
  - numero de optimos,
  - si w6 = 1 sobre {0..5} y 0 en los ceros esta entre ellos,
  - patrones (soporte y pesos),
  - si hay optimos que usan ceros o pesos 2/3.

Esto convierte el "conteo de optimos" en invariante de familia sobre la
escalera.
"""
from __future__ import annotations

import itertools
import json
import os
import time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))


def parts(rem, maxv, maxn):
    if rem == 0:
        yield ()
        return
    if maxn == 0:
        return
    for x in range(min(rem, maxv), 0, -1):
        for rest in parts(rem - x, x, maxn - 1):
            yield (x,) + rest


def covers_sum6(N, E):
    Emasks = []
    for e in E:
        mm = 0
        for v in e:
            mm |= 1 << v
        Emasks.append(mm)
    out = []
    for pat in parts(6, 3, N):
        for sup in itertools.combinations(range(N), len(pat)):
            ok = True
            for em in Emasks:
                ws = 0
                for i, x in zip(sup, pat):
                    if (em >> i) & 1:
                        ws += x
                if ws < 3:
                    ok = False
                    break
            if ok:
                v = [0] * N
                for i, x in zip(sup, pat):
                    v[i] = x
                out.append(tuple(v))
    return out


def main():
    d = json.load(open(os.path.join(HERE, "corte_8a_escalera_k6.json")))
    rows = []
    t0 = time.time()
    for esc in d["escalera"]:
        for r in esc["orbitas"]:
            N = r["N"]
            E = [tuple(e) for e in r["E"]]
            z = r["zeros"]
            w6 = tuple([1] * 6 + [0] * z)
            covs = covers_sum6(N, E)
            has_w6 = w6 in covs
            usa_ceros = sum(1 for c in covs if any(c[v] > 0 for v in range(6, N)))
            usa_peso23 = sum(1 for c in covs if any(x >= 2 for x in c))
            rows.append({
                "m": r["m"], "N": N, "zeros": z,
                "tau": r["tau"], "tau_3": r["tau_3"], "tau_box": r["tau_box"],
                "D": r["D"], "orbit_size": r["orbit_size"],
                "n_optimos": len(covs),
                "w6_presente": has_w6,
                "optimos_con_ceros": usa_ceros,
                "optimos_con_peso23": usa_peso23,
            })
    dt = round(time.time() - t0, 1)
    dist = Counter((x["m"], x["n_optimos"], x["w6_presente"]) for x in rows)
    # resumen por m
    resumen_m = {}
    for m in sorted({x["m"] for x in rows}):
        sub = [x for x in rows if x["m"] == m]
        resumen_m[str(m)] = {
            "orbitas": len(sub),
            "n_optimos_dist": {str(k): v for k, v in
                               sorted(Counter(x["n_optimos"] for x in sub).items())},
            "todas_w6": all(x["w6_presente"] for x in sub),
            "orbitas_con_optimo_unico": sum(1 for x in sub if x["n_optimos"] == 1),
            "orbitas_con_ceros_en_optimos": sum(1 for x in sub if x["optimos_con_ceros"] > 0),
        }
    out = {
        "n_orbitas": len(rows),
        "resumen_por_m": resumen_m,
        "orbitas": rows,
        "tiempo_s": dt,
    }
    path = os.path.join(HERE, "corte_10a_espectro_escalera.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("orbitas", len(rows), "tiempo", dt)
    for k, v in resumen_m.items():
        print("m", k, v)
    print("dist(m, n_optimos, w6)", {str(k): v for k, v in sorted(dist.items())})
    print("escrito", path)


if __name__ == "__main__":
    main()

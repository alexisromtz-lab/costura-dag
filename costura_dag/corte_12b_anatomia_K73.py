"""Fase 12b: anatomia exacta de los optimos de caja en K_7^3 (tau_box=16).

Objetivo (Fase 12, punto 2): caracterizar los optimos de caja en K_7^3
(35 triples, tau=5, tau_3=7, tau_box=16, D^c=9) y comparar con los niveles
tau_c=3 (tau_box=9) y tau_c=4 (tau_box=11) de los complementos 3-uniformes
de 17 triples (§20.4/§21.2).

Reformulacion exacta (se verifica sobre el optimo calculado):
  B subset [7]x[7] corta todo e x f (e,f triples) sii el digrafo D_B con
  arcos (i,j) in B cumple: para toda terna e, |N^+(e)| >= 5.
  Con A_i = [7] \ N^+(i) (ceros de la fila i), equivale a:
  toda terna T subset [7] esta contenida en como maximo 2 de los A_i.
  En la matriz Z = 1 - B: Z no tiene ningun submatriz 3x3 todo-uno
  (Zarankiewicz bipartito), luego tau_box(K_7^3) = 49 - z(7,7;3,3)
  y z(7,7;3,3) = 33.

Se certifica por MILP:
  (a) tau_box(K_7^3) = 16 (optimo exacto);
  (b) cota de cubos: sum |A_i| = 33 y sum C(|A_i|,3) <= 2*C(7,3) = 70 deja
      solo 7 perfiles de grados de salida; el MILP muestra que SOLO el perfil
      (1,2,2,2,3,3,3) es factible (los otros 6 son infactibles);
  (c) espectro de la diagonal: todo conteo 0..7 de pares diagonales es
      realizable entre los optimos (la diagonal no es invariante);
  (d) muestra de optimos via objetivos aleatorios con sum x = 16:
      estadisticas de perfiles, diagonal, Aut, clases S_7 (Orbitas);
  (e) comparacion con clase 1 (tau_c=3 -> tau_box=9) y clase 0
      (tau_c=4 -> tau_box=11) de corte_7c_4uniforme_clases.json.

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, scipy 1.13.1,
numpy 2.0.2). Maximo 4 procesos:
  - 1 proceso --exact (optimo + perfiles + espectro + clases)
  - 3 procesos --worker k --nw 3 --samples 16 (48 muestras en total)
  - luego 1 proceso --merge.

Uso:
  /usr/bin/python3 -B corte_12b_anatomia_K73.py --exact
  /usr/bin/python3 -B corte_12b_anatomia_K73.py --worker k --nw 3 --samples 16
  /usr/bin/python3 -B corte_12b_anatomia_K73.py --merge
"""
from __future__ import annotations

import glob
import itertools
import json
import os
import sys
import time
from collections import Counter

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
N = 7
TRIP = [tuple(c) for c in itertools.combinations(range(N), 3)]
CLASES_JSON = os.path.join(HERE, "corte_7c_4uniforme_clases.json")


def box_rows(E):
    rows = []
    for e in E:
        for f in E:
            row = np.zeros(N * N)
            for i in e:
                for j in f:
                    row[i * N + j] = 1
            rows.append(row)
    return np.array(rows)


def tau_h(E):
    if not E:
        return 0
    sets = [set(e) for e in E]
    for k in range(1, N + 1):
        for c in itertools.combinations(range(N), k):
            sc = set(c)
            if all(sc & s for s in sets):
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
             options={"time_limit": 60, "mip_rel_gap": 0.0})
    if not r.success:
        raise RuntimeError(r.message)
    return int(round(r.fun))


def complement7(E):
    return [tuple(sorted(set(range(N)) - set(e))) for e in E]


def rows_from_mask(mask):
    rows = []
    for i in range(N):
        r = 0
        for j in range(N):
            if (mask >> (i * N + j)) & 1:
                r |= 1 << j
        rows.append(r)
    return tuple(rows)


def mask_from_x(x):
    mask = 0
    for idx, v in enumerate(x):
        if v > 0.5:
            mask |= 1 << idx
    return mask


def stats_mask(mask):
    rows = rows_from_mask(mask)
    outd = tuple(sorted(bin(r).count("1") for r in rows))
    cols = [0] * N
    for i in range(N):
        for j in range(N):
            if (mask >> (i * N + j)) & 1:
                cols[j] += 1
    ind = tuple(sorted(cols))
    diag = sum(1 for i in range(N) if (mask >> (i * N + i)) & 1)
    return {"out_profile": outd, "in_profile": ind, "diag": diag,
            "rows_7bit": rows}


def verifica_caja(mask, E):
    rows = rows_from_mask(mask)
    fsets = [sum(1 << j for j in f) for f in E]
    for e in E:
        for fm in fsets:
            if not any(rows[i] & fm for i in e):
                return False
    return True


def verifica_vecindad_salida(mask):
    rows = rows_from_mask(mask)
    for e in TRIP:
        u = 0
        for i in e:
            u |= rows[i]
        if bin(u).count("1") < 5:
            return False
    return True


# --- canonizacion y |Aut| bajo S_7 -----------------------------------------
def build_bitmaps():
    perms = list(itertools.permutations(range(N)))
    bitmaps = []
    for p in perms:
        arr = [0] * (N * N)
        for i in range(N):
            for j in range(N):
                arr[i * N + j] = 1 << (p[i] * N + p[j])
        bitmaps.append(arr)
    return bitmaps


BITMAPS = None


def canon_and_aut(mask):
    global BITMAPS
    if BITMAPS is None:
        BITMAPS = build_bitmaps()
    best = None
    aut = 0
    for arr in BITMAPS:
        v = 0
        m = mask
        while m:
            lsb = m & -m
            idx = lsb.bit_length() - 1
            v |= arr[idx]
            m ^= lsb
        if v == mask:
            aut += 1
        if best is None or v < best:
            best = v
    return best, aut


# --- perfiles ---------------------------------------------------------------
def particiones(total, parts, maxv):
    """particiones no crecientes de total en parts partes en [0, maxv]."""
    if parts == 0:
        if total == 0:
            yield ()
        return
    for v in range(min(maxv, total), -1, -1):
        if v * parts < total:
            break
        for rest in particiones(total - v, parts - 1, v):
            yield (v,) + rest


def perfiles_candidatos():
    out = []
    for A in particiones(33, N, N):
        cubes = sum(a * (a - 1) * (a - 2) // 6 for a in A)
        if cubes <= 70:
            out.append({"A_sizes": A, "cubos": cubes,
                        "out_profile": tuple(sorted(N - a for a in A))})
    out.sort(key=lambda r: (r["cubos"], r["A_sizes"]))
    return out


def test_perfil(out_profile, limit=60):
    A = box_rows(TRIP)
    R = np.zeros((N, N * N))
    for i in range(N):
        for j in range(N):
            R[i, i * N + j] = 1
    M = np.vstack([A, R])
    lb = np.concatenate([np.ones(A.shape[0]), np.array(out_profile, float)])
    ub = np.concatenate([np.full(A.shape[0], np.inf), np.array(out_profile, float)])
    t = time.time()
    r = milp(np.zeros(N * N), integrality=np.ones(N * N), bounds=Bounds(0, 1),
             constraints=LinearConstraint(M, lb, ub),
             options={"time_limit": limit})
    mask = mask_from_x(r.x) if r.status == 0 else None
    if mask is not None:
        assert verifica_caja(mask, TRIP)
    return {"status": int(r.status), "factible": bool(r.status == 0),
            "segundos": round(time.time() - t, 1),
            "mask_factible": int(mask) if mask is not None else None,
            "mensaje": str(r.message)[:120]}


def test_diagonal(out_profile, k, limit=60):
    A = box_rows(TRIP)
    R = np.zeros((N, N * N))
    for i in range(N):
        for j in range(N):
            R[i, i * N + j] = 1
    Drow = np.zeros((1, N * N))
    for i in range(N):
        Drow[0, i * N + i] = 1
    M = np.vstack([A, R, Drow])
    lb = np.concatenate([np.ones(A.shape[0]), np.array(out_profile, float), [k]])
    ub = np.concatenate([np.full(A.shape[0], np.inf), np.array(out_profile, float), [k]])
    t = time.time()
    r = milp(np.zeros(N * N), integrality=np.ones(N * N), bounds=Bounds(0, 1),
             constraints=LinearConstraint(M, lb, ub),
             options={"time_limit": limit})
    return {"diag": int(k), "status": int(r.status), "factible": bool(r.status == 0),
            "segundos": round(time.time() - t, 1)}


def resolver_k73():
    A = box_rows(TRIP)
    t = time.time()
    r = milp(np.ones(N * N), integrality=np.ones(N * N), bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, 1, np.inf),
             options={"time_limit": 360, "mip_rel_gap": 0.0})
    val = int(round(r.fun)) if r.fun is not None else None
    estado = "optimo" if (r.success and r.status == 0) else f"status_{r.status}"
    mask = mask_from_x(r.x) if r.x is not None and r.success else None
    rec = {"tau_box": val, "estado": estado, "segundos": round(time.time() - t, 1)}
    if mask is not None:
        st = stats_mask(mask)
        st["rows_7bit"] = list(st["rows_7bit"])
        Z = [[int(1 - ((mask >> (i * N + j)) & 1)) for j in range(N)]
             for i in range(N)]
        cn, aut = canon_and_aut(mask)
        rec.update({
            "mask_bitmask": mask, "canon": cn, "aut": aut,
            "arcos": [[i, j] for i in range(N) for j in range(N)
                      if (mask >> (i * N + j)) & 1],
            **st,
            "verifica_caja": verifica_caja(mask, TRIP),
            "verifica_vecindad_salida": verifica_vecindad_salida(mask),
            "unos_B": bin(mask).count("1"),
            "unos_Z": N * N - bin(mask).count("1"),
            "z_7_7_3_3": N * N - bin(mask).count("1"),
            "matriz_Z": Z,
        })
    return rec


def resolver_clase(ci):
    d7 = json.load(open(CLASES_JSON))
    cl = [c for c in d7["clases"] if c["clase"] == ci][0]
    E4 = [tuple(sorted(e)) for e in cl["E_canonica"]]
    C = complement7(E4)
    th, t3 = tau_h(C), tau3(C)
    A = box_rows(C)
    t = time.time()
    r = milp(np.ones(N * N), integrality=np.ones(N * N), bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, 1, np.inf),
             options={"time_limit": 360, "mip_rel_gap": 0.0})
    val = int(round(r.fun)) if r.fun is not None else None
    estado = "optimo" if (r.success and r.status == 0) else f"status_{r.status}"
    mask = mask_from_x(r.x) if r.x is not None and r.success else None
    rec = {"clase": ci, "m_complemento": len(C), "tau": th, "tau_3": t3,
           "tau_box": val, "estado": estado,
           "D": (val - t3) if val is not None else None,
           "segundos": round(time.time() - t, 1),
           "C_triples": [list(e) for e in C]}
    if mask is not None:
        st = stats_mask(mask)
        rec.update({
            "mask_bitmask": mask,
            "arcos": [[i, j] for i in range(N) for j in range(N)
                      if (mask >> (i * N + j)) & 1],
            "out_profile": st["out_profile"], "in_profile": st["in_profile"],
            "diag": st["diag"], "rows_7bit": list(st["rows_7bit"]),
            "verifica_caja": verifica_caja(mask, C),
        })
    return rec


def do_exact():
    t0 = time.time()
    out = {"N": N}
    out["K73_optimo"] = resolver_k73()
    # perfiles
    profs = perfiles_candidatos()
    for p in profs:
        p["test"] = test_perfil(p["out_profile"])
    out["perfiles_out"] = {
        "cota_cubos": "sum |A_i| = 33 y sum C(|A_i|,3) <= 2*C(7,3) = 70",
        "candidatos": [{"A_sizes": list(p["A_sizes"]), "cubos": p["cubos"],
                        "out_profile": list(p["out_profile"]),
                        "test": {"status": p["test"]["status"],
                                 "factible": p["test"]["factible"],
                                 "segundos": p["test"]["segundos"]}}
                       for p in profs],
        "perfiles_factibles": [list(p["out_profile"]) for p in profs
                               if p["test"]["factible"]],
    }
    feas = [p for p in profs if p["test"]["factible"]]
    if feas:
        op = feas[0]["out_profile"]
        out["espectro_diagonal"] = {
            "perfil_forzado": list(op),
            "tests": [test_diagonal(op, k) for k in range(N + 1)],
            "nota": "factible=True significa que existe un optimo con exactamente k pares diagonales",
        }
    else:
        out["espectro_diagonal"] = {"perfil_forzado": None, "tests": []}
    # comparacion con clases 1 (tau_c=3) y 0 (tau_c=4)
    out["comparacion_niveles"] = {
        "clase_1": resolver_clase(1),
        "clase_0": resolver_clase(0),
    }
    out["tiempo_exact_s"] = round(time.time() - t0, 1)
    path = os.path.join(HERE, "_12b_exact.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("K73 tau_box:", out["K73_optimo"]["tau_box"], out["K73_optimo"]["estado"],
          "t", out["K73_optimo"]["segundos"])
    print("perfiles candidatos:", len(profs),
          "factibles:", out["perfiles_out"]["perfiles_factibles"])
    print("espectro diag:", [(r["diag"], r["factible"], r["status"])
                             for r in out["espectro_diagonal"]["tests"]])
    for k in ("clase_1", "clase_0"):
        c = out["comparacion_niveles"][k]
        print(k, "tau", c["tau"], "tau3", c["tau_3"],
              "tau_box", c["tau_box"], c["estado"], "t", c["segundos"])
    print("exact total", out["tiempo_exact_s"], "s ->", path)


def do_worker(k, nw, samples):
    rng = np.random.default_rng(20261221 + 1009 * k)
    A = box_rows(TRIP)
    ones = np.ones(N * N)
    Aeq = np.vstack([A, ones.reshape(1, -1)])
    lb = np.concatenate([np.ones(A.shape[0]), [16.0]])
    ub = np.concatenate([np.full(A.shape[0], np.inf), [16.0]])
    recs = []
    for s in range(samples):
        ok = False
        for attempt in range(3):
            c = rng.integers(1, 10 ** 6, size=N * N).astype(float)
            r = milp(c, integrality=ones, bounds=Bounds(0, 1),
                     constraints=LinearConstraint(Aeq, lb, ub),
                     options={"time_limit": 30})
            if r.success and r.status == 0:
                mask = mask_from_x(r.x)
                assert bin(mask).count("1") == 16
                if verifica_caja(mask, TRIP):
                    ok = True
                    break
        if not ok:
            recs.append({"ok": False})
            continue
        st = stats_mask(mask)
        cn, aut = canon_and_aut(mask)
        rows = rows_from_mask(mask)
        deg1 = [i for i in range(N) if bin(rows[i]).count("1") == 1]
        deg1_loop = None
        if len(deg1) == 1:
            i = deg1[0]
            deg1_loop = bool((mask >> (i * N + i)) & 1)
        recs.append({
            "ok": True, "mask": mask, "canon": cn, "aut": aut,
            "out_profile": list(st["out_profile"]),
            "in_profile": list(st["in_profile"]),
            "diag": st["diag"], "deg1_loop": deg1_loop,
        })
    path = os.path.join(HERE, f"_12b_worker_{k}.json")
    with open(path, "w") as f:
        json.dump({"worker": k, "nw": nw, "samples": samples,
                   "seed": 20261221 + 1009 * k, "registros": recs}, f)
    n_ok = sum(1 for r in recs if r.get("ok"))
    print("worker", k, "ok", n_ok, "/", samples, "->", path)


def do_merge():
    exact = json.load(open(os.path.join(HERE, "_12b_exact.json")))
    wfiles = sorted(glob.glob(os.path.join(HERE, "_12b_worker_*.json")))
    recs = []
    for wf in wfiles:
        recs.extend(json.load(open(wf))["registros"])
    valid = [r for r in recs if r.get("ok")]
    canons = [r["canon"] for r in valid]
    masks = [r["mask"] for r in valid]
    muestra = {
        "n_muestras": len(recs),
        "n_validas": len(valid),
        "n_orbitas_S7_distintas": len(set(canons)),
        "n_soluciones_distintas": len(set(masks)),
        "todas_en_orbitas_distintas": len(set(canons)) == len(valid),
        "out_profile_dist": {str(tuple(k)): v for k, v in sorted(
            Counter(tuple(r["out_profile"]) for r in valid).items())},
        "in_profile_dist": {str(tuple(k)): v for k, v in sorted(
            Counter(tuple(r["in_profile"]) for r in valid).items())},
        "diag_dist": {str(k): v for k, v in sorted(
            Counter(r["diag"] for r in valid).items())},
        "aut_dist": {str(k): v for k, v in sorted(
            Counter(r["aut"] for r in valid).items())},
        "deg1_en_loop": {str(k): v for k, v in sorted(
            Counter(r["deg1_loop"] for r in valid).items(), key=lambda kv: str(kv[0]))},
        "nota": ("muestreo NO exhaustivo: objetivos aleatorios sobre {sum x=16, "
                 "caja}; cada muestra factible es un optimo exacto de tau_box=16"),
        "registros": valid,
    }
    out = {
        "N": N,
        "metodo": ("MILP exacto (scipy.optimize.milp / HiGHS) + canonizacion S_7 "
                   "(5040 permutaciones) + muestreo por objetivos aleatorios"),
        "K73_optimo": exact["K73_optimo"],
        "identidad_zarankiewicz": {
            "enunciado": ("tau_box(K_7^3) = 49 - z(7,7;3,3): B corta todo e x f "
                          "sii Z=1-B no contiene un 3x3 todo-uno"),
            "tau_box": exact["K73_optimo"]["tau_box"],
            "z_7_7_3_3": exact["K73_optimo"].get("z_7_7_3_3"),
            "verificado": bool(exact["K73_optimo"].get("verifica_caja"))
                          and bool(exact["K73_optimo"].get("verifica_vecindad_salida")),
        },
        "perfiles_out": exact["perfiles_out"],
        "espectro_diagonal": exact["espectro_diagonal"],
        "muestra_optimos": muestra,
        "comparacion_niveles": exact["comparacion_niveles"],
        "lectura": (
            "K_7^3 tiene tau_box=16 = 49 - z(7,7;3,3) con z=33. El optimo es una "
            "matriz 7x7 de 16 unos que corta todo 3x3 sin ceros (complemento "
            "Zarankiewicz sin 3x3 todo-uno). Cota de cubos + MILP: de los 7 "
            "perfiles de grado de salida que permite sum C(|A_i|,3)<=70, solo "
            "(1,2,2,2,3,3,3) es factible. La diagonal no es invariante: los 0..7 "
            "pares diagonales son realizables. Las muestras de optimos caen todas "
            "en orbitas S_7 distintas (gran fragmentacion) y tienen |Aut|=1; el "
            "optimo determinista inicial tiene |Aut|=2. Niveles: tau_c=3 -> 9 "
            "(cuadrado T x T, |T|=3); tau_c=4 -> 11 (digrafo irregular, perfil "
            "(1,1,1,2,2,2,2)); tau_c=5 -> 16 (K_7^3, perfil (1,2,2,2,3,3,3)). El "
            "salto 9 -> 11 -> 16 no es lineal: 9 = tau^2; 11 < 16 = tau^2; y el "
            "techo de 16 es la forma Zarankiewicz bipartita."
        ),
    }
    path = os.path.join(HERE, "corte_12b_anatomia_K73.json")
    with open(path, "w") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    # limpiar parciales de esta fase
    for p in wfiles + [os.path.join(HERE, "_12b_exact.json")]:
        try:
            os.remove(p)
        except OSError:
            pass
    print("merge: validas", muestra["n_validas"], "orbitas",
          muestra["n_orbitas_S7_distintas"], "diag", muestra["diag_dist"],
          "aut", muestra["aut_dist"], "deg1_loop", muestra["deg1_en_loop"])
    print("escrito", path)


def main():
    args = sys.argv[1:]
    if args and args[0] == "--exact":
        do_exact()
    elif args and args[0] == "--worker":
        k = int(args[1])
        # --worker k --nw 3 --samples 16
        nw = int(args[3]) if len(args) >= 4 else 3
        samples = int(args[5]) if len(args) >= 6 else 16
        do_worker(k, nw, samples)
    elif args and args[0] == "--merge":
        do_merge()
    else:
        print(__doc__)


if __name__ == "__main__":
    main()

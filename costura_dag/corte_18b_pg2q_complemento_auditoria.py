"""Fase 18b: auditoria del complemento de PG(2,q) y de las cotas de Zarankiewicz.

Se revisa el argumento de Fase 17 sobre Z_q = 1 - H_q (complemento de la
incidencia de PG(2,q)):
  - v = q^2+q+1 puntos/rectas, cada recta q+1 puntos, cada punto en q+1
    rectas, dos rectas se cortan en exactamente 1 punto;
  - Z_q tiene n=v, d=q^2 y q^2*(q^2+q+1) unos.

(1) Cota de conteo para ausencia de K_{q+1,q+1} en Z_q.
Si existieran q+1 puntos fuera de la union de q+1 rectas L_1,...,L_{q+1},
con m_P = #{i : P en L_i}, se tiene:
    sum_P m_P = (q+1)^2,   sum_P C(m_P,2) = C(q+1,2),
y C(m,2) >= m-1 para m>=1, luego
    |union L_i| >= (q+1)^2 - C(q+1,2) = (q+1)(q+2)/2.
Puntos libres <= v - (q+1)(q+2)/2 = q(q-1)/2.
Para que quepan q+1 puntos libres hace falta:
    q(q-1)/2 >= q+1  <=>  q^2 - 3q - 2 >= 0  <=>  q >= 4.
  * CORRECCION: el texto de Fase 17 escribia q^2 - 5q - 2 >= 0 (umbral
    q>=6). El algebra correcta da q^2 - 3q - 2 >= 0, umbral q>=4.
  * ADVERTENCIA: PG(2,6) no existe (6 no es potencia de primo); la
    "pregunta limpia en q=6" no aplica. Los primeros q>=4 son 4,5,7,8,9.

Por tanto el conteo prueba ausencia de K_{q+1,q+1} SOLO para q=2,3.
Para q=2: |union|>=6 de 7, quedan <=1 libre (<3); para q=3: >=10 de 13,
quedan <=3 libres (<4).  En ambos se verifica ademas por enumeracion
exhaustiva de todos los (q+1)-conjuntos de puntos.

(2) Para todo q>=4 (potencia de primo), Z_q SI contiene K_{q+1,q+1}:
la conica C = {(1,t,t^2): t en F_q} U {(0,0,1)} es un (q+1)-arco (sin 3
colineales) y tiene:
  secantes = C(q+1,2), tangentes = q+1, exteriores = q(q-1)/2 >= q+1.
Cualesquiera q+1 rectas exteriores junto con los q+1 puntos de C dan un
K_{q+1,q+1} en Z_q.  Se construye explicitamente para q=4,5,7.
Consecuencia: las cotas "z(21,21;5,5) >= 336" y "z(31,31;6,6) >= 775"
deducidas de Z_4 y Z_5 son INVALIDAS (Z_4 y Z_5 no son K_{q+1,q+1}-libres).
Solo quedan validas las cotas de q=2,3:
  z(7,7;3,3) >= 28  (Z_2; no optima: z(7,7;3,3)=33),
  z(13,13;4,4) >= 117 (Z_3).

Interprete pineado: /usr/bin/python3 -B (Python 3.9.6, numpy 2.0.2).

Uso:
  /usr/bin/python3 -B corte_18b_pg2q_complemento_auditoria.py
"""
import os, json, itertools
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "corte_18b_pg2q_complemento_auditoria.json")

# ------------------------------------------------------------ cuerpos finitos
class FPrime:
    def __init__(self, q): self.q = q; self.els = list(range(q))
    def add(self, a, b): return (a + b) % self.q
    def sub(self, a, b): return (a - b) % self.q
    def mul(self, a, b): return (a * b) % self.q
    def neg(self, a): return (-a) % self.q
    def inv(self, a):
        assert a != 0
        return pow(a, self.q - 2, self.q)
    def zero(self): return 0
    def one(self): return 1

class F4:
    els = [0, 1, 2, 3]
    def add(self, a, b): return a ^ b
    def sub(self, a, b): return a ^ b
    def mul(self, a, b):
        a0, a1 = a & 1, (a >> 1) & 1
        b0, b1 = b & 1, (b >> 1) & 1
        c0 = (a0 * b0 + a1 * b1) % 2          # x^2 = x + 1
        c1 = (a0 * b1 + a1 * b0 + a1 * b1) % 2
        return c0 + 2 * c1
    def neg(self, a): return a
    def inv(self, a):
        assert a != 0
        return self.mul(a, a)  # a^3 = 1 => a^{-1} = a^2
    def zero(self): return 0
    def one(self): return 1

def cuerpo(q):
    if q == 4: return F4()
    return FPrime(q)

def pg2(q):
    F = cuerpo(q)
    els = F.els
    # puntos normalizados: primer coordenada no nula = 1
    reps = []
    seen = set()
    for x in els:
        for y in els:
            for z in els:
                if x == F.zero() and y == F.zero() and z == F.zero():
                    continue
                t = (x, y, z)
                fst = next(u for u in t if u != F.zero())
                inv = F.inv(fst)
                r = tuple(F.mul(u, inv) for u in t)
                if r not in seen:
                    seen.add(r)
                    reps.append(r)
    reps.sort()
    pts = reps
    lns = reps  # autodual en coordenadas homogeneas
    def inc(p, L):
        s = F.zero()
        for j in range(3):
            s = F.add(s, F.mul(L[j], p[j]))
        return s == F.zero()
    H = [[1 if inc(p, L) else 0 for L in lns] for p in pts]
    return F, pts, lns, H

def verifica_pg(q):
    F, pts, lns, H = pg2(q)
    v = q * q + q + 1
    assert len(pts) == v and len(lns) == v
    assert all(sum(row) == q + 1 for row in H)          # recta: q+1 puntos
    assert all(sum(H[i][j] for i in range(v)) == q + 1 for j in range(v))
    # dos rectas se cortan en exactamente 1 punto
    for a in range(v):
        for b in range(a + 1, v):
            assert sum(H[i][a] * H[i][b] for i in range(v)) == 1
    Z = [[1 - H[i][j] for j in range(v)] for i in range(v)]
    assert sum(sum(r) for r in Z) == q * q * v
    return F, pts, lns, H, Z

def conica(F, pts):
    # C = {(1,t,t^2): t en F_q} U {(0,0,1)}, normalizada ya en pts
    s = set()
    for t in F.els:
        t2 = F.mul(t, t)
        # normalizar (1,t,t^2) (ya tiene 1 en la primera)
        s.add((F.one(), t, t2))
    s.add((F.zero(), F.zero(), F.one()))
    # todas deben existir en pts
    pset = {tuple(p) for p in pts}
    assert all(tuple(p) in pset for p in s), (q if hasattr(q, 'q') else '', s)
    return sorted(s)

out_casos = {}
for q in (2, 3, 4, 5, 7):
    F, pts, lns, H, Z = verifica_pg(q)
    v = q * q + q + 1
    s = q + 1
    # (A) enumeracion exhaustiva de conjuntos S de q+1 puntos: max rectas
    #     disjuntas de S (= ceros comunes en Z).
    max_disj = -1
    if q <= 3:
        for S in itertools.combinations(range(v), s):
            disj = 0
            for j in range(v):
                if all(Z[i][j] == 1 for i in S):
                    disj += 1
            if disj > max_disj:
                max_disj = disj
        assert max_disj < s, (q, max_disj)
    # (B) conica explicita y rectas exteriores (si q>=4)
    conic_info = None
    if q >= 4:
        Ccoord = conica(F, pts)
        Cidx = [pts.index(p) for p in Ccoord]
        assert len(Cidx) == s
        # sin 3 colineales: toda recta incide con <=2 puntos de C
        inc_spread = Counter()
        for j in range(v):
            c = sum(H[i][j] for i in Cidx)
            inc_spread[c] += 1
        assert set(inc_spread) <= {0, 1, 2}
        # numero de rectas exteriores (0 puntos de C)
        externas = [j for j in range(v) if sum(H[i][j] for i in Cidx) == 0]
        assert len(externas) == q * (q - 1) // 2
        assert len(externas) >= s
        # K_{s,s} en Z_q: puntos C x cualesquiera s rectas exteriores
        Lsel = externas[:s]
        for i in Cidx:
            for j in Lsel:
                assert Z[i][j] == 1
        conic_info = {
            "C_idx": Cidx,
            "distribucion_rectas_por_incidencia_con_C": dict(inc_spread),
            "n_exteriores": len(externas),
            "K_s_s_elegido": {"puntos": Cidx, "rectas": Lsel},
            "conica_da_K": True,
        }
    out_casos[q] = {
        "v": v, "s": s, "unos_Z": q * q * v,
        "cota_conteo_puntos_libres_max": q * (q - 1) // 2,
        "necesita_libres": s,
        "conteo_prohibe_K": (q * (q - 1) // 2) < s,
        "max_rectas_disjuntas_exhaustivo": (max_disj if q <= 3 else None),
        "conica": conic_info,
    }

# ------------------------------------------------------------ algebra y limites
# raices de q^2-3q-2 y de q^2-5q-2
raices_correcta = ((3 + 17 ** 0.5) / 2, (3 - 17 ** 0.5) / 2)
raices_erronea = ((5 + 33 ** 0.5) / 2, (5 - 33 ** 0.5) / 2)
# enteros q>=2 con q^2-3q-2>=0 = {4,5,6,...}
ok_desde_4 = [q for q in range(2, 10) if q * q - 3 * q - 2 >= 0]
assert ok_desde_4[0] == 4
potencias_primo_2_9 = [q for q in range(2, 10)
                       if any(q == p ** e for p in (2, 3, 5, 7) for e in range(1, 5))]
assert 6 not in potencias_primo_2_9

out = {
    "casos": out_casos,
    "algebra": {
        "desigualdad_correcta": "q(q-1)/2 >= q+1 <=> q^2-3q-2 >= 0, raiz positiva (3+sqrt17)/2 = %.6f, umbral entero q>=4" % raices_correcta[0],
        "desigualdad_fase17_erronea": "q^2-5q-2 >= 0, raiz positiva (5+sqrt33)/2 = %.6f, umbral q>=6 -> algebra incorrecta" % raices_erronea[0],
        "PG2_6_no_existe": "6 no es potencia de primo; PG(2,q) solo para q potencia de primo",
        "primeros_q_validos_ge4": [4, 5, 7, 8, 9],
        "potencias_primo_2_9": potencias_primo_2_9,
    },
    "cotas_zarankiewicz": {
        "validas_por_Z_q": {
            "q=2": {"n": 7, "s": 3, "cota": 28, "nota": "z(7,7;3,3)=33 es mayor"},
            "q=3": {"n": 13, "s": 4, "cota": 117, "nota": "valida: Z_3 no tiene K_4,4"},
        },
        "invalidas": {
            "q=4": {"cota_afirmada": 336, "motivo": "Z_4 contiene K_5,5 (conica 5-arco + 6 exteriores)"},
            "q=5": {"cota_afirmada": 775, "motivo": "Z_5 contiene K_6,6 (conica 6-arco + 10 exteriores)"},
        },
        "familia_PG_se_detiene_en_q=3": True,
    },
    "conclusiones": [
        "El conteo prohibe K_{q+1,q+1} en Z_q solo para q=2,3 (umbral correcto q>=4).",
        "Para q=4,5,7 la conica da un K_{q+1,q+1} explicito en Z_q: Z_q no es libre.",
        "Las cotas z(21,21;5,5)>=336 y z(31,31;6,6)>=775 no se siguen de Z_4/Z_5.",
        "PG(2,6) no existe: el umbral q>=4 es el relevante, no una pregunta en q=6.",
    ],
}
json.dump(out, open(OUT, "w"), indent=2, ensure_ascii=False)
print("OK ->", OUT)
for q in (2, 3, 4, 5, 7):
    c = out_casos[q]
    print("q=%d: v=%d s=%d unosZ=%d libres_max=%d necesita=%d conteo_prohibe=%s max_disj=%s ext=%s" % (
        q, c["v"], c["s"], c["unos_Z"], c["cota_conteo_puntos_libres_max"],
        c["necesita_libres"], c["conteo_prohibe_K"],
        c["max_rectas_disjuntas_exhaustivo"],
        (c["conica"]["n_exteriores"] if c["conica"] else None)))
print("umbral correcto q^2-3q-2>=0 desde:", ok_desde_4[0],
      "| erroneo q^2-5q-2>=0 desde:", next(q for q in range(2, 10) if q*q - 5*q - 2 >= 0))

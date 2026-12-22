#!/usr/bin/env python3
"""Corte 29b: biclique maximo en Z_q = 1 - incidencia(PG(2,q))."""
import itertools, json, os, math, time
from datetime import datetime
HERE=os.path.dirname(os.path.abspath(__file__))
t0=time.time()

class FPrime:
    def __init__(self,q): self.q=q
    def add(self,a,b): return (a+b)%self.q
    def mul(self,a,b): return (a*b)%self.q
    def inv(self,a): return pow(a,self.q-2,self.q)
class F4:
    add=staticmethod(lambda a,b:a^b)
    @staticmethod
    def mul(a,b):
        a0=a&1;a1=(a>>1)&1;b0=b&1;b1=(b>>1)&1
        c0=(a0*b0)^(a1*b1); c1=(a0*b1)^(a1*b0)^(a1*b1)
        return c0|(c1<<1)
    @staticmethod
    def inv(a): return F4.mul(a,a)

def build_pg(F,els):
    def norm(t):
        fst=next(u for u in t if u!=0); iv=F.inv(fst)
        return tuple(F.mul(u,iv) for u in t)
    pts=sorted({norm((x,y,z)) for x in els for y in els for z in els if (x,y,z)!=(0,0,0)})
    lns=pts[:]  # dual coordinates
    def dot(p,l):
        s=0
        for a,b in zip(p,l): s=F.add(s,F.mul(a,b))
        return s
    H=[[1 if dot(p,l)==0 else 0 for l in lns] for p in pts]
    v=len(pts)
    assert v==len(lns)
    for L in range(v): assert sum(H[p][L] for p in range(v))==len(els)+1
    return pts,lns,H

def max_disjoint_lines_for_subset(H,S,v):
    return sum(1 for L in range(v) if all(H[p][L]==0 for p in S))

out={'corte':'29b','fecha':datetime.now().isoformat(timespec='seconds'),'casos':{}}

for q in [2,3,4,5]:
    if q==4: F=F4; els=[0,1,2,3]
    else: F=FPrime(q); els=list(range(q))
    pts,lns,H=build_pg(F,els); v=len(pts); s0=q+1
    caso={'q':q,'v':v,'s_q+1':s0}
    # conica: (1,t,t^2) + (0,0,1)
    con=[(1,t,F.mul(t,t)) for t in els]+[(0,0,1)]
    con=sorted(set(con))
    con_idx=sorted(pts.index(c) for c in con)
    ext=[L for L in range(v) if all(H[p][L]==0 for p in con_idx)]
    caso['conica']={'tamano':len(con_idx),'rectas_exteriores':len(ext),
                    'C_q_2':math.comb(q,2),'K_s_s_si_ext_ge_s':len(ext)>=len(con_idx),
                    'lineas_exteriores':ext if q<=5 else ext[:10]}
    assert len(con_idx)==q+1 and len(ext)==math.comb(q,2)
    # cota Cauchy: raiz (q+1)*sqrt(q)-q
    raiz=(q+1)*math.sqrt(q)-q
    caso['cauchy']={'raiz_exacta':raiz,'cota_entera':math.floor(raiz),
                    'ecuacion':'s^2+2qs-q(q^2+q+1)<=0'}
    # q=2,3,4: busqueda de max s con K_{s,s}
    if q<=4:
        best=0; best_set=None
        # brute force subsets up to floor(raiz) (for q=4 <=6)
        smax=math.floor(raiz)+1
        for s in range(1,min(v,smax)+1):
            found=None
            # for q=4 size6 C(21,6)=54264; size7 excluded by bound anyway
            for S in itertools.combinations(range(v),s):
                if max_disjoint_lines_for_subset(H,S,v)>=s:
                    found=S; break
            if found is not None:
                best=s; best_set=found
        caso['max_biclique_exhaustivo']={'s_max':best,'conjunto':best_set,
                                         'lineas_disjuntas':max_disjoint_lines_for_subset(H,best_set,v)}
    # q=4 hiperoval
    if q==4:
        tang=[]; 
        for L in range(v):
            hits=[p for p in con_idx if H[p][L]]
            if len(hits)==1: tang.append(L)
        common=[p for p in range(v) if all(H[p][L]==1 for L in tang)]
        assert len(common)==1
        hyp=sorted(con_idx+[common[0]])
        ext6=[L for L in range(v) if all(H[p][L]==0 for p in hyp)]
        counts={}
        for L in range(v):
            k=sum(H[p][L] for p in hyp); counts[k]=counts.get(k,0)+1
        assert all(H[p][L]==0 for p in hyp for L in ext6)
        caso['hiperoval']={'tamano':len(hyp),'nucleo':common[0],'puntos':hyp,
                           'intersecciones_rectas':counts,'rectas_exteriores':ext6,
                           'K6_6_en_Z4':len(ext6)==6 and len(hyp)==6}
    out['casos'][f'q={q}']=caso

out['resumen']={
 'max_biclique_Zq_conocidos':{'q=2':2,'q=3':3,'q=4':6},
 'conica_K_q+1_q+1':out['casos']['q=2']['conica']['K_s_s_si_ext_ge_s']==False,
 'nota_conica':'para q>=4 la conica da K_{q+1,q+1}; para q=2,3 no alcanza (exteriores 1,3 < 3,4)',
 'hiperoval_q4':'max biclique Z_4 = 6 exacto: hiperoval 6-arco con 6 rectas exteriores + cota Cauchy s<=6',
 'q5_abierto':'Cauchy permite s<=8; conica da K_{6,6}; no decidido si existen K_{7,7} o K_{8,8} en Z_5'
}
out['conclusiones']=[
 'La frase de que 6 rectas exteriores no pueden cubrir mas de 5 puntos en q=4 es incorrecta; la conica de 5 puntos tiene 6 exteriores y da K_{5,5}.',
 'En q=4 el hiperoval (conica + nucleo) tiene 6 puntos y 6 rectas exteriores: K_{6,6} real en Z_4.',
 'La cota de Cauchy sobre r_L=|L cap S| fija s <= floor((q+1)sqrt(q)-q); para q=4 da 6, exacto.',
 'Valores exactos por fuerza bruta: max biclique Z_2=2, Z_3=3, Z_4=6.',
 'Para q=5 la cota permite hasta 8 y la conica asegura 6; queda como frontera abierta.'
]
out['tiempo_s']=round(time.time()-t0,2)
with open(os.path.join(HERE,'corte_29b_pg2q_biclique_max.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
for k,c in out['casos'].items():
    print(k,'v',c['v'],'conic',c['conica']['tamano'],'ext',c['conica']['rectas_exteriores'],
          'cauchy<=',c['cauchy']['cota_entera'],'max',c.get('max_biclique_exhaustivo',{}).get('s_max'),
          'hyperoval',c.get('hiperoval',{}).get('K6_6_en_Z4'))
print('resumen',out['resumen'])
print('tiempo',out['tiempo_s'])

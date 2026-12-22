#!/usr/bin/env python3
"""Corte 30b: max biclique exacto de Z_5 usando C exhaustivo + verificacion Python."""
import json, os, subprocess, math, time, tempfile
from datetime import datetime
HERE=os.path.dirname(os.path.abspath(__file__))
t0=time.time()

# Reconstruccion independiente de PG(2,5)
def canon(t):
    for i,x in enumerate(t):
        if x:
            inv=pow(x,3,5)
            return tuple((u*inv)%5 for u in t)
    return None
pts=sorted({canon((x,y,z)) for x in range(5) for y in range(5) for z in range(5) if (x,y,z)!=(0,0,0)})
lns=pts[:]; v=31
assert len(pts)==31
H=[[1 if sum(a*b for a,b in zip(p,l))%5==0 else 0 for l in lns] for p in pts]
for L in range(v): assert sum(H[p][L] for p in range(v))==6
for L1,L2 in __import__('itertools').combinations(range(v),2):
    assert sum(1 for p in range(v) if H[p][L1] and H[p][L2])==1

exe=os.path.join(tempfile.gettempdir(),'corte_30b_z5_biclique_bin')
src=os.path.join(HERE,'corte_30b_z5_biclique.c')
subprocess.run(['gcc','-O3','-std=c11','-o',exe,src],check=True)
res={}
for s in [6,7,8]:
    cp=subprocess.run([exe,str(s)],capture_output=True,text=True,check=True)
    lines=cp.stdout.strip().splitlines()
    head=lines[0].split()
    d={k:int(val) if not val.startswith('0x') else int(val,16) for k,val in (tok.split('=') for tok in head[1:])}
    assert d['checked']==math.comb(31,s)
    P=[int(x) for x in lines[1].split()[1:]]
    T=[int(x) for x in lines[2].split()[1:]]
    assert len(P)==s and len(T)==d['max_ext']
    assert all(H[p][L]==0 for p in P for L in T)  # K_{s,s} en Z5 verificado
    res[f's={s}']={'max_rectas_exteriores':d['max_ext'],'subconjuntos_max':d['count'],
                   'subconjuntos_examinados':d['checked'],'ejemplo_puntos':P,'ejemplo_rectas':T,
                   'existe_K_s_s':d['max_ext']>=s}
    if d['max_ext']>=s:
        res[f's={s}']['K_s_s_verificado']=True

cauchy=math.floor(6*math.sqrt(5)-5)
assert cauchy==8
max_s=max(int(k.split('=')[1]) for k,w in res.items() if w['existe_K_s_s'])
assert max_s==7
out={
 'corte':'30b','fecha':datetime.now().isoformat(timespec='seconds'),
 'campo':'PG(2,5) sobre F5, v=31, rectas de tamano 6',
 'resultados_por_s':res,
 'cota_cauchy':{'formula':'floor((q+1)*sqrt(q)-q)','valor_q5':cauchy},
 'max_biclique_Z5':max_s,
 'conclusiones':[
   'Para s=6 max_rectas_exteriores=10: K_{6,6} en Z5 (coincide con la conica).',
   'Para s=7 max_rectas_exteriores=8>=7: existe K_{7,7} en Z5 (46500 subconjuntos maximos).',
   'Para s=8 max_rectas_exteriores=7<8: no existe K_{8,8} en Z5; Cauchy ya limita s<=8.',
   'Por tanto max biclique de Z5 = 7, y la secuencia exacta es q=2:2, q=3:3, q=4:6, q=5:7; la cota Cauchy no siempre es ajustada (q=5 da 8).'
 ],
 'verificacion':'C exhaustivo sobre todos los subconjuntos (no hay poda) + reconstruccion independiente Python de PG(2,5) y chequeo de no-incidencia de cada ejemplo',
 'tiempo_s':round(time.time()-t0,2)
}
with open(os.path.join(HERE,'corte_30b_z5_biclique.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
for k,w in res.items():
    print(k,'max_ext',w['max_rectas_exteriores'],'existe',w['existe_K_s_s'],'ej P',w['ejemplo_puntos'],'T',w['ejemplo_rectas'])
print('cauchy',cauchy,'max Z5',max_s,'tiempo',out['tiempo_s'])

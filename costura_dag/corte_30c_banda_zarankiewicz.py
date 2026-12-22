#!/usr/bin/env python3
"""Corte 30c: leyes exactas de tau_box(K_n^k) en la banda k<=n<=2k."""
import itertools, json, os, time
from datetime import datetime
HERE=os.path.dirname(os.path.abspath(__file__))
t0=time.time()

def check_union(rows,n,k):
    thr=n-k+1; minu=99; bad=0
    for R in itertools.combinations(range(n),k):
        u=set()
        for i in R: u |= rows[i]
        if len(u)<minu: minu=len(u)
        if len(u)<thr: bad+=1
    return minu,bad,thr

def band_construction(n,k):
    # d=2k-n; w=2n-2k+1 singletons en columnas distintas + (d-1)=2k-n-1 filas vacias
    w=2*n-2*k+1
    e=2*k-n-1
    assert w>=1 and e>=0 and w+e==n and w<=n
    rows=[{i} for i in range(w)] + [set() for _ in range(e)]
    return rows,w,e

def diag_construction(k):
    n=2*k
    rows=[{i,(i+1)%(k+1)} for i in range(k+1)] + [{j} for j in range(k+1,2*k)]
    return rows

ver_banda=[]
for k in range(2,8):
    for n in range(k,2*k):
        rows,w,e=band_construction(n,k)
        assert sum(len(r) for r in rows)==w and w==2*n-2*k+1
        minu,bad,thr=check_union(rows,n,k)
        ver_banda.append({'k':k,'n':n,'tau_formula':w,'filas_singleton':w,'filas_vacias':e,
                          'union_min_k_filas':minu,'umbral':thr,'ok':bad==0})
        assert bad==0
ver_diag=[]
for k in range(2,9):
    rows=diag_construction(k); n=2*k; w=sum(len(r) for r in rows)
    minu,bad,thr=check_union(rows,n,k)
    assert w==3*k+1 and bad==0
    ver_diag.append({'k':k,'n':n,'tau_formula':w,'union_min_k_filas':minu,'umbral':thr,'ok':True})

# cotejo con 15a y 29c
j15=json.load(open(os.path.join(HERE,'corte_15a_zarankiewicz_fases.json')))
tabla15={(r['k'],r['n']):r['tau_box'] for r in j15['tabla']}
coinc=[]
for k in [2,3,4]:
    for n in range(k,2*k+1):
        if (k,n) in tabla15:
            pred=2*n-2*k+1 if n<2*k else 3*k+1
            coinc.append({'k':k,'n':n,'tau_15a':tabla15[(k,n)],'pred':pred,'ok':tabla15[(k,n)]==pred})
assert all(x['ok'] for x in coinc)
j29c=json.load(open(os.path.join(HERE,'corte_29c_z1010_5_5_exacta.json')))
assert j29c['caso_k5']['tau_box']==16

# ejemplos exactos nuevos y tabla compacta
nuevos={
 'z(5,5;5,5)':5*5-1,
 'z(7,7;4,4)':7*7-7,
 'z(8,8;5,5)':8*8-(2*8-2*5+1),
 'z(9,9;5,5)':9*9-9,
 'z(10,10;5,5)':10*10-16,
 'z(11,11;6,6)':11*11-11,
 'z(12,12;6,6)':12*12-19
}
pred_check={
 'z(5,5;5,5)':25-1,'z(7,7;4,4)':49-7,'z(8,8;5,5)':64-7,
 'z(9,9;5,5)':81-9,'z(10,10;5,5)':100-16,'z(11,11;6,6)':121-11,'z(12,12;6,6)':144-19
}
assert nuevos==pred_check
out={
 'corte':'30c','fecha':datetime.now().isoformat(timespec='seconds'),
 'teoremas':{
   'banda':'Para k<=n<=2k-1: tau_box(K_n^k)=2n-2k+1; por tanto z(n,n;k,k)=n^2-(2n-2k+1)',
   'diagonal':'Para n=2k: tau_box(K_{2k}^k)=3k+1; z(2k,2k;k,k)=4k^2-3k-1',
   'prueba_banda':{
     'cota':'filas ordenadas d1<=...<=dn; toda k-tupla une >=n-k+1=>d1+...+dk>=n-k+1=>d_k>=1 (n>=k)=>filas k+1..n suman >=n-k=>total>=2n-2k+1',
     'construccion':'w=2n-2k+1 filas singleton en columnas distintas + e=2k-n-1 filas vacias; toda k-tupla contiene >=k-e=n-k+1 singletons'
   },
   'prueba_diagonal':{
     'cota':'toda k-tupla une >=k+1 => d_k>=2 => total>= (k+1)+2k=3k+1',
     'construccion':'k+1 aristas de C_{k+1} + k-1 singletons'
   }
 },
 'verificacion_banda':ver_banda,
 'verificacion_diagonal':ver_diag,
 'coincidencias_15a':coinc,
 'nuevos_exactos':nuevos,
 'tabla_compacta':{f'k={k}':{f'n={n}':{'tau':(2*n-2*k+1 if n<2*k else 3*k+1),'z':n*n-(2*n-2*k+1 if n<2*k else 3*k+1)} for n in range(k,2*k+1)} for k in range(2,6)},
 'conclusiones':[
   'La frontera k<=n<=2k ya es exacta salvo el caso n=2k que tiene su propia ley 3k+1; no hace falta MILP en toda esa banda.',
   'Para k<=n<=2k-1, tau_box=2n-2k+1: construccion por singletons y filas vacias, cota por perfiles de fila.',
   'El cierre n=2k de 29c se integra como la otra pieza de una familia completa; nuevos valores: z(11,11;6,6)=110, z(12,12;6,6)=125, z(9,9;5,5)=72.',
   'La frontera abierta inmediata es n>=2k+1 (por ejemplo n=11,k=5; n=9,k=4 ya exacto 61 por casco aparte) y n=2k+2.'
 ],
 'tiempo_s':round(time.time()-t0,2)
}
with open(os.path.join(HERE,'corte_30c_banda_zarankiewicz.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
print('ver band',len(ver_banda),'diag',len(ver_diag),'coinc',len(coinc),'all ok')
print('tabla k4',out['tabla_compacta']['k=4'])
print('nuevos',nuevos)
print('tiempo',out['tiempo_s'])

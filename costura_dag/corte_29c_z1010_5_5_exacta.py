#!/usr/bin/env python3
"""Corte 29c: cierre exacto de z(10,10;5,5) y ley tau_box(K_{2k}^k)=3k+1."""
import itertools, json, os, time
from datetime import datetime
HERE=os.path.dirname(os.path.abspath(__file__))
t0=time.time()

def check_union_condition(rows, n, k):
    minu=99; bad=[]
    for R in itertools.combinations(range(len(rows)),k):
        u=set()
        for i in R: u |= rows[i]
        minu=min(minu,len(u))
        if len(u) < n-k+1: bad.append((R, len(u)))
    return minu, bad

def cycle_singletons_construction(k):
    n=2*k
    rows=[{i,(i+1)%(k+1)} for i in range(k+1)] + [{j} for j in range(k+1,2*k)]
    return rows

# verificacion de la ley general k=2..8
familia=[]
for k in range(2,9):
    n=2*k; rows=cycle_singletons_construction(k)
    w=sum(len(r) for r in rows)
    minu,bad=check_union_condition(rows,n,k)
    familia.append({'k':k,'n':2*k,'w_construccion':w,'3k+1':3*k+1,
                    'condicion_union_min':minu,'ok':not bad and w==3*k+1})
    assert not bad and w==3*k+1

# k=5, z(10,10;5,5): B witness w=16
rows5=cycle_singletons_construction(5)
n=10;k=5
minu,bad=check_union_condition(rows5,n,k)
B=[[1 if j in rows5[i] else 0 for j in range(n)] for i in range(n)]
Z=[[1-B[i][j] for j in range(n)] for i in range(n)]
# cajas 5x5 de Z: minimo de unos
minbox=99
for R in itertools.combinations(range(n),k):
    for C in itertools.combinations(range(n),k):
        s=sum(Z[i][j] for i in R for j in C)
        if s<minbox: minbox=s
assert minbox>=1 and not bad
# perfiles de fila y columna
rprof=sorted([len(r) for r in rows5], reverse=True)
cprof=sorted([sum(B[i][j] for i in range(n)) for j in range(n)], reverse=True)
# imposibilidad de w<=15 por perfil (necesidad: suma 5 menores >=6)
profs15=[]
for d in itertools.combinations_with_replacement(range(n+1),n):
    if sum(d)<=15 and sum(d[:k])>=n-k+1:
        profs15.append(d)
assert len(profs15)==0
# verificacion tabla 15a para k=2,3,4 n=2k
j15=json.load(open(os.path.join(HERE,'corte_15a_zarankiewicz_fases.json')))
res15={(row['k'],row['n']):row['tau_box'] for row in j15['tabla']}
compara=[]
for k in [2,3,4]:
    compara.append({'k':k,'n':2*k,'tau_15a':res15.get((k,2*k)),'formula':3*k+1,
                    'coincide':res15.get((k,2*k))==3*k+1})
assert all(c['coincide'] for c in compara)

out={
 'corte':'29c','fecha':datetime.now().isoformat(timespec='seconds'),
 'teorema_familia':{
   'enunciado':'Para todo k>=2, tau_box(K_{2k}^k)=3k+1 y z(2k,2k;k,k)=4k^2-3k-1',
   'cota_inferior':'filas ordenadas d1<=...<=d_{2k}: union de k filas >= k+1 => d1+...+dk>=k+1 => d_k>=2 => filas k+1..2k suman >=2k => total>=3k+1',
   'construccion':'k+1 filas = aristas del ciclo C_{k+1} sobre k+1 columnas + k-1 filas singleton sobre las k-1 columnas restantes; total filas 2k, peso 2(k+1)+(k-1)=3k+1',
   'verificacion_union':'toda k-tupla con r singletons y k-r aristas de C_{k+1} (r<=k-1) cubre >= (k-r+1)+r = k+1 columnas',
   'verificada_k':familia
 },
 'caso_k5':{
   'n':10,'k':5,'w_minimo':16,'tau_box':16,'z':100-16,
   'perfil_filas':rprof,'perfil_columnas':cprof,
   'filas_sets':[sorted(r) for r in rows5],
   'filas_masks':[sum(1<<j for j in r) for r in rows5],
   'union_min_5_filas':minu,
   'min_unos_Z_caja_5x5':minbox,
   'imposibilidad_w<=15_por_perfiles':len(profs15),
   'cota_superior_B':'existe B con 16 unos que evita 5x5 todo-cero => z>=84',
   'cota_inferior_Z':'todo B admite perfil con suma 5 menores>=6; w<=15 imposible por conteo => z<=84'
 },
 'coincidencias_previas':compara,
 'proyeccion':{
   'valores_familia_k2_a_k6':{f'k={k}':{'n':2*k,'tau_box':3*k+1,'z':4*k*k-3*k-1} for k in range(2,7)},
   'siguiente_frontera':'n=2k+1 (p.ej. (9,4) ya exacto 61/20; (11,6) abierto) y n no diagonal'
 },
 'conclusiones':[
   'z(10,10;5,5)=84 y tau_box(K_10^5)=16 exactos, sin MILP pesado.',
   'La ley tau_box(K_{2k}^k)=3k+1 extiende y unifica (4,2)=7, (6,3)=10, (8,4)=13 y (10,5)=16.',
   'La sugerencia de usar B disperso para solo acotar se queda corta: el conteo de perfiles cierra el valor exacto de inmediato en n=2k.'
 ],
 'tiempo_s':round(time.time()-t0,2)
}
with open(os.path.join(HERE,'corte_29c_z1010_5_5_exacta.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
print('familia:',[(f['k'],f['w_construccion'],f['ok']) for f in familia])
print('k5:',out['caso_k5'])
print('coincidencias:',compara)
print('tiempo',out['tiempo_s'])

#!/usr/bin/env python3
"""Corte 32c: max biclique de Z_7 = 13 (K13,13 existe; K14,14 infactible)."""
import itertools, json, math, os, time
from datetime import datetime
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
HERE=os.path.dirname(os.path.abspath(__file__))
t0=time.time(); q=7
def canon(t):
    for i,x in enumerate(t):
        if x:
            inv=pow(x,q-2,q)
            return tuple((u*inv)%q for u in t)
    return None
pts=sorted({canon((x,y,z)) for x in range(q) for y in range(q) for z in range(q) if (x,y,z)!=(0,0,0)})
lns=pts[:]; v=len(pts)
assert v==q*q+q+1==57
edges=[(pi,li) for pi,p in enumerate(pts) for li,l in enumerate(lns) if sum(a*b for a,b in zip(p,l))%q==0]
inc=set(edges)
assert len(edges)==v*(q+1)==456
# control de lineas: cada recta 8 puntos, cada par de puntos una recta
H=np.zeros((v,v),int)
for p,l in edges: H[p,l]=1
assert set(H.sum(axis=1))=={q+1} and set(H.sum(axis=0))=={q+1}
for a,b in itertools.combinations(range(v),2):
    assert int((H[a]*H[b]).sum())==1
# simetria PGL(3,7): fijar par anti-flag (p0,l0)
p0=0; l0=next(li for li in range(v) if (p0,li) not in inc)
nv=2*v
A=lil_matrix((len(edges)+2,nv))
for r,(pi,li) in enumerate(edges):
    A[r,pi]=1; A[r,v+li]=1
r=len(edges)
for j in range(v): A[r,j]=1
for j in range(v): A[r+1,v+j]=1
A=csr_matrix(A)
def solve(S,tl):
    lb=np.concatenate([np.full(len(edges),-np.inf),[float(S),float(S)]])
    ub=np.concatenate([np.ones(len(edges)),[float(S),float(S)]])
    bl=np.zeros(nv); bu=np.ones(nv)
    bl[p0]=1; bu[p0]=1; bl[v+l0]=1; bu[v+l0]=1
    tt=time.time()
    res=milp(c=np.zeros(nv),integrality=np.ones(nv),bounds=Bounds(bl,bu),
             constraints=LinearConstraint(A,lb=lb,ub=ub),
             options={'time_limit':tl,'mip_rel_gap':0.0})
    return res,round(time.time()-tt,1)
res13,t13=solve(13,60)
assert res13.status==0 and res13.x is not None
xv=np.round(res13.x).astype(int)
S13=[i for i in range(v) if xv[i]]; T13=[i for i in range(v) if xv[v+i]]
assert len(S13)==13 and len(T13)==13 and all((p,l) not in inc for p in S13 for l in T13)
res14,t14=solve(14,240)
cauchy=math.floor((q+1)*math.sqrt(q)-q)
assert cauchy==14
assert res14.status==2, (res14.status,res14.message)
out={
 'corte':'32c','fecha':datetime.now().isoformat(timespec='seconds'),
 'campo':'PG(2,7), v=57, rectas de tamano 8; mesas z7 = complemento incidencia',
 'cota_cauchy':{'formula':'floor((q+1)*sqrt(q)-q)','valor':cauchy},
 'control_s13':{'status':int(res13.status),'tiempo_s':t13,'existe_K13':True,
                'puntos':S13,'rectas':T13,
                'verificado':'ningun par (p,l) elegido incide'},
 'prueba_s14':{'status':int(res14.status),'mensaje':res14.message,'tiempo_s':t14,
               'metodo':'MILP de biclique balanceado con simetria PGL fijada en anti-flag (p0,l0)',
               'conclusion':'K14,14 infactible'},
 'max_biclique_Z7':13,
 'conclusiones':[
   'K13,13 existe en Z7 (testigo verificado).',
   'K14,14 es infactible aun con la simetria PGL fijada, y Cauchy ya limita s<=14.',
   'Por tanto max biclique de Z7 = 13; secuencia exacta q=2:2, q=3:3, q=4:6, q=5:7, q=7:13.'
 ],
 'tiempo_total_s':round(time.time()-t0,2)
}
with open(os.path.join(HERE,'corte_32c_z7_biclique.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
print('cauchy',cauchy,'s13',res13.status,t13,'s14',res14.status,t14,'max 13')

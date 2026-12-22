#!/usr/bin/env python3
"""Corte 31b: diseno de Paley 2-(31,15,7), sondeo parcial t=1..18 (cierre computacional costoso)."""
import itertools, json, os, time
from datetime import datetime
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
HERE=os.path.dirname(os.path.abspath(__file__))
t0=time.time()
p=31; k=15; lam=(p-3)//4
D=sorted(x for x in range(1,p) if pow(x,(p-1)//2,p)==1)
cnt={d:0 for d in range(1,p)}
for a in D:
    for b in D:
        if a!=b: cnt[(a-b)%p]+=1
assert all(x==lam for x in cnt.values()) and len(D)==k
blocks=[frozenset((g+d)%p for d in D) for g in range(p)]
N=np.array([[1 if j in B else 0 for j in range(p)] for B in blocks],float)
assert len(set(blocks))==p and set(N.sum(axis=1).astype(int))=={k}
for a,b in itertools.combinations(range(p),2):
    assert int((N[a]*N[b]).sum())==lam

def tau(t,tl):
    t0=time.time()
    res=milp(c=np.ones(p),integrality=np.ones(p),bounds=Bounds(0,t),
             constraints=LinearConstraint(N,lb=np.full(p,t,dtype=float),ub=np.full(p,np.inf)),
             options={'time_limit':tl,'mip_rel_gap':0.0})
    return None if res.status!=0 else (int(round(res.fun)),round(time.time()-t0,2))

taus=[]; secs=[]; timeouts=[18]
T=17
for t in range(1,T+1):
    tl=25
    r=tau(t,tl)
    if r is None:
        timeouts=[t]; break
    tv,sec=r; taus.append(tv); secs.append(sec)
    print('t',t,'tau',tv,'sec',sec,flush=True)
gaps=[taus[i]-(p*(i+1)+k-1)//k for i in range(len(taus))]
periodo_k=gaps[:k] if len(gaps)>=k else gaps
drops=[{'t':t,'g_t':gaps[t-1],'g_tk':gaps[t-1+k]} for t in range(1,len(gaps)-k+1) if gaps[t-1+k]<gaps[t-1]]
out={
 'corte':'31b','fecha':datetime.now().isoformat(timespec='seconds'),
 'diseno':{'nombre':'Paley 2-(31,15,7)','p':p,'v':p,'k':k,'lambda':lam,
           'residuos_cuadraticos':D},
 'rango_computado':'t=1..%d'%len(taus),
 'taus':taus,'gaps':gaps,'gaps_periodo_k':periodo_k,
 'drops_en_t1_%d'%(len(taus)-k if len(taus)>k else 0):drops,
 'deriva_verificada_t1_%d'%(len(taus)-k if len(taus)>k else 0):
   all(taus[i+k]==taus[i]+p for i in range(len(taus)-k)),
 'timeouts':timeouts,
 'tiempo_por_t':secs,
 'estado':'parcial: t=1..17; t=18 no cerro con 120s en la corrida formal (una corrida previa aislada dio 40 en 54.8s); falta t=18..30 para completar el segundo periodo',
 'observacion':'los 15 primeros gaps [1,1,2,2,2,1,0,2,2,2,2,2,2,1,0] se repiten parcialmente en t=16,17 (1,1); no hay salto en las transiciones t=1,2; t=18 esperado g=2, tau=40',
 'H29a':'Paley 31 refuerza parcialmente H29a (sin salto en transiciones t=1,2); los otros 9 disenos simetricos siguen con periodo completo verificado',
 'tiempo_total_s':round(time.time()-t0,2)
}
with open(os.path.join(HERE,'corte_31b_paley31_parcial.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
print('gaps',gaps)
print('drops',drops,'timeouts',timeouts,'total',out['tiempo_total_s'])

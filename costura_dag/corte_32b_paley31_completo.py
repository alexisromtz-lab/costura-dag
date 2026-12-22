#!/usr/bin/env python3
"""Corte 32b: Paley 2-(31,15,7), tau_t completo t=1..30 con ruptura de simetria ciclica."""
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
assert len(D)==k and all(x==lam for x in cnt.values())
blocks=[frozenset((g+d)%p for d in D) for g in range(p)]
N=np.array([[1 if j in B else 0 for j in range(p)] for B in blocks],float)
assert len(set(blocks))==p and set(N.sum(axis=1).astype(int))=={k}
for a,b in itertools.combinations(range(p),2):
    assert int((N[a]*N[b]).sum())==lam
# ruptura de simetria ciclica: rotar el minimo a la posicion 0 => x0 <= xi
S=[]
for i in range(1,p):
    row=np.zeros(p); row[0]=1; row[i]=-1; S.append(row)
A=np.vstack([N,np.array(S)])
lb=np.concatenate([np.full(p,0.0),np.full(p-1,-np.inf)])
ub=np.concatenate([np.full(p,np.inf),np.zeros(p-1)])

taus=[]; xs=[]; secs=[]
for t in range(1,2*k+1):
    tt=time.time(); lb[:p]=t
    res=milp(c=np.ones(p),integrality=np.ones(p),bounds=Bounds(0,float(t)),
             constraints=LinearConstraint(A,lb=lb,ub=ub),
             options={'time_limit':120,'mip_rel_gap':0.0})
    assert res.status==0,(t,res.status,res.message)
    tv=int(round(res.fun)); xv=np.round(res.x).astype(int).tolist()
    # verificar factibilidad de la solucion devuelta en el modelo original
    assert sum(xv)==tv and len(xv)==p and all(0<=xi<=t for xi in xv)
    assert all(int((N[g]*np.array(xv)).sum())>=t for g in range(p))
    taus.append(tv); xs.append(xv); secs.append(round(time.time()-tt,2))
    print('t',t,'tau',tv,'sec',secs[-1],flush=True)
gaps=[taus[i]-(p*(i+1)+k-1)//k for i in range(2*k)]
assert gaps[:k]==gaps[k:2*k]
assert all(taus[i+k]==taus[i]+p for i in range(k))
drops=[{'t':t,'g_t':gaps[t-1],'g_tk':gaps[t-1+k]} for t in range(1,k+1) if gaps[t-1+k]<gaps[t-1]]
assert not drops
# cotejo con corridas parciales previas
for fname,key in [('corte_31b_paley31_parcial.json','taus'),('paley31_continuacion.json',None)]:
    fp=os.path.join(HERE,fname)
    if os.path.exists(fp):
        d=json.load(open(fp))
        if key: assert d[key]==taus[:len(d[key])]
out={
 'corte':'32b','fecha':datetime.now().isoformat(timespec='seconds'),
 'diseno':{'nombre':'Paley 2-(31,15,7)','p':p,'v':p,'k':k,'lambda':lam,
           'residuos_cuadraticos':D,'parametros_verificados':True},
 'ruptura_simetria':'se impone x0<=xi (rotacion ciclica valida) sobre las 31 variables',
 'rango':'t=1..30 (dos periodos completos k=15)',
 'taus':taus,'gaps':gaps,'gaps_periodo_k':gaps[:k],
 'periodo_gap_exacto':gaps[:k]==gaps[k:2*k],
 'deriva_exacta':all(taus[i+k]==taus[i]+p for i in range(k)),
 'drops':drops,
 'soluciones_x':xs,'tiempo_por_t':secs,
 'H29a':'Paley 31 pasa a ser el decimo diseno simetrico con periodo completo verificado; cero saltos transitorios en los 10 disenos',
 'conclusiones':[
   'La ruptura de simetria ciclica redujo t=18 de timeout/55s a ~12s y completo t=18..30.',
   'tau_t(Paley31) t=1..30: '+str(taus),
   'g_t tiene periodo exacto 15: '+str(gaps[:k])+'; deriva tau_{t+15}=tau_t+31.',
   'H29a suma un diseno simetrico completo mas (10 en total), sin contraejemplo.'
 ],
 'tiempo_total_s':round(time.time()-t0,2)
}
with open(os.path.join(HERE,'corte_32b_paley31_completo.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
print('period',out['periodo_gap_exacto'],'drift',out['deriva_exacta'],'time',out['tiempo_total_s'])

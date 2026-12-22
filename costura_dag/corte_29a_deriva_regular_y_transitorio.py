#!/usr/bin/env python3
"""Corte 29a: deriva afin, teorema de eventual periodicidad y salto transitorio regular."""
import itertools, json, os, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from datetime import datetime

HERE=os.path.dirname(os.path.abspath(__file__))
t0=time.time()

def solve_tau(Nmat, v, t, time_limit=30):
    res=milp(c=np.ones(v), integrality=np.ones(v), bounds=Bounds(0,t),
             constraints=LinearConstraint(Nmat, lb=np.full(Nmat.shape[0], t, dtype=float),
                                          ub=np.full(Nmat.shape[0], np.inf)),
             options={'time_limit':time_limit, 'mip_rel_gap':0.0})
    assert res.status==0, res.message
    return int(round(res.fun)), np.round(res.x).astype(int).tolist()

def profile(Nmat,v,k,T):
    taus=[]; ws=[]
    for t in range(1,T+1):
        tv,w=solve_tau(Nmat,v,t); taus.append(tv); ws.append(w)
    ceilv=[(v*t+k-1)//k for t in range(1,T+1)]
    gaps=[taus[i]-ceilv[i] for i in range(T)]
    drops=[{'t':i+1,'g_t':gaps[i],'g_tk':gaps[i+k]} for i in range(T-k) if gaps[i+k]<gaps[i]]
    return {'taus':taus,'ceil':ceilv,'gaps':gaps,'drops':drops,'pesos':ws}

# 1) No-regular counterexample: un solo borde k=2 sobre v=3
single={'v':3,'k':2,'bloques':[[0,1]],
        'taus_t1_8':list(range(1,9)),
        'ceil_3t_2_t1_8':[2,3,5,6,8,9,11,12],
        'gaps_t1_8':[t-((3*t+1)//2) for t in range(1,9)],
        'observacion':'g_t no acotado inferiormente; no hay periodicidad eventual (el hipergrafo no es regular)'}

# 2) Biplano 2-(16,6,2) via difference set bent en F2^4
D=[x for x in range(16) if (((x>>0)&1)&((x>>1)&1)) ^ (((x>>2)&1)&((x>>3)&1))]
D=[x for x in range(16) if (((x&1)*((x>>1)&1)) ^ (((x>>2)&1)*((x>>3)&1)))]
assert len(D)==6
dc={d:0 for d in range(1,16)}
for a in D:
    for b in D:
        if a!=b: dc[a^b]+=1
assert all(v==2 for v in dc.values())
blocks16=[frozenset(g^d for d in D) for g in range(16)]
assert len(set(blocks16))==16
for p in range(16):
    assert sum(p in B for B in blocks16)==6
for p,q in itertools.combinations(range(16),2):
    assert sum(p in B and q in B for B in blocks16)==2
N16=np.array([[1 if j in B else 0 for j in range(16)] for B in blocks16],float)
p16=profile(N16,16,6,18)
b16={'nombre':'biplano 2-(16,6,2)','v':16,'k':6,'m':16,'diferencia_bent':D,
     'perfil':p16,'deriva_t1_12_ok':all(p16['taus'][i+6]==p16['taus'][i]+16 for i in range(12))}

# 3) Hadamard 2-(15,7,3) (Sylvester H16, borrar fila/col 0, +1 -> incidencia)
H=np.array([[1 if bin(x&y).count('1')%2==0 else 0 for y in range(16)] for x in range(16)])
N15=H[1:,1:].astype(float)
assert set(N15.sum(axis=1).astype(int))=={7}
assert set(N15.sum(axis=0).astype(int))=={7}
assert {int((N15[i]*N15[j]).sum()) for i,j in itertools.combinations(range(15),2)}=={3}
p15=profile(N15,15,7,15)
h15={'nombre':'Hadamard 2-(15,7,3)','v':15,'k':7,'m':15,'perfil':p15,
     'deriva_t1_8_ok':all(p15['taus'][i+7]==p15['taus'][i]+15 for i in range(8))}

# 4) PG(2,4) lineas
class F4:
    add=staticmethod(lambda a,b:a^b)
    @staticmethod
    def mul(a,b):
        a0=a&1;a1=(a>>1)&1;b0=b&1;b1=(b>>1)&1
        c0=(a0*b0)^(a1*b1); c1=(a0*b1)^(a1*b0)^(a1*b1)
        return c0|(c1<<1)
    @staticmethod
    def inv(a): return F4.mul(a,a)
def norm4(t):
    fst=next(u for u in t if u!=0); iv=F4.inv(fst)
    return tuple(F4.mul(u,iv) for u in t)
pts=sorted({norm4((x,y,z)) for x in range(4) for y in range(4) for z in range(4) if (x,y,z)!=(0,0,0)})
lns=pts[:]; v21=len(pts)
assert v21==21
def dot4(p,l):
    s=0
    for a,b in zip(p,l): s=F4.add(s,F4.mul(a,b))
    return s
H21=np.array([[1 if dot4(p,l)==0 else 0 for l in lns] for p in pts],float)
assert all(int(H21[:,L].sum())==5 for L in range(21))
A21=H21.T.copy() # filas=rectas, columnas=puntos
p21=profile(A21,21,5,12)
pg24={'nombre':'lineas PG(2,4)','v':21,'k':5,'m':21,'perfil':p21,
      'deriva_t1_7_ok':all(p21['taus'][i+5]==p21['taus'][i]+21 for i in range(7))}

# 5) Salto transitorio regular: configuracion 3-uniforme 3-regular v=9, 9 bloques
blocks9=[{0,2,5},{3,4,7},{1,4,6},{8,0,6},{0,1,4},{5,6,7},{8,3,5},{8,2,3},{1,2,7}]
deg9=[sum(i in B for B in blocks9) for i in range(9)]
assert deg9==[3]*9
N9=np.array([[1 if j in B else 0 for j in range(9)] for B in blocks9],float)
p9=profile(N9,9,3,12)
drop9={'nombre':'configuracion 3-uniforme 3-regular (v=9,m=9)','bloques':[sorted(B) for B in blocks9],
       'grados':deg9,'perfil':p9,
       'deriva_falla':[{'t':t,'tau_t':p9['taus'][t-1],'tau_tk_esperado':p9['taus'][t-1]+9,
                        'tau_tk_real':p9['taus'][t-1+3]} for t in (1,2)],
       'estabiliza_t3_5': [p9['gaps'][2],p9['gaps'][3],p9['gaps'][4]]}

out={
 'corte':'29a','fecha':datetime.now().isoformat(timespec='seconds'),
 'teorema_corregido':{
   'hipotesis':'E hipergrafo k-uniforme r-regular sobre v vertices (m bloques, mk=vr)',
   'g_t':'tau_t(E) - ceil(v*t/k)',
   'resultado':'g_t es entero >=0 y g_{t+k} <= g_t; luego cada clase t mod k estabiliza y tau_{t+k}=tau_t+v para todo t suficientemente grande',
   'contraejemplo_no_regular':single,
   'nota':'la desigualdad g_{t+k}<=g_t usa solo tau_{t+k}<=tau_t+v; el >=0 usa regularidad (m/r=v/k); no vale para hipergrafos no regulares'
 },
 'disenos_simetricos_sin_salto':[b16,h15,pg24],
 'salto_transitorio_regular':drop9,
 'hipotesis':{
   'H29a':'Todo diseno simetrico 2-(v,k,lambda) medido tiene g_t periodico mod k desde t=1 (sin transitorio); los hipergrafos r-regulares generales si pueden tener salto transitorio (ejemplo 9 bloques, k=r=3).',
   'abierto':'probar o refutar H29a para disenos simetricos; buscar el minimo v de un hipergrafo regular con salto (candidato actual v=9,k=r=3)'
 },
 'conclusiones':[
   'La afirmacion de que cualquier hipergrafo k-uniforme termina siendo afin-periodico es falsa: el borde unico v=3,k=2 da g_t=t-ceil(3t/2) no acotada.',
   'Para r-regulares es cierta la monoconia g_{t+k}<=g_t y la eventual periodicidad; 2-(16,6,2), Hadamard 2-(15,7,3) y PG(2,4) no muestran salto en los rangos medidos.',
   'Si existe salto transitorio real: la configuracion de 9 bloques, k=r=3 tiene g=[1,1,0,0,...], con tau_4=12<tau_1+9=13 y tau_5=15<tau_2+9=16.',
   'Tras t=3,4,5 con g=0, la monoconia fuerza g=0 para todo t>=3 (deriva exacta permanente).'
 ],
 'tiempo_s':round(time.time()-t0,2)
}
with open(os.path.join(HERE,'corte_29a_deriva_regular_y_transitorio.json'),'w') as f:
    json.dump(out,f,indent=1,ensure_ascii=False)
print('=== 29a ===')
print('no-regular gaps:',single['gaps_t1_8'])
for obj in [b16,h15,pg24]:
    p=obj['perfil']
    print(obj['nombre'],'taus[:12]=',p['taus'][:12],'gaps=',p['gaps'],'drops=',p['drops'])
    print('  deriva_ok',obj.get('deriva_t1_12_ok',obj.get('deriva_t1_8_ok',obj.get('deriva_t1_7_ok'))))
print('transitorio:',drop9['perfil']['taus'][:12], 'gaps=',drop9['perfil']['gaps'], 'deriva_falla=',drop9['deriva_falla'])
print('tiempo',out['tiempo_s'])

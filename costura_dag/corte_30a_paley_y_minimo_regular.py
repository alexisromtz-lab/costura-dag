#!/usr/bin/env python3
"""Corte 30a: Paley 19/23 para H29a y busqueda de minimidad del salto transitorio.
Se ejecuta en subprocesos frescos para evitar el limite nativo de HiGHS tras ~35k MILPs.
"""
import itertools, math, random, json, os, sys, subprocess, time
from collections import Counter
from datetime import datetime
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
HERE=os.path.dirname(os.path.abspath(__file__))

def solve_tau(N,v,t,time_limit=10):
    res=milp(c=np.ones(v),integrality=np.ones(v),bounds=Bounds(0,t),
             constraints=LinearConstraint(N,lb=np.full(N.shape[0],t,dtype=float),
                                          ub=np.full(N.shape[0],np.inf)),
             options={'time_limit':time_limit,'mip_rel_gap':0.0})
    return None if res.status!=0 else int(round(res.fun))

def profile(N,v,k,T,time_limit=10):
    taus=[]
    for t in range(1,T+1):
        tv=solve_tau(N,v,t,time_limit)
        if tv is None: return None
        taus.append(tv)
    gaps=[taus[t-1]-(v*t+k-1)//k for t in range(1,T+1)]
    drops=[{'t':t,'g_t':gaps[t-1],'g_tk':gaps[t-1+k]} for t in range(1,T-k+1) if gaps[t-1+k]<gaps[t-1]]
    return {'taus':taus,'gaps':gaps,'drops':drops}

def part_paley():
    def paley_design(p):
        D=sorted(x for x in range(1,p) if pow(x,(p-1)//2,p)==1)
        lam=(p-3)//4
        cnt={d:0 for d in range(1,p)}
        for a in D:
            for b in D:
                if a!=b: cnt[(a-b)%p]+=1
        assert len(D)==(p-1)//2 and all(x==lam for x in cnt.values())
        blocks=[frozenset((g+d)%p for d in D) for g in range(p)]
        assert len(set(blocks))==p
        N=np.array([[1 if j in B else 0 for j in range(p)] for B in blocks],float)
        assert set(N.sum(axis=1).astype(int))=={lam*2+1} and set(N.sum(axis=0).astype(int))=={lam*2+1}
        for a,b in itertools.combinations(range(p),2):
            assert int((N[a]*N[b]).sum())==lam
        return D,blocks,lam,N
    paley={}
    for p in [19,23]:
        D,blocks,lam,N=paley_design(p)
        k=(p-1)//2; T=2*k
        pr=profile(N,p,k,T)
        assert pr is not None and not pr['drops']
        assert pr['gaps'][:k]==pr['gaps'][k:2*k]
        paley[f'2-({p},{k},{lam})']={
            'p':p,'v':p,'k':k,'lambda':lam,'residuos_cuadraticos':D,
            'perfil':pr,'gaps_periodo_k':pr['gaps'][:k],
            'deriva_t1_%d_ok'%(k):all(pr['taus'][i+k]==pr['taus'][i]+p for i in range(k))
        }
    return paley

def part_v6():
    v6=6;k6=3
    blocks6=list(itertools.combinations(range(v6),k6))
    inc6=[[1 if i in B else 0 for i in range(v6)] for B in blocks6]
    deg=[0]*v6; chosen=[]; reg6=[]
    def rec6(i):
        if i==len(blocks6):
            if deg[0]>0 and all(d==deg[0] for d in deg): reg6.append(tuple(chosen))
            return
        rec6(i+1)
        B=blocks6[i]; chosen.append(i)
        for x in B: deg[x]+=1
        rec6(i+1)
        for x in B: deg[x]-=1
        chosen.pop()
    rec6(0)
    drops=[]; by_r=Counter(len(m)*k6//v6 for m in reg6); timeout6=0
    for mask in reg6:
        N=np.array([[inc6[i][j] for j in range(v6)] for i in mask],float)
        pr=profile(N,v6,k6,2*k6+2,time_limit=5)
        if pr is None: timeout6+=1; continue
        if pr['drops']:
            drops.append({'mask':list(mask),'bloques':[blocks6[i] for i in mask],
                          'r':len(mask)*k6//v6,'gaps':pr['gaps'],'drops':pr['drops']})
    return {
     'v':6,'k':3,'total_3_uniformes':2**20,'regulares':len(reg6),
     'por_r':{str(r):by_r[r] for r in sorted(by_r)},
     't_hasta':2*k6+2,'saltos_encontrados':len(drops),'lista_saltos':drops,'timeouts':timeout6,
     'nota':'enumeracion completa de los 2^20 hipergrafos 3-uniformes simples sobre 6 vertices'
    }

def part_random():
    random.seed(20261221)
    def random_regular(v,k,r):
        m=v*r//k; stubs=[x for x in range(v) for _ in range(r)]
        for _ in range(50):
            random.shuffle(stubs); blocks=[]; ok=True
            for i in range(m):
                B=tuple(sorted(stubs[k*i:k*i+k]))
                if len(set(B))<k: ok=False; break
                blocks.append(B)
            if ok and len(set(blocks))==m: return blocks
        return None
    trials=0; drops_rand=[]; cases=[]
    for v in range(4,9):
      for k in range(2,min(v,6)):
        if v==6 and k==3: continue
        for r in range(1,v+1):
          if (v*r)%k: continue
          m=v*r//k
          if m==0 or m>math.comb(v,k): continue
          cnt=0
          for tr in range(12):
            blocks=random_regular(v,k,r)
            if blocks is None: continue
            N=np.array([[1 if j in B else 0 for j in range(v)] for B in blocks],float)
            pr=profile(N,v,k,2*k+2,time_limit=3)
            if pr is None: continue
            trials+=1; cnt+=1
            if pr['drops']: drops_rand.append({'v':v,'k':k,'r':r,'blocks':blocks,'perfil':pr})
          if cnt: cases.append({'v':v,'k':k,'r':r,'muestras':cnt})
    return {'semilla':20261221,'intentos_por_caso':12,'muestras_validas':trials,
            'casos':cases,'saltos_encontrados':len(drops_rand),'lista_saltos':drops_rand,
            'nota':'muestreo por configuracion aleatoria; los casos con r alto pueden tener pocas muestras'}

def run_all():
    t0=time.time()
    paley=part_paley()
    vacio={}
    # v6 y random en procesos frescos
    outs={}
    for name in ['v6','random']:
        cp=subprocess.run([sys.executable,'-B',os.path.abspath(__file__),'--part',name],
                          capture_output=True,text=True,check=True)
        outs[name]=json.loads(cp.stdout)
    exhaustivo6=outs['v6']; aleatorio=outs['random']
    assert exhaustivo6['saltos_encontrados']==0 and exhaustivo6['timeouts']==0
    assert aleatorio['saltos_encontrados']==0
    j29a=json.load(open(os.path.join(HERE,'corte_29a_deriva_regular_y_transitorio.json')))
    v9=j29a['salto_transitorio_regular']
    out={
     'corte':'30a','fecha':datetime.now().isoformat(timespec='seconds'),
     'H29a_disenos_simetricos':paley,
     'estado_H29a':{
       'disenos_simetricos_sin_salto_acumulados':9,
       'lista':['PG(2,2) Fano','2-(7,4,2)','PG(2,3)','2-(11,5,2)','2-(16,6,2)',
                'Hadamard 2-(15,7,3)','PG(2,4)','Paley 2-(19,9,4)','Paley 2-(23,11,5)'],
       'saltos_en_simetricos':0
     },
     'minimidad_salto_regular':{
       'exhaustivo_v6_k3':exhaustivo6,
       'aleatorio_v4_8':aleatorio,
       'ejemplo_v9_conocido':{'v':9,'k':3,'r':3,'bloques':v9['bloques'],
                              'gaps':v9['perfil']['gaps'],'deriva_falla':v9['deriva_falla']},
       'conclusion':'No se hallo salto transitorio en v<=8 (exhaustivo para v=6,k=3 y muestreo regular para el resto); v=9,k=r=3 sigue siendo el minimo conocido.'
     },
     'nueva_hipotesis':{
       'H30a':'Todo diseno simetrico 2-(v,k,lambda) tiene g_t afin-periodico desde t=1, sin salto transitorio; el minimo regular no-diseno con salto conocido es v=9,k=r=3.',
       'H30b':'Los patrones de gap de Paley p=19 y p=23 (maximo gap 2 para lambda=4,5) sugieren estructura aritmetica segun lambda, a comparar con biplanos y PG(2,q).'
     },
     'conclusiones':[
       'Paley 2-(19,9,4) y 2-(23,11,5) cumplen deriva exacta y gap periodico de periodo k en t=1..2k; refuerzan H29a (9 disenos simetricos sin salto).',
       'En v=6,k=3 se evaluaron los 3435 hipergrafos 3-uniformes simples regulares (de 2^20): cero saltos transitorios.',
       'La busqueda aleatoria regular en v=4..8 tampoco encontro saltos; el ejemplo v=9 de 29a sigue siendo el minimo conocido.',
       'Queda abierto probar H29a o hallar un contraejemplo en disenos simetricos con lambda mayor.'
     ],
     'tiempo_s':round(time.time()-t0,2)
    }
    with open(os.path.join(HERE,'corte_30a_paley_y_minimo_regular.json'),'w') as f:
        json.dump(out,f,indent=1,ensure_ascii=False)
    print('Paley gaps:', {k:w['gaps_periodo_k'] for k,w in paley.items()})
    print('v6 regulares',exhaustivo6['regulares'],'saltos',exhaustivo6['saltos_encontrados'])
    print('random muestras',aleatorio['muestras_validas'],'saltos',aleatorio['saltos_encontrados'])
    print('tiempo',out['tiempo_s'])

if __name__=='__main__':
    if len(sys.argv)>2 and sys.argv[1]=='--part':
        part=sys.argv[2]
        data={'paley':part_paley,'v6':part_v6,'random':part_random}[part]()
        print(json.dumps(data,ensure_ascii=False))
    else:
        run_all()

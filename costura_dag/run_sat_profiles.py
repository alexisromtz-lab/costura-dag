#!/usr/bin/env python3
"""Barrido SAT de todos los perfiles de fila posibles para w=26 en k=6, n=13."""
import subprocess, sys, os, json, time
HERE=os.path.dirname(os.path.abspath(__file__))
N=13; K=6
profs=set()
def rec(rem,maxp,parts):
    if rem==0:
        if len(parts)<=N:
            profs.add(tuple(sorted(parts,reverse=True)+[0]*(N-len(parts))))
        return
    if len(parts)==N: return
    for p in range(min(rem,maxp),0,-1): rec(rem-p,p,parts+[p])
rec(26,26,[])
todo=[]
for d in sorted(profs,reverse=True):
    a0=d.count(0); a1=d.count(1); a2=d.count(2)
    if a0+a1>K: continue  # imposible: 6 filas de grado <=1 dan union <=6 <8
    ER=sum(x-2 for x in d if x>=3)
    if a2>=K-a0-a1:
        # cota §33: 2a0+a1 (=ER por la identidad de suma) y ER+q+|M|<=4
        if 2*a0+a1!=ER: continue
        if ER>4: continue
        todo.append(('cota',list(d)))
    else:
        todo.append(('a2<t',list(d)))
print('perfiles a testear:',len(todo),flush=True)
res=[]
t0=time.time()
for typ,d in todo:
    ps=','.join(map(str,d))
    try:
        p=subprocess.run([sys.executable,os.path.join(HERE,'sat_k6_lex.py'),'26',ps,'glucose42'],
                         capture_output=True,text=True,timeout=90)
        out=p.stdout.strip().splitlines()
        ans=None
        for line in out:
            if line.startswith('SAT') or line.startswith('UNSAT'):
                ans=line.split()[0]
        print(f'[{len(res)+1}/{len(todo)}] {typ} {d} -> {ans} ({round(time.time()-t0,1)}s)',flush=True)
        res.append({'tipo':typ,'profile':d,'resultado':ans,'log':out[-3:]})
        if ans=='SAT':
            print('ENCONTRADO TESTIGO',d,out,flush=True)
            break
    except subprocess.TimeoutExpired:
        print(f'[{len(res)+1}/{len(todo)}] {typ} {d} -> TIMEOUT',flush=True)
        res.append({'tipo':typ,'profile':d,'resultado':'TIMEOUT'})
with open(os.path.join(HERE,'sat_k6_profiles_resultado.json'),'w') as f:
    json.dump({'todo':todo,'resultados':res},f,indent=1,ensure_ascii=False)
print('FIN',flush=True)

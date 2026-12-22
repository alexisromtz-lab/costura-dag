#!/usr/bin/env python3
"""SAT k=6 con ruptura de simetria lexicografica en filas y columnas."""
import itertools, sys, time, json, os
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
HERE=os.path.dirname(os.path.abspath(__file__))
n=13;k=6
W=int(sys.argv[1]) if len(sys.argv)>1 else 26
profile=sys.argv[2] if len(sys.argv)>2 else None
solver_name=sys.argv[3] if len(sys.argv)>3 else 'cadical153'
t0=time.time()
def xvar(i,j): return 1+i*n+j
nextvar=n*n+1
clauses=[]
def newvar():
    global nextvar
    v=nextvar; nextvar+=1; return v
def lex_ge(a,b):
    p=[newvar() for _ in range(n)]
    clauses.append([p[0]])
    for k in range(n):
        clauses.append([-p[k], a[k], -b[k]])
    for k in range(n-1):
        pn=p[k+1]
        clauses.append([-pn, p[k]])
        clauses.append([-pn, -a[k], b[k]])
        clauses.append([-pn, -b[k], a[k]])
        clauses.append([-p[k], a[k], b[k], pn])
        clauses.append([-p[k], -a[k], -b[k], pn])
# OR por S, columna
for S in itertools.combinations(range(n),k):
    ys=[]
    for j in range(n):
        y=newvar(); ys.append(y)
        lits=[xvar(i,j) for i in S]
        for l in lits: clauses.append([-l,y])
        clauses.append([-y]+lits)
    enc=CardEnc.atleast(lits=ys,bound=k+2,top_id=nextvar-1,encoding=EncType.seqcounter)
    nextvar=enc.nv+1; clauses.extend(enc.clauses)
# total
allx=[xvar(i,j) for i in range(n) for j in range(n)]
enc=CardEnc.equals(lits=allx,bound=W,top_id=nextvar-1,encoding=EncType.seqcounter)
nextvar=enc.nv+1; clauses.extend(enc.clauses)
if profile:
    deg=[int(x) for x in profile.split(',')]
    for i in range(n):
        enc=CardEnc.equals(lits=[xvar(i,j) for j in range(n)],bound=deg[i],top_id=nextvar-1,encoding=EncType.seqcounter)
        nextvar=enc.nv+1; clauses.extend(enc.clauses)
# lex: filas ordenadas (todas) y columnas ordenadas
for i in range(n-1):
    lex_ge([xvar(i,j) for j in range(n)], [xvar(i+1,j) for j in range(n)])
for j in range(n-1):
    lex_ge([xvar(i,j) for i in range(n)], [xvar(i,j+1) for i in range(n)])
print(f'W={W} profile={profile} vars={nextvar-1} clauses={len(clauses)} build={round(time.time()-t0,1)}',flush=True)
with Solver(name=solver_name) as sol:
    for c in clauses: sol.add_clause(c)
    ts=time.time(); sat=sol.solve(); dt=round(time.time()-ts,1)
    print('SAT' if sat else 'UNSAT','solve_s',dt,'total_s',round(time.time()-t0,1),flush=True)
    out={'W':W,'profile':profile,'sat':bool(sat),'solver':solver_name,'solve_s':dt,'vars':nextvar-1,'clauses':len(clauses)}
    if sat:
        model=set(l for l in sol.get_model() if l>0)
        X=[[1 if xvar(i,j) in model else 0 for j in range(n)] for i in range(n)]
        rows=[[j for j in range(n) if X[i][j]] for i in range(n)]
        ok=all(len(set(j for i in S for j in rows[i]))>=k+2 for S in itertools.combinations(range(n),k))
        out.update({'rows':rows,'verified':ok,'rowdeg':sorted([len(r) for r in rows],reverse=True),'coldeg':sorted([sum(X[i][j] for i in range(n)) for j in range(n)],reverse=True)})
        print(rows,'verified',ok,'rowdeg',out['rowdeg'],'coldeg',out['coldeg'])
    with open(os.path.join(HERE,f'sat_k6_lex_W{W}'+('_prof' if profile else '')+'.json'),'w') as f:
        json.dump(out,f,indent=1,ensure_ascii=False)

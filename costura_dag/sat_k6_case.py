#!/usr/bin/env python3
"""SAT k=6 con perfil objetivo y ruptura de simetria por estructura de hojas."""
import itertools, sys, time, json, os
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
HERE=os.path.dirname(os.path.abspath(__file__))
n=13;k=6
case=sys.argv[1] if len(sys.argv)>1 else 'A0'
W=26
deg=[3,3,3]+[2]*7+[1,1,1]  # rows 0..2 deg3, 3..9 deg2, 10..12 deg1
fix1=set(); fix0=set()
if case=='A0':
    for i,c in [(10,0),(11,1),(12,2)]: fix1.add((i,c))
    for i in range(3,10):
        for c in (0,1,2): fix0.add((i,c))
elif case=='A1':
    for i,c in [(10,0),(11,1),(12,2),(3,0)]: fix1.add((i,c))
    for i in range(3,10):
        for c in (0,1,2):
            if (i,c) not in fix1: fix0.add((i,c))
elif case=='A2':
    for i,c in [(10,0),(11,1),(12,2),(3,0),(3,1)]: fix1.add((i,c))
    for i in range(3,10):
        for c in (0,1,2):
            if (i,c) not in fix1: fix0.add((i,c))
    fix0.add((3,2))
elif case=='B':
    for i,c in [(10,0),(11,0),(12,1)]: fix1.add((i,c))
    for i in range(3,10):
        for c in (0,1): fix0.add((i,c))
else:
    raise SystemExit('bad case')

t0=time.time()
def xvar(i,j): return 1+i*n+j
nextvar=n*n+1
clauses=[]
# aux OR y_{S,j}
for S in itertools.combinations(range(n),k):
    ys=[]
    for j in range(n):
        y=nextvar; nextvar+=1; ys.append(y)
        lits=[xvar(i,j) for i in S]
        for l in lits: clauses.append([-l,y])
        clauses.append([-y]+lits)
    enc=CardEnc.atleast(lits=ys,bound=k+2,top_id=nextvar-1,encoding=EncType.seqcounter)
    nextvar=enc.nv+1; clauses.extend(enc.clauses)
# dual: OR z_{T,i} por 6 columnas
for T in itertools.combinations(range(n),k):
    zs=[]
    for i in range(n):
        z=nextvar; nextvar+=1; zs.append(z)
        lits=[xvar(i,j) for j in T]
        for l in lits: clauses.append([-l,z])
        clauses.append([-z]+lits)
    enc=CardEnc.atleast(lits=zs,bound=k+2,top_id=nextvar-1,encoding=EncType.seqcounter)
    nextvar=enc.nv+1; clauses.extend(enc.clauses)
# row sums
for i in range(n):
    enc=CardEnc.equals(lits=[xvar(i,j) for j in range(n)],bound=deg[i],top_id=nextvar-1,encoding=EncType.seqcounter)
    nextvar=enc.nv+1; clauses.extend(enc.clauses)
# total
enc=CardEnc.equals(lits=[xvar(i,j) for i in range(n) for j in range(n)],bound=W,top_id=nextvar-1,encoding=EncType.seqcounter)
nextvar=enc.nv+1; clauses.extend(enc.clauses)
# fijos
for (i,j) in fix1: clauses.append([xvar(i,j)])
for (i,j) in fix0: clauses.append([-xvar(i,j)])
print(f'case={case} vars={nextvar-1} clauses={len(clauses)} build={round(time.time()-t0,1)}',flush=True)
with Solver(name='cadical153') as sol:
    for c in clauses: sol.add_clause(c)
    ts=time.time(); sat=sol.solve(); dt=round(time.time()-ts,1)
    print('SAT' if sat else 'UNSAT','solve_s',dt,'total_s',round(time.time()-t0,1),flush=True)
    out={'case':case,'sat':bool(sat),'solve_s':dt,'vars':nextvar-1,'clauses':len(clauses)}
    if sat:
        model=set(l for l in sol.get_model() if l>0)
        X=[[1 if xvar(i,j) in model else 0 for j in range(n)] for i in range(n)]
        rows=[[j for j in range(n) if X[i][j]] for i in range(n)]
        ok=all(len(set(j for i in S for j in rows[i]))>=k+2 for S in itertools.combinations(range(n),k))
        out.update({'rows':rows,'verified':ok,'coldeg':sorted([sum(X[i][j] for i in range(n)) for j in range(n)],reverse=True)})
        print(rows,'verified',ok)
    with open(os.path.join(HERE,f'sat_k6_{case}.json'),'w') as f:
        json.dump(out,f,indent=1,ensure_ascii=False)

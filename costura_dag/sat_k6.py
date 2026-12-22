#!/usr/bin/env python3
"""SAT exacto para tau_box(K_13^6): decide si existe B con w<=26 que golpea toda caja 6x6."""
import itertools, sys, time, json, os
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver, SolverNames
HERE=os.path.dirname(os.path.abspath(__file__))
n=13; k=6
W=int(sys.argv[1]) if len(sys.argv)>1 else 26
profile = sys.argv[2] if len(sys.argv)>2 else None

t0=time.time()
def xvar(i,j): return 1 + i*n + j
nextvar = n*n + 1
clauses = []
# filas
# (opcional) perfil fijo
if profile:
    deg=[int(x) for x in profile.split(',')]

# OR por (S, columna)
for S in itertools.combinations(range(n), k):
    ys=[]
    for j in range(n):
        y=nextvar; nextvar+=1; ys.append(y)
        lits=[xvar(i,j) for i in S]
        for l in lits:
            clauses.append([-l, y])
        clauses.append([-y]+lits)
    # al menos 8 columnas tocadas por S
    enc=CardEnc.atleast(lits=ys, bound=k+2, top_id=nextvar-1, encoding=EncType.seqcounter)
    nextvar=enc.nv+1
    clauses.extend(enc.clauses)

# restriccion de total y perfil
allx=[xvar(i,j) for i in range(n) for j in range(n)]
enc=CardEnc.equals(lits=allx, bound=W, top_id=nextvar-1, encoding=EncType.seqcounter)
nextvar=enc.nv+1
clauses.extend(enc.clauses)
if profile:
    for i in range(n):
        enc=CardEnc.equals(lits=[xvar(i,j) for j in range(n)], bound=deg[i], top_id=nextvar-1, encoding=EncType.seqcounter)
        nextvar=enc.nv+1
        clauses.extend(enc.clauses)

print(f'vars={nextvar-1} clauses={len(clauses)} build_s={round(time.time()-t0,1)}',flush=True)

solver_names = ['cadical153','glucose42','glucose4','minisat22','maplesat']
sname=None
for sn in solver_names:
    try:
        Solver(name=sn); sname=sn; break
    except Exception:
        pass
print('solver',sname,flush=True)
with Solver(name=sname) as sol:
    for c in clauses: sol.add_clause(c)
    ts=time.time()
    sat=sol.solve()
    dt=round(time.time()-ts,2)
    print('SAT' if sat else 'UNSAT','solve_s',dt,'total_s',round(time.time()-t0,1),flush=True)
    out={'n':n,'k':k,'W':W,'profile':profile,'sat':bool(sat),'solver':sname,'solve_s':dt,'vars':nextvar-1,'clauses':len(clauses)}
    if sat:
        model=set(l for l in sol.get_model() if l>0)
        X=[[1 if xvar(i,j) in model else 0 for j in range(n)] for i in range(n)]
        rows=[[j for j in range(n) if X[i][j]] for i in range(n)]
        coldeg=sorted([sum(X[i][j] for i in range(n)) for j in range(n)],reverse=True)
        rowdeg=sorted([len(r) for r in rows],reverse=True)
        # verificar
        ok=all(len(set(j for i in S for j in rows[i]))>=k+2 for S in itertools.combinations(range(n),k))
        out.update({'rows':rows,'rowdeg':rowdeg,'coldeg':coldeg,'verified':ok})
        print('rowdeg',rowdeg,'coldeg',coldeg,'verified',ok)
        print(rows)
    with open(os.path.join(HERE,f'sat_k6_W{W}'+('_prof' if profile else '')+'.json'),'w') as f:
        json.dump(out,f,indent=1,ensure_ascii=False)

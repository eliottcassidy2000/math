#!/usr/bin/env python3
"""Exact CNF for binary triangle-preserving covers of VO^-(4,3)."""
from itertools import combinations, product
import argparse, time
from pysat.formula import CNF
from pysat.solvers import Solver

V = tuple(product(range(3), repeat=4))
Z=(0,0,0,0)
def add(x,y): return tuple((a+b)%3 for a,b in zip(x,y))
def neg(x): return tuple((-a)%3 for a in x)
def mul(x,j): return tuple((a*j)%3 for a in x)
def sub(x,y): return add(x,neg(y))
def Q(v):
    a,b,c,d=v
    return (a*b+c*c+d*d)%3
S = [x for x in V if x!=Z and Q(x)==0]
U = [x for x in S if x<neg(x)]
W = [x for x in V if Q(x)!=0 and x<neg(x)]
assert (len(S),len(U),len(W))==(20,10,30)
Hdict={
 "singular": [(0,0,0,0),(1,0,0,0),(2,0,0,0)],
 "nonsingular": [(0,0,0,0),(1,1,0,0),(2,2,0,0)],
 "unrestricted": [(0,0,0,0)],
}

def build(case, anchor=None):
    H=Hdict[case]
    rep={x:min(add(x,h) for h in H) for x in V}
    R=sorted(set(rep.values()))
    ev={(u,x):i for i,(u,x) in enumerate(product(U,R),1)}
    C=CNF()
    C.append(list(ev.values()))  # every nontrivial normalized assignment
    def voltage(u,x):
        return ev[u,rep[x]] if u in U else ev[neg(u),rep[add(x,u)]]
    def parity(v,target):
        p=set()
        for i in v: p.symmetric_difference_update([i])
        p=sorted(p)
        for b in range(1<<len(p)):
            if b.bit_count()%2!=target:
                C.append([-i if b>>j&1 else i for j,i in enumerate(p)])
    seen={Z}
    order=[Z]
    for x in order:
        for u in S:
            y=rep[add(x,u)]
            if y not in seen:
                seen.add(y);order.append(y);C.append([-voltage(u,x)])
    assert len(seen)==len(R)
    for u in U:
        for x in R:
            parity([voltage(u,add(x,mul(u,j))) for j in range(3)],0)
    nxt=len(ev)
    for w in W:
        via=[u for u in S if sub(w,u) in S]
        assert len(via)==6
        for x in R:
            route=[[voltage(u,x),voltage(sub(w,u),add(x,u))] for u in via]
            ys=[]
            for s in route[1:]:
                nxt+=1;ys.append(nxt)
                parity([nxt,*route[0],*s],0)
            if anchor is not None and w==(1,1,0,0) and x==Z:
                ordered=sorted(via,key=lambda u:sum(x*3**i for i,x in enumerate(u)))
                raw=[(anchor>>ordered.index(u))&1 for u in via]
                for v,r in zip(ys,raw[1:]):
                    C.append([v if r!=raw[0] else -v])
            for b in range(1,32):
                if b.bit_count()!=3:
                    C.append([-i if b>>j&1 else i for j,i in enumerate(ys)])
    return C

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('case',choices=Hdict)
    p.add_argument('--solver',default='cadical195')
    p.add_argument('--cnf')
    p.add_argument('--proof')
    p.add_argument('--anchor-pattern',type=int,choices=[14,26])
    a=p.parse_args()
    if a.anchor_pattern is not None and a.case!='unrestricted': p.error('anchor pattern is for the unrestricted chart')
    C=build(a.case,a.anchor_pattern)
    if a.cnf:C.to_file(a.cnf)
    start=time.monotonic()
    with Solver(name=a.solver,bootstrap_with=C.clauses,with_proof=bool(a.proof)) as s:
        ans=s.solve()
        print(a.case,a.solver,C.nv,len(C.clauses),'SAT' if ans else 'UNSAT',s.accum_stats(),round(time.monotonic()-start,3),flush=True)
        if ans:
            print(s.get_model())
        elif a.proof:
            with open(a.proof,'w') as f:
                for line in s.get_proof(): print(line,file=f)

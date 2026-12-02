"""Exact holonomy and cut-moment controls for one and two erased branches."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import runpy


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def compose(p,q):
    return tuple(p[x] for x in q)


def inv(p):
    return tuple(p.index(i) for i in range(len(p)))


def transport_group(F,sites):
    base=sites[0]
    identity=tuple(range(len(F[base,sites[1]])))
    generators={compose(F[k,base],compose(F[j,k],F[base,j]))
                for j,k in combinations(sites[1:],2)}
    group={identity}
    todo=[identity]
    while todo:
        x=todo.pop()
        for g in generators:
            v=compose(g,x)
            if v not in group:
                group.add(v)
                todo.append(v)
    return group


def orbits_on_pairs(group):
    n=len(next(iter(group)))
    return {frozenset((g[i],g[j]) for g in group) for i in range(n) for j in range(n)}


def hs_controls():
    source=Path(__file__).resolve().parents[1]/"moore57_gewirtz_exact_cover_20261124"/"moore-paired-branches.py"
    library=runpy.run_path(str(source))
    graph=library["hs"]()
    leaves,F=library["gauge"](graph,min(graph))
    labels=tuple(range(7))
    identity=tuple(range(6))
    profile=Counter()
    for size in (4,5,6,7):
        for sites in combinations(labels,size):
            G=transport_group(F,sites)
            profile[size,len(G),len(orbits_on_pairs(G))]+=1
    check(profile=={(4,6,6):35,(5,24,3):21,(6,120,2):7,(7,720,2):1},
          "retained rooted transport statistics")
    for u in labels:
        remaining=[x for x in labels if x!=u]
        for i,j in combinations(remaining,2):
            for x in range(6):
                known={F[i,j][x]}|{F[k,j][F[i,k][x]] for k in remaining if k not in (i,j)}
                check(set(range(6))-known=={F[u,j][F[i,u][x]]},"one missing word")
    for u,v in combinations(labels,2):
        sites=[i for i in labels if i not in (u,v)]
        mate={}
        for i in sites:
            A=F[u,i]
            B=compose(F[v,i],F[u,v])
            mate[i]=compose(B,inv(A))
            check(compose(mate[i],mate[i])==identity and
                  all(a!=b for a,b in enumerate(mate[i])),"two-deletion pairing")
        for i,j in combinations(sites,2):
            check(compose(F[i,j],mate[i])==compose(mate[j],F[i,j]),"matching intertwining")
    for key,count in sorted(profile.items()):
        print("HS retained/order/orbitals",key,"panels",count)


def sector_options():
    feasible=[]
    exceptional=[]
    for k in range(1,55):
        for t in range(-2,3):
            c,d=k+27*t,k-28*t
            if not (0<=c<=55 and 0<=d<=55):
                continue
            a=Fraction(142*k-16*t,5)
            b=Fraction(123*k+21*t,5)
            if a.denominator!=1 or b.denominator!=1:
                continue
            check(a+b+c+d==55*k and 7*a-8*b-2*d==0 and
                  49*a+64*b+4*d==55*54*k,"sector spectrum")
            (exceptional if t else feasible).append((k,t))
    check(feasible==[(k,0) for k in range(5,55,5)] and exceptional==[(27,-1),(28,1)],
          "degree-57 exceptional dimensions")
    f=56
    moved_to_neighbor=112
    check((7*f+50-moved_to_neighbor)//15==22 and 55-1==54,
          "fixed-star projector contradiction")
    check(8*7**2*(56-7)==19208 and 19208+49**2==21609,"eight-branch square norm")
    for N in range(23,50):
        check(Fraction((49*(N-8))**2,N)>21609,"quartic budget")
    print("57 exceptional sector candidates",exceptional,
          "fixed-star ranks 22 vs 54; half-split minimum 735²/23 > 21609")


if __name__=="__main__":
    hs_controls()
    sector_options()

"""Replay the three frozen branch stars and the area-840 arithmetic."""
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt
from collections import Counter
from pathlib import Path
import json

N, b = 56, 28
S = set(range(N))
K = sorted(S - {0,b})
g = dict(zip(K, [40,31,1,3,35,52,20,15,44,6,34,43,30,18,7,32,25,49,54,24,5,27,47,26,37,9,48,45,17,23,53,36,4,11,41,55,19,51,46,10,29,38,22,50,13,33,39,16,2,42,12,8,14,21]))
TRADES = [(15,23,8,8), (5,54,-7,7), (17,47,-26,2), (11,43,-24,4), (14,35,21,7)]

def chart(trades=None):
    if trades is None: trades=[(*t,1) for t in TRADES]
    F = [[(x+k)%N for x in range(N)] for k in range(N)]
    G = {k:[(x+g[k])%N for x in range(N)] for k in K}
    for a,c,d,h,j in trades:
        assert (c-a-d)%N==0 and h>1 and gcd(N,d,g[c]-g[a])==h
        for u in range(N):
            if u%h>=j:continue
            F[a][u],F[c][u] = F[c][u],F[a][u]
        for x in range(N):
            if (x+g[a])%h<j:
                G[a][x],G[c][x] = G[c][x],G[a][x]
    return F,G

def panel(F,G,fourth=None):
    A = [set() for _ in range(1+57*57)]
    def leaf(k,x): return 58+k*N+x
    def join(u,v):
        assert u!=v and v not in A[u]
        A[u].add(v); A[v].add(u)
    for k in range(57):
        join(0,1+k)
        for x in range(N): join(1+k,leaf(k,x))
    for x in range(N):
        for k in S: join(leaf(56,x),leaf(k,x))
        for k in S-{0}: join(leaf(k,x),leaf(0,F[k][x]))
        for k in K: join(leaf(b,x),leaf(k,G[k][x]))
    if fourth:
        c,x,selected = fourth
        for k,u in selected: join(leaf(c,x),leaf(k,u))
    for u in range(len(A)):
        seen=A[u].copy()
        for v in A[u]:
            for w in A[v]-{u}:
                assert w not in seen, (u,v,w)
                seen.add(w)
    return Counter(map(len,A))

def carry_sets(c):
    out={0}
    mu=Fraction(0)
    for a,k,d,h in TRADES:
        D=(-d,0,d)
        if c==a: D=(-d,0); mu=-Fraction(d,h)
        if c==k: D=(0,d); mu=Fraction(d,h)
        out={s+t for s,t in product(out,D)}
    return {v for v in out if (v-c+28)%N==0},mu

def check():
    F,G=chart()
    assert {g[k] for k in K} == {(g[k]+k)%N for k in K} == S-{0,b}
    for x in S:
        assert {F[k][x] for k in S}==S
        assert {G[k][x] for k in K} == {F[k][G[k][x]] for k in K} == S-{x,F[b][x]}
    for col in F+list(G.values()): assert set(col)==S
    # The actual integer carry is identically zero for the completed branch, not just modulo 56.
    E=[[0]*N for _ in range(N)]
    for a,c,d,h in TRADES:
        for u in range(0,N,h): E[a][u],E[c][u]=d,-d
    assert all(sum(E[k][G[k][x]] for k in K)==0 for x in S)
    assert all(min(L)<=mu<=max(L) for c in S-{0} for L,mu in [carry_sets(c)])
    # Primitivity with respect to the two-star subgroup.
    assert F[1]==[(x+1)%N for x in range(N)]
    for h in (2,4,7,8,14,28):
        assert any(any(len({F[k][u]%h for u in range(r,N,h)})>1
                       for r in range(h)) for k in (15,5))
    assert panel(F,G)=={57:226,4:3024}
    print('3,250 vertices; 12,489 edges; 165 interfaces; 56 compatible full neighborhoods')
    print('S_56 based transport; all 55 branchwise residue/mean relaxations pass')

def wide():
    here=Path(__file__).resolve().parent
    T,B=json.loads((here/'wide.json').read_text())
    D=json.loads((here/'fourth_duals.json').read_text())
    assert len({k for a,c,d,h,j in T for k in [a,c]})==2*len(T)
    assert all(a in K and c in K for a,c,d,h,j in T)
    F,G=chart(T)
    for x in S:
        assert {F[k][x] for k in S}==S
        assert {G[k][x] for k in K} == {F[k][G[k][x]] for k in K} == S-{x,F[b][x]}
    for col in F+list(G.values()):assert set(col)==S
    assert F[1]==[(x+1)%N for x in range(N)]
    for h in (2,4,7,8,14,28):
        assert any(any(len({F[k][u]%h for u in range(r,N,h)})>1
                       for r in range(h)) for k in (15,5))
    assert panel(F,G)=={57:226,4:3024}
    def quota(k):
        u=[56*j//h if k!=a else 0 for a,c,d,h,j in T]
        v=[56*j//h if k!=c else 0 for a,c,d,h,j in T]
        return [a-c for a,c in zip(u,v)],[min(a,56-c) for a,c in zip(u,v)]
    assert len(B)==55
    for k,bag in enumerate(B,1):
        mean,cap=quota(k)
        assert sum(m for t,m in bag)==56
        assert all(isinstance(m,int) and m>0 and len(t)==len(T) and
                   all(v in (-1,0,1) for v in t) and
                   (sum(v*d for v,(a,c,d,h,j) in zip(t,T))-k+28)%56==0
                   for t,m in bag)
        for i in range(len(T)):
            assert sum(m*t[i] for t,m in bag)==mean[i]
            assert sum(m*(t[i]>0) for t,m in bag)<=cap[i]
    # Group two-coordinate signatures by the residues required for a fourth branch.
    cells={}
    for t in product((-1,0,1),repeat=len(T)):
        f=sum(v*d for v,(a,c,d,h,j) in zip(t,T))
        e=sum(v*(g[a]-g[c]) for v,(a,c,d,h,j) in zip(t,T))
        cells.setdefault((f%56,e%56),[]).append(t)
    assert set(map(int,D))==set(K)
    for k in K:
        sig=[t for t in cells.get(((k-28)%56,(28-g[k])%56),[])
             if all(not ((k==a and v>0) or (k==c and v<0))
                    for v,(a,c,d,h,j) in zip(t,T))]
        z=D[str(k)]
        if z is None:
            assert not sig
            continue
        mean,cap=quota(k)
        a,c=z[:len(T)],z[len(T):]
        assert len(c)==len(T) and min(c)>=0
        for t in sig:
            assert sum(x*(56*v-m)+y*(56*(v>0)-l)
                       for x,y,v,m,l in zip(a,c,t,mean,cap))>0
    print('wide board: all 55 exact signed budgets pass; every fourth star ruled out on frozen board')

def square(x): return isqrt(x)**2==x

def neighbors(m):
    A, B = 3*m*m,3360*m*m
    out=set()
    for i in range(1,isqrt(B)+1):
        if B%i: continue
        j=B//i
        if (i+j)%2: continue
        u=(j-i)//2
        z=u*u-A
        if z>0 and square(u*u+2*B): out.add(z)
    return out

def area():
    triangles=[]
    for a in range(1,isqrt(1680)+1):
        if 1680%a==0:
            c=1680//a
            if square(a*a+c*c): triangles.append((a,c,isqrt(a*a+c*c)))
    assert triangles==[(15,112,113),(24,70,74),(40,42,58)]
    points=[]
    for a,c,d in triangles:
        X=Fraction(d*d,4)
        Y=Fraction(d*(c-a)*(c+a),8)
        assert Y*Y==X**3-840**2*X
        points.append((X,Y))
    # All three may use positive y.
    assert all(y==Fraction(147,2)*x-Fraction(121249,2)
               for x,y in points)
    def add(P,Q):
        x,y=P; z,w=Q
        t=(w-y)/(z-x) if z!=x else (3*x*x-840**2)/(2*y)
        v=t*t-x-z
        return v,t*(x-v)-y
    H=[(Fraction(x),Fraction(-14400)) for x in (960,-600,-360)]
    assert all(add(h,h)==p for h,p in zip(H,points))
    x,y=points[1]
    R=add(points[2],(x,-y))
    assert R==(Fraction(16433**2,264**2),Fraction(14543*16433*18127,264**3))
    old=neighbors(1)
    assert old=={9406,2113,1}
    assert all(neighbors(m)=={m*m*z for z in old} for m in range(1,132))
    assert neighbors(132)-{132**2*z for z in old}=={211446577}
    assert (14543,16433,18127)==tuple(isqrt(211446577+a*132**2) for a in (3,3363,6723))
    print('area 840; first new integral common neighbor at square scale 132^2')

if __name__=='__main__':
    check()
    wide()
    area()

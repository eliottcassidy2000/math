from itertools import combinations, combinations_with_replacement
from math import isqrt
from collections import deque
import json, sys


def prime(n):
    return n>1 and all(n%j for j in range(2,isqrt(n)+1))


def edge(x,y):
    return tuple(sorted((x,y)))


def path_edges(P):
    return {edge(x,y) for x,y in zip(P,P[1:])}


def distances(V,E,u):
    A={v:set() for v in V}
    for a,b in E: A[a].add(b);A[b].add(a)
    D={u:0}
    Q=deque([u])
    while Q:
        a=Q.popleft()
        for b in A[a]:
            if b not in D:
                D[b]=D[a]+1;Q.append(b)
    return D


def verify_cut(V,B,M):
    V=sorted(V)
    D=distances(V,B,V[0])
    assert len(D)==len(V) and all((D[x]^D[y])&1 for x,y in B)
    assert all(not (D[x]^D[y])&1 for x,y in M)
    ps=[(V.index(i),V.index(j)) for i,j in B|M]
    assert max(sum(((m>>x)^(m>>y))&1 for x,y in ps)
               for m in range(1<<(len(V)-1)))==len(B)


def main():
    P=[p for p in range(2,102) if prime(p)]
    assert len(P)==26 and P[-2:]==[97,101]
    F=lambda Q:{(a,b) for a,b in combinations(Q,2) if isqrt(a+b)**2==a+b}
    E=F(P[:25]);assert len(E)==24 and len(distances(P[:25],E,2))==22
    assert F(P)-E=={(43,101)}
    assert [(a,b) for a,b in combinations(P[:25],2) if a+b==99]==[(2,97)]
    assert sorted(p for p in P[:25] if edge(2,p) in E)==[7,23,47,79]
    assert distances(P[:25],E,2)[97]==2
    C=[2,23,13,3,97,47,2]
    tails=[(47,53,11),(2,79),(2,7,29,71),(23,),(47,17,83),(23,41,59)]
    B=path_edges(C)|set.union(*(path_edges(t) for t in tails))
    V=set(C)|set.union(*(set(t) for t in tails))
    M={edge(tails[i][-1],tails[i+1][-1]) for i in (0,2,4)}
    assert M=={(11,79),(23,71),(59,83)}
    assert len(V)==16 and len(B)==16 and B<=E
    for R in (B,E):
        ds=[distances(P[:25],R,x)[y] for x,y in sorted(M)]
        assert ds==[4,4,6]
    verify_cut(V,B,M)
    assert not any(all((u,v) in E|M for u,v in combinations(t,2)) for t in combinations(P[:25],3))
    L=[83,17,47,2,23,41,59]
    assert [isqrt(u+v) for u,v in zip(L,L[1:])]==[10,8,7,5,8,10]
    # Minimal 14-vertex gamma=99 construction, with two tied central routes.
    m=4; C=list(range(m))+[0]
    D=path_edges(C); M0=set()
    for u,v,p,q in [(0,1,1,2),(1,2,1,2),(0,2,2,2)]:
        for _ in range(p):D.add(edge(u,m));u=m;m+=1
        for _ in range(q):D.add(edge(v,m));v=m;m+=1
        M0.add(edge(u,v))
    assert m==14 and sorted(distances(range(m),D,x)[y] for x,y in M0)==[4,4,6]
    verify_cut(set(range(m)),D,M0)
    triples=[(a,b,c) for a,b,c in combinations_with_replacement(range(1,10,2),3) if a*a+b*b+c*c==99]
    assert triples==[(1,7,7),(3,3,9),(5,5,7)]
    aok=[]
    for a in range(5,1001,2):
        b=a+2
        p,q,r=a*a-2,b*b-2,2*a*a+b*b-2
        assert q+r==(a+b)**2 and p+r==(2*a+1)**2-1
        if all(map(prime,(p,q,r))): aok.append(a)
    assert aok==[5,27,69,119,231,237,335,357]
    if '--json' in sys.argv:
        print(json.dumps({'primes':P[:25],'crossing':sorted(E),'defects':sorted(M),
                          'support':sorted(V),'support_crossing':sorted(B),'shifts':aok}))
    else:
        print('Gamma=99 on the augmented prime graph, with a 16-prime optimum certificate; minimum-order 14 control and eight prime motifs verified.')


if __name__=='__main__': main()

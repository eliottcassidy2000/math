from collections import Counter
from itertools import combinations, product
from math import comb
from random import Random
import json, sys


def cyclic5():
    return [[(j-i)%5 in (1,2) for j in range(5)] for i in range(5)]


def tprod(A,B):
    m,n=len(A),len(B)
    return [[B[u%n][v%n] if u//n==v//n else A[u//n][v//n]
             for v in range(m*n)] for u in range(m*n)]


def shore_order(T,S,start):
    order=[start]
    while len(order)<5:
        x,y=[v for v in S if T[order[-1]][v]]
        order.append(y if T[y][x] else x)
    assert len(set(order))==5
    return order


def graph(V,edge):
    return [set(j for j,y in enumerate(V) if i!=j and edge(x,y))
            for i,x in enumerate(V)]


def petersen(T):
    S=shore_order(T,range(5),0)
    coord={v:i for i,v in enumerate(S)}
    V=list(product(range(2),range(5)))
    return graph(V,lambda u,v: ((coord[v[1]]-coord[u[1]])%5 in
        (u[0]+1,4-u[0])) if u[0]==v[0] else u[1]==v[1])


def shores(T,marked):
    deg=[sum(r) for r in T]
    if marked:
        P=[i for i,d in enumerate(deg) if d in (6,7)]
        Q=[i for i,d in enumerate(deg) if d in (2,3)]
        a,b=deg.index(6),deg.index(3)
    else:
        P=[i for i,d in enumerate(deg) if d==7]
        Q=[i for i,d in enumerate(deg) if d==2]
        a,b=P[0],Q[0]
    return shore_order(T,P,a),shore_order(T,Q,b)


def hos(T,marked):
    A,B=shores(T,marked)
    # Index by the ten actual supplied address labels and the five site slots.
    info={v:(s,i) for s,S in enumerate((A,B)) for i,v in enumerate(S)}
    V=list(product(range(10),range(5)))
    def edge(u,v):
        a,i=info[u[0]]
        b,j=info[v[0]]
        x,y=u[1],v[1]
        if a==b: return i==j and (y-x)%5 in (a+1,4-a)
        return ((y-x if a==0 else x-y)-i*j)%5==0
    return graph(V,edge)


def verify_moore(G,d):
    assert len(G)==d*d+1
    assert all(len(S)==d for S in G)
    assert all((i in G[j])+len(G[i]&G[j])==1 for i,j in combinations(range(len(G)),2))


def decode50(T):
    S=[set(j for j,x in enumerate(r) if x) for r in T]
    left=set(range(50)); groups=[]
    while left:
        u=min(left)
        Z={v for v in left if len(S[u]^S[v])<=10}
        assert len(Z)==10
        groups.append(sorted(Z));left-=Z
    owner={}; M={}
    for k,G in enumerate(groups):
        A,B=shores([[T[u][v] for v in G] for u in G],True)
        for s,L in enumerate([A,B]):
            for i,w in enumerate(L):
                M[G[w]]=(s,i)
                owner[G[w]]=k
    def value(i,j):
        if i==j:return 2
        if owner[i]!=owner[j]:return 1
        s,x=M[i];t,y=M[j]
        edge=(y-x)%5 in (s+1,4-s) if s==t else x==y
        return 5*edge
    return [[value(i,j) for j in range(50)] for i in range(50)]


def covers(T):
    """Indexed by number of nonempty ordered path blocks, including zero."""
    n=len(T); D=[[None]*n for _ in range(1<<n)]
    for j in range(n):D[1<<j][j]=[1]+[0]*(n-1)
    for s in range(1,1<<n):
        for v in range(n):
            if not ((s>>v)&1) or s==(1<<v):continue
            a=[0]*n
            for u in range(n):
                e=D[s^(1<<v)][u]
                if e is None:continue
                shift=0 if T[u][v] else 1
                for k,b in enumerate(e[:n-shift]):a[k+shift]+=b
            D[s][v]=a
    desc=[sum(T[k] for T in D[-1]) for k in range(n)]
    return [0]+[sum(desc[b]*comb(n-1-b,k-1-b) for b in range(k)) for k in range(1,n+1)]


def run_count(S,V):
    p=covers(V); n=len(V); m=len(S); base=n+1
    totals=[[0]*m for _ in range(base**m)]
    pw=[base**i for i in range(m)]
    result=0
    for f in range(1,base**m):
        count=[f//j%base for j in pw]
        row=totals[f]
        for j,c in enumerate(count):
            if c:
                prev=f-pw[j]
                row[j]=sum(totals[prev][i] for i in range(m) if S[i][j]) if prev else 1
        if min(count):
            weight=1
            for c in count:weight*=p[c]
            result+=sum(row)*weight
    return result


def main():
    S=cyclic5(); L=[[False,True],[False,False]]
    U=tprod(L,S); W=[r[:] for r in U]
    W[0][5],W[5][0]=False,True
    Z=tprod(S,W)
    if '--hosts' in sys.argv:
        print(json.dumps(dict(seed5=S,product10=U,anchored10=W,product50=Z)))
        return
    verify_moore(petersen(S),3)
    verify_moore(hos(U,False),7)
    g=hos(W,True)
    verify_moore(g,7)
    V=list(product(range(2),range(5),range(5)))
    idx={v:i for i,v in enumerate(V)}
    A=[idx[(s,(i+1)%5,x) if s==0 else (s,i,(x+i)%5)] for s,i,x in V]
    B=[idx[(s,i,(x-i)%5) if s==0 else (s,(i+1)%5,x)] for s,i,x in V]
    z=[idx[(s,i,(x+1)%5)] for s,i,x in V]
    for f in (A,B,z):
        assert all({f[v] for v in g[u]}==g[f[u]] for u in range(50))
        assert all(f[f[f[f[f[u]]]]]==u for u in range(50))
    assert all(A[B[u]]==z[B[A[u]]] and A[B[u]]!=B[A[u]] for u in range(50))

    assert all(sum(v//5 in (i,i+5) for v in g[u])==3
               for i in range(5) for u in list(range(5*i,5*i+5))+list(range(5*(i+5),5*(i+6))))
    B=decode50(Z)
    assert all(sum(r)==57 for r in B)
    assert all(sum(B[i][k]*B[k][j] for k in range(50))+B[i][j]==65+56*(i==j)
               for i,j in product(range(50),repeat=2))
    p=list(range(50)); Random(57).shuffle(p)
    assert decode50([[Z[i][j] for j in p] for i in p])==[[B[i][j] for j in p] for i in p]
    assert tuple(covers(T)[1] for T in (S,U,W))==(15,225,657)
    print('H seed5:',covers(S)[1],'H product10:',covers(U)[1],'H anchored10:',covers(W)[1])
    H=run_count(S,W)
    assert H==97975603102362163946379924016192022296687096720305
    print('H product50:',H)
    print('H with same anchored factor and transitive outer:',covers(W)[1]**5)
    print('Ordered-cover coefficients anchored10:',covers(W)[1:])


if __name__=='__main__': main()

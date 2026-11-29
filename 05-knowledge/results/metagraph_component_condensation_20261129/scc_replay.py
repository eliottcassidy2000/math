from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, prod
from sys import argv

@cache
def sites(n):
    return tuple((i,j) for i,j in combinations(range(n),2) if j-i>1)

def reflection(n, u):
    es=sites(n); ix={e:j for j,e in enumerate(es)}
    return sum(1<<ix[n-1-b,n-1-a] for j,(a,b) in enumerate(es) if u>>j&1)

def cuts(n,u):
    used=0
    for k,(a,b) in enumerate(sites(n)):
        if u>>k&1: used |= ((1<<b)-1)^((1<<a)-1)
    return tuple(i+1 for i in range(n-1) if not (used>>i&1))

@cache
def unpack(n,u):
    adj=[sum(1<<j for j in range(i+1,n)) for i in range(n)]
    for k,(i,j) in enumerate(sites(n)):
        if u>>k&1: adj[i]^=1<<j;adj[j]|=1<<i
    return tuple(adj)

@cache
def routes(adj, vertices, start=-1, end=-1):
    if not vertices:return int(start==end==-1)
    if start==-1:
        return sum(routes(adj,vertices,i,end) for i in range(len(adj)) if vertices>>i&1)
    other=vertices^(1<<start)
    if not other:return int(end in (-1,start))
    allowed=adj[start]&other
    return sum(routes(adj,other,i,end) for i in range(len(adj)) if allowed>>i&1)

def all_cycles(n,u):
    adj=unpack(n,u)
    return sum(routes(adj, (1<<n)-1, 0, j) for j in range(1,n) if adj[j]&1)

def factor(n,u,c):
    s=unpack(n,u)
    points=(0,)+c+(n,)
    parts=[((1<<b)-(1<<a),a,b-1) for a,b in zip(points,points[1:])]
    left,_,last=parts[0];right,first,_=parts[-1]
    E=routes(s,left,end=last);S=routes(s,right,start=first)
    mid=[]
    for whole,head,tail in parts[1:-1]:
        middle=whole & ~(1<<head | 1<<tail)
        count=0;sub=middle
        while True:
            count+=routes(s,whole^sub,head,tail)*routes(s,sub)
            if not sub:break
            sub=(sub-1)&middle
        mid.append(count)
    return (E,*mid,S)

def counts(nmax):
    A=[1]+[2**((n-1)*(n-2)//2) for n in range(1,nmax+1)]
    F=[1]+[2**((n-1)**2//4) for n in range(1,nmax+1)]
    strong=[0]*(nmax+1); palstrong=strong.copy()
    for n in range(1,nmax+1):
        strong[n]=A[n]-sum(strong[j]*A[n-j] for j in range(1,n))
        palstrong[n]=F[n]-(A[n//2] if n%2==0 else 0)-sum(
            A[j]*palstrong[n-2*j] for j in range(1,(n-1)//2+1))
    return A,F,strong,palstrong

def run(nmax):
    A,F,S,U=counts(nmax)
    for n in range(3,nmax+1):
        edges=sites(n); exp=len(edges)
        blocks=Counter(); pals=Counter(); products=Counter()
        # Enumerate reducible words only; take the union of subcubes for each cut.
        tilings=set()
        for c in range(1,n):
            allowed=[1<<i for i,(a,b) in enumerate(edges) if b<c or a>=c]
            sub=[0]
            for bit in allowed:sub.extend([m|bit for m in sub])
            tilings.update(sub)
        for u in sorted(tilings):
            c=cuts(n,u)
            assert c
            v=u^(A[n]-1)
            assert not cuts(n,v)
            lengths=tuple(b-a for a,b in zip((0,)+c,c+(n,)))
            blocks[lengths]+=1
            if u==reflection(n,u):pals[lengths]+=1
            if n<=7:
                local=factor(n,v,c)
                h=prod(local)
                assert h==all_cycles(n,v)
                if u<=reflection(n,u):products[lengths if lengths<=lengths[::-1] else lengths[::-1],h]+=1
                routes.cache_clear(); unpack.cache_clear()
        D=A[n]-S[n];P=F[n]-U[n]
        assert (len(tilings),sum(pals.values()))==(D,P)
        assert all(blocks[c]==prod(S[k] for k in c) for c in blocks)
        for c,k in blocks.items():
            val=(prod(S[x] for x in c[:len(c)//2])*(U[c[len(c)//2]] if len(c)%2 else 1)
                 if c==c[::-1] else 0)
            assert pals[c]==val
        print(n,'tilings, reflected, strong, strong reflected:',A[n],F[n],S[n],U[n],
              'boundary blue/black',P,(D-P)//2,'core blue/black',F[n]//2-P,(A[n]-F[n])//4-(D-P)//2)
        if n==5:
            print('n=5 boundary shapes by partner cycle count:',sorted(products.items()))
        if n<=7:
            print('boundary lines by partner cycle counts:',sorted(Counter(
                {h:sum(cnt for (c,h0),cnt in products.items() if h0==h)
                 for c,h in products}).items()))
if __name__=='__main__':
    run(int(argv[1]) if len(argv)>1 else 8)

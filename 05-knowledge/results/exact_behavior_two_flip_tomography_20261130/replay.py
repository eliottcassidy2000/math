from itertools import combinations,permutations
from collections import Counter
from math import factorial

def value(n,b):
    E=list(combinations(range(n),2))
    A={(v,u) if b>>i&1 else (u,v) for i,(u,v) in enumerate(E)}
    return sum(all((u,v) in A for u,v in zip(w,w[1:])) for w in permutations(range(n)))

def walsh(a):
    f=a[:];p=1
    while p<len(f):
        for i in range(0,len(f),p*2):
            for j in range(i,i+p):
                x,y=f[j],f[j+p]
                f[j]=x+y;f[j+p]=x-y
        p*=2
    return f

def degree_class(F,n):
    D=[set() for _ in range(n)]
    for u,v in F:D[u].add(v);D[v].add(u)
    seen=set();sign=1;r=0
    if max(map(len,D))>2:return 0,0
    for u in range(n):
        if u in seen or len(D[u])!=1:continue
        seen.add(u);v=u;l=0
        while (s:=D[v]-seen):
            w=next(iter(s));seen.add(w);l+=1
            sign*=1 if v<w else -1
            v=w
        if l%2:return 0,0
        r+=1
    if any(D[u] and u not in seen for u in range(n)):return 0,0
    return sign,r

def main():
    census=0;coeff=0
    for n in range(3,6):
        E=list(combinations(range(n),2));N=1<<len(E)
        a=[value(n,b) for b in range(N)]
        for i,j in combinations(range(len(E)),2):
            e,f=E[i],E[j];V=set(e)|set(f)
            if len(V)!=3:continue
            v=next(x for x in e if x in f)
            u=next(x for x in e if x!=v)
            w=next(x for x in f if x!=v)
            rest=[x for x in range(n) if x not in V]
            ix=[E.index(z) for z in combinations(rest,2)]
            for b in range(N):
                d=a[b]-a[b^(1<<i)]-a[b^(1<<j)]+a[b^(1<<i)^(1<<j)]
                s=(1 if ((b>>i)^(b>>j))&1==0 else -1)
                s*=(1 if u<v else -1)*(1 if v<w else -1)
                r=sum(((b>>e)&1)<<k for k,e in enumerate(ix))
                assert d*s>=2*value(n-3,r)
                census+=1
        for x,y in enumerate(walsh(a)):
            F=[e for i,e in enumerate(E) if x>>i&1]
            sig,r=degree_class(F,n)
            assert y*2**(n-1)==(sig*N*2**r*factorial(n-len(F)) if sig else 0)
            coeff+=1
        if n==4:
            order=lambda b:(a[b],*(a[b^(1<<i)] for i in range(len(E))))
            assert order(2)==order(9)==(3,1,1,5,1,5,5)
            assert (a[2^5],a[9^5])==(1,5)
    print('Incident-pair sign and margin checks:',census)
    print('Raw tournament Walsh coefficients checked:',coeff)
    print('One-flip collision: 4-vertex masks 2 and 9; two flips separate them.')
if __name__=='__main__':main()

"""Replay the canonical digit quotient and tournament cut-cycle test."""
from itertools import combinations, product
from math import gcd

def digit(x,m,M,v,p):
    x %= m*M*v
    return x%m, x//(m*M), x//m%M%p

count=0
for m,M,v,p in product(range(1,5),range(1,10),range(1,5),(2,3,5,7)):
    q=m*M*v
    seen={}
    g=q
    for x in range(q):
        d=digit(x,m,M,v,p)
        if d in seen: g=gcd(g,x-seen[d])
        seen[d]=x
    assert g==(q if M<=p else gcd(q,m*p))
    count+=1

def check(n):
    es=list(combinations(range(n),2))
    star=[sum(1<<k for k,e in enumerate(es) if i in e) for i in range(n)]
    def delta(x):
        r=0
        for i in range(n):
            if x>>i&1: r^=star[i]
        return r
    def bdy(y):
        r=0
        for j,(u,v) in enumerate(es):
            if y>>j&1: r^=(1<<u)|(1<<v)
        return r
    def rooted(y,r):
        x=sum(1<<i for i in range(n) if (y&star[i]&star[r]).bit_count()%2) & ~(1<<r)
        return y^delta(x)
    for i in range(n):
        assert delta(bdy(star[i]))==(star[i] if n%2 else 0)
    ys=range(1<<len(es)) if n<=5 else [0]+[1<<j for j in range(len(es))]
    c=0
    for y in ys:
        for r in range(n):
            z=rooted(y,r)
            assert not z&star[r]
            for s in range(n):
                assert rooted(z,s)==rooted(y,s)
            c+=1
    return c

print(count, "canonical digit hulls;", sum(check(n) for n in range(3,11)), "rooted checks")

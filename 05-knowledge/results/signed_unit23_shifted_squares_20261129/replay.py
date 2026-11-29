#!/usr/bin/env python3
from collections import Counter
from fractions import Fraction
from math import isqrt

def f(u):
    return u*u*(1-u)

def h(a,b,p):
    return (pow(2,a+b+2,p)+3*pow(2,a,p)+pow(2,b,p)-1)%p

def isprime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))

def vp(a,p):
    v=0
    while a%p==0:
        v+=1
        a//=p
    return v

def main():
    pts=[(u,f(u)%23) for u in range(23) if f(u)%23 in (1,22)]
    assert pts==[(15,1),(16,1),(17,22)]
    lift={u:[u+23*b for b in range(23) if (f(u+23*b)-e)%529==0]
          for u,e in [(15,1),(16,1),(17,-1)]}
    assert all(len(lift[u])==1 for u in (15,17)) and lift[16]==[]
    print('signed cubic window and literal unit lifts:',pts,lift)
    assert [vp(v,23) for v in (2**11-1,9**11-4**11)]==[1,2]
    print('23-adic precision of 2 and 9/4: 1, 2')
    for p in range(5,1000):
        if not isprime(p):continue
        win=[u for u in range(p) if all(f(u+i)%p in (1,p-1) for i in (-1,0,1))]
        assert win==([16] if p==23 else [])
        if p%12==11:
            Q={x*x%p for x in range(1,p)}
            S={(1+x)*(3+y)%p for x in Q for y in Q}
            assert S==set(range(1,p))
    freq=Counter(h(a,b,23) for a in range(1,12) for b in range(1,12))
    assert set(freq)==set(range(23))-{4}
    for k in range(1,4):
        m=23**k
        for a in range(1,12):
            for b in range(1,12):
                vals={h(a,b+11*j,m) for j in range(23**(k-1))}
                assert len(vals)==23**(k-1) and all(v%23==h(a,b,23) for v in vals)
    print('H=23 rail residue frequencies:',[freq[t] for t in range(23)])
    for M,ans in [(23,7),(32,15),(36,15)]:
        val=lambda j:min(min(v*j%M,-v*j%M) for v in (15,16,17))
        k=max(map(val,range(M)))
        assert k==ans
        print('runner grid:',M,Fraction(k,M),[j for j in range(M) if val(j)==k])
    fs=[(a,b,(b*b+23)//(4*a)) for a in range(1,3)
        for b in range(-a,a+1) if (b*b+23)%(4*a)==0
        and (b*b+23)//(4*a)>=a and (abs(b)!=a or b>=0)]
    assert fs==[(1,1,6),(2,-1,3),(2,1,3)]
    print('reduced forms of discriminant -23:',fs)
if __name__=='__main__':
    main()

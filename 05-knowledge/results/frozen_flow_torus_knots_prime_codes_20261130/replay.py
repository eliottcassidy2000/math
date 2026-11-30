#!/usr/bin/env python3
from math import gcd
from collections import Counter
from sympy import Matrix, eye, kronecker_product, ZZ, factorint
from sympy.matrices.normalforms import smith_normal_form

def shift(n):
    C=Matrix.zeros(n-1)
    for i in range(n-2): C[i+1,i]=1
    for i in range(n-1): C[i,n-2]=-1
    return C

def data(p,q,m):
    g,h=gcd(p,m),gcd(q,m)
    return (g-1)*(h-1),[x for a,k in [(p//g,h-1),(q//h,g-1)] for x in [a]*k if x>1]

def primary(vals):
    return sorted((int(p),int(k)) for x in vals if x>1 for p,k in factorint(int(x)).items())

def binary_period(d,unoriented=False):
    n=1
    while pow(2,n,d)!=1 and not (unoriented and pow(2,n,d)==d-1):
        n+=1
    return n

def projected_code(n,p):
    Q={x*x%n for x in range(1,n)}
    A=[tuple(int((i-j)%n in Q) for j in range(n)) for i in range(n)]
    allowed={(0,)*n}
    for i in range(1,n):
        f=tuple((r[i]-r[0])%p for r in A)
        allowed={tuple((x+c*y)%p for x,y in zip(w,f)) for w in allowed for c in range(p)}
    full={tuple((x+c)%p for x in w) for w in allowed for c in range(p)}
    return len(allowed),len(full),Counter(sum(x!=0 for x in w)+(sum(w)%p!=0) for w in full)

def main():
    c=0
    for p in range(2,7):
        for q in range(p+1,10):
            if gcd(p,q)>1: continue
            T=kronecker_product(shift(p),shift(q))
            for m in range(1,14):
                D=smith_normal_form(T**m-eye(T.rows),domain=ZZ)
                vals=[abs(d) for d in D.diagonal()]
                r,t=data(p,q,m)
                assert vals.count(0)==r and primary(vals)==primary(t)
                c+=1
    print('general branched-cover Smith controls:',c)
    for p,q,m in [(2,3,2),(2,3,3),(2,7,6),(2,21,6),(2,63,2),(2,63,6),(5,8,6),(2,9,6),(2,11,6),(3,7,21),(2,11,5),(2,11,10),(2,11,11),(2,11,22)]:
        print('knot and turns, free rank and cyclic factors:',(p,q,m),data(p,q,m))
    print('d, binary full field degree, inverse-pair field degree:')
    for d in (3,7,9,11,21,23,63):
        print(d,binary_period(d),binary_period(d,True))
    profiles=[(7,2,8,16,{0:1,4:14,8:1}),
              (11,3,243,729,{0:1,6:264,9:440,12:24}),
              (23,2,2048,4096,{0:1,8:759,12:2576,16:759,24:1})]
    for n,p,image,extended,want in profiles:
        a,b,c=projected_code(n,p)
        assert (a,b,c)==(image,extended,want)
        print('knot width, characteristic, extended code weights:',n,p,sorted(c.items()))
    A=[min(i,11-i) for i in range(1,11)]
    assert sorted(set(A))==list(range(1,6))

if __name__=='__main__':
    main()

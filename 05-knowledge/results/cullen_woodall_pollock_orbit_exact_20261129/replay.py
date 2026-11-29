#!/usr/bin/env python3
from math import gcd,isqrt

def F(x):
    return (x**3-x)//6

def tsum(x,A,B,sign):
    return sum(F(a*x+sign*b) for a,b in zip(A,B))

def check_polynomial(A,B,M):
    assert sum(a**3 for a in A)==6*M
    assert sum(a*a*b for a,b in zip(A,B))==0
    assert sum(a*(3*b*b-1) for a,b in zip(A,B))==0
    assert sum(map(F,B))==1
    for x in range(3,80):
        for sign in (-1,1):
            assert tsum(x,A,B,sign)==M*x**3+sign

def mul(z,w,m):
    a,b=z; c,d=w
    return ((a*c-3*b*d)%m,(a*d+b*c)%m)

def zpow(z,e,m):
    h=(1,0)
    while e:
        if e%2: h=mul(h,z,m)
        z=mul(z,z,m)
        e//=2
    return h

def witness(t,X,m):
    d=(1+3*t*t)%m
    if gcd(d,m)!=1:return False
    d=pow(d,-1,m)
    z=((1-3*t*t)*d%m,2*t*d%m)
    return zpow(z,X//2,m)==(m-1,0)

def small_prime(q):
    return q>1 and all(q%d for d in range(2,isqrt(q)+1))

def main():
    A=[1,1,1,15];B=[2,-1,-1,0];M=563
    check_polynomial(A,B,M)
    n=M*3**3
    x=3<<(n//3)
    assert all(tsum(x,A,B,s)==(n<<n)+s for s in (-1,1))
    A=[3,13,701,703,20];B=[5,-5,0,0,2];M=115318542
    check_polynomial(A,B,M)
    for t in range(45,5000,50):
        n=M*t**3
        assert n%3==0
        x=t*pow(2,n//3,25)%25
        assert x==5
        for s in (-1,1):
            idx=[(a*x+s*b-1)%25 for a,b in zip(A,B)]
            assert sorted(idx[:4])==[4,9,14,19] and idx[4]%5!=4
    for n in (3,6,9):
        X=n<<n
        for p in (X-1,X+1):
            count=sum(witness(t,X,p) for t in range(p))
            assert count==(X//2 if small_prime(p) else 0)
            print('torus pass count:',n,p,count)
    n=141; X=n<<n; p=X+1
    t=next(t for t in range(100) if witness(t,X,p))
    print('C_141 torus seed:',t)
    n=5795; X=n<<n; p=X+1
    assert pow(3,X//2,p)==p-1
    assert X%5==0 and X%25!=0 and pow(11,X//5,p)==1
    print('C_5795: Proth seed 3; quintic residue-degree obstruction')

if __name__=='__main__':
    main()

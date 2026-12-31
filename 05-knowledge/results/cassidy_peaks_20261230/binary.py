"""Exact tail certificate, with a finite check of the integer peak table."""
from fractions import Fraction as F
from math import isqrt, gcd

def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))

def sign(n):
    return 1 if isqrt(16*n)%4 in (0,3) else -1

def g(n):
    return sum(1 if d%4==1 else -1 for d in range(1,n+1,2) if n%d==0)

def f(n):
    y=n
    w=1
    for p in range(2,n+1):
        if y%p:
            continue
        y//=p
        if p<=5 or p%4!=1 or y%p==0:
            return 0
        w*=2
        if y==1:
            break
    return w

def convolution_inverse(A):
    x=[0,1]
    for n in range(2,len(A)):
        x.append(-sum(A[d]*x[n//d] for d in range(2,n+1) if n%d==0))
    return x

def conv(a,b):
    return [0]+[sum(a[d]*b[n//d] for d in range(1,n+1) if n%d==0)
                for n in range(1,len(a))]

def table(j):
    D=j**11
    lo=max(1,(j**7+15)//16)
    end=2*D
    m0=end//lo
    ff=[0]+[f(n) for n in range(1,m0+1)]
    gg=[0]+[g(n) for n in range(1,m0+1)]
    c=conv(ff,convolution_inverse(gg))
    e=conv(gg,convolution_inverse(ff))
    def score(a,h):
        return sum(a[m]*sign(j*h*m) for m in range(D//h+1,end//h+1))
    aa={h:score(ff,h) for h in range(lo,end+1)}
    bb={h:score(gg,h) for h in range(lo,end+1)}
    mmax=max(aa,key=lambda h:aa[h]**4*h**3)
    count=0
    top=0
    for h in range(lo,end+1):
        assert aa[h]==sum(c[d]*bb[h*d] for d in range(1,end//h+1))
        assert bb[h]==sum(e[d]*aa[h*d] for d in range(1,end//h+1))
        terms=[(m,ff[m]*sign(j*h*m)) for m in range(D//h+1,end//h+1) if ff[m]]
        q=sum(x*y for m,x in terms for n,y in terms if gcd(m,n)==1)
        loss=aa[h]**2-q
        assert 10000*loss**2*h**3 <= 59**2*aa[mmax]**4*mmax**3
        top=max(top,q)
        count+=len(terms)**2
    print("j",j,"h range",lo,end,"tested ordered pairs",count,
          "maximizing h",mmax,"largest raw pair excess",top)

z=10**9
P=F(1)
for p in range(13,4096,4):
    if prime(p):
        r=F(2*z,isqrt(isqrt(p**3*z**4))-2*z)
        P*=1+r*r
tail=F(2,isqrt(4093))*(1-F(2,512))**-2
upper=P/(1-tail)-1
assert upper<F(59,100)
print("upper bound in millionths",-(-upper*10**6//1))
assert F(2*10**6,isqrt(isqrt(5**3*10**24))+1-2*10**6)>1
print("5 alone exceeds unit cost")
for j in (1,2):
    table(j)

"""Exact controls for the upper sieve on all two-matching heights."""
from fractions import Fraction as F
from itertools import product
from math import factorial, gcd, lcm, isqrt
from collections import Counter


def check(ok):
    if not ok:
        raise ArithmeticError("endpoint sieve check failed")


def params(r):
    i=r%2
    if r:
        for j in range(2-i):
            yield (96*r+11-j,160*r+19-j-i,135*r+14-3*i-6*j)
    yield (96*r+74,160*r+115,135*r+98-3*i)


def constants():
    x=14*F(314,100)**2/81
    y=1/sum(x**j/factorial(j) for j in range(10))
    check(1+2*y/(1-y**3)<F(137,100))
    check(F(137,100)**25<2**12)
    s=sum(F(1,a*b) for r in range(101) for a,b,c in params(r))+F(3,96*160*100)
    check(s<F(285,10**6))
    check(4*s*62*6/18<F(2356,10**5))
    check(4*s*62*6*7/108<F(2749,10**5))
    check(41*F(2356,10**5)<F(98,100))
    print("joint guard sum upper bound, rounded up to billionths", -(-s*10**9//1))


def reconstruction():
    for t in range(3,42,2):
        size=2+(3*t-1).bit_length()
        tags=Counter()
        for a,b in product(range(t),repeat=2):
            xs=[((a*pow(2,i,t)+b*pow(2,-i,t))+t//2)%t-t//2 for i in range(size)]
            ds=tuple(2*x-5*y+2*z for x,y,z in zip(xs,xs[1:],xs[2:]))
            check(all(d%t==0 for d in ds))
            check(sum(d*d for d in ds)<=81*sum(x*x for x in xs))
            tags[ds]+=1
        check(set(tags.values())=={gcd(t,3)})
    print("reconstruction up to odd order 41, including the threefold loss")


def weights(bound,skip):
    mu={1:1}
    phi={1:1}
    for p in range(2,bound+1):
        if gcd(p,skip)>1 or any(p%i==0 for i in range(2,isqrt(p)+1)):
            continue
        for d in list(mu):
            if d*p<=bound:
                mu[d*p]=-mu[d]
                phi[d*p]=(p-1)*phi[d]
    v=sum(F(1,phi[d]) for d in mu)
    lam={d:d*sum(F(mu[k//d]*mu[k],phi[k]) for k in mu if k%d==0)/v for d in mu}
    check(lam[1]==1 and all(abs(x)<=1 for x in lam.values()))
    check(sum(lam[d]*lam[e]/lcm(d,e) for d,e in product(mu,repeat=2))==1/v)
    check(v>=sum(F(1,m) for m in range(1,bound+1) if gcd(m,skip)==1))


def g(word):
    p,h=0,1
    for x in word:
        if not x:
            h+=p+(p&1)
        p=2*p+x
    return h


def census(limit):
    primes=bytearray([1])*(limit+1)
    primes[0:2]=bytes(2)
    for p in range(2,isqrt(limit)+1):
        if primes[p]:
            primes[p*p::p]=bytes((limit-p*p)//p+1)
    out=[set(),set()]
    heights=set()
    r=0
    while True:
        rows=list(params(r))
        if all(9*a*b>7*limit for a,b,c in rows):
            break
        for a,b,c in rows:
            left=tuple(map(int,bin(a)[2:]))
            right=tuple(1-int(x) for x in bin(b)[2:][::-1])
            n=0
            while 9*a*b*(1<<n)<=7*limit:
                for w in product(range(2),repeat=n):
                    word=left+w+right
                    val=g(word)
                    check(val>=a*b*(1<<n))
                    if n<=3:
                        check(val==1+sum((1<<(j-i-1))+(j-i==1)
                                         for i,x in enumerate(word) if x
                                         for j,y in enumerate(word) if j>i and not y))
                    for h in (9*val+c,9*val+c+2):
                        if h<=limit:
                            heights.add(h)
                            if primes[h]:
                                out[0].add(h)
                        if h%7==0 and h<=7*limit and primes[h//7]:
                            out[1].add(h//7)
                n+=1
        r+=1
    check({2758529,2758531,9926771,9926773,9871289,9871291}<=out[0])
    print('X, primes, distinct heights to X, prime and septuple supports, both',
          limit,sum(primes),len(heights),len(out[0]),len(out[1]),len(out[0]&out[1]))


if __name__=='__main__':
    constants()
    reconstruction()
    for s in (6,42):
        for n in (12,35,100):
            weights(n,s)
    census(10**7)

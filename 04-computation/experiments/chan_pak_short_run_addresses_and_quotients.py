"""Finite-exact controls for logarithmic width and quotient cost."""
from collections import Counter
from itertools import product
from math import gcd, factorial
from functools import lru_cache


def check(x):
    if not x:
        raise ArithmeticError("invalid residue calculation")


def count(w):
    p = 0
    h = 1
    for b in w:
        if not b:
            h += p+(p&1)
        p = 2*p+b
    return h


def direct(w):
    n = len(w)
    rows = [(1<<n)-(2<<i) + ((1-b)<<n) for i,b in enumerate(w)]
    rows.append(sum(b<<i for i,b in enumerate(w)))
    @lru_cache(None)
    def f(i,s):
        return 1 if not s else sum(f(j,s^(1<<j)) for j in range(n+1) if s&rows[i]&(1<<j))
    return sum(f(j,((2<<n)-1)^(1<<j)) for j in range(n+1))


def cutoff(t):
    return 3+((5*t).bit_length()-1)//2


def collision(t):
    m = cutoff(t)
    impulses = Counter()
    for a,b in product(range(t),repeat=2):
        tag = []
        for base in (0,2*m+1):
            def digit(i):
                return (a*pow(2,i,t)+b*pow(2,-i,t)+t//2)%t-t//2
            v = [digit(base+2*j) for j in range(m)]
            for j in range(m-2):
                z = 4*(v[j+2]+v[j])-17*v[j+1]
                check(z%t==0)
                tag.append(z//t)
        impulses[tuple(tag)] += 1
    check(set(impulses.values())=={gcd(t,3)})
    # Directly count all patterns on residues by convolution.
    d = {(0,0):1}
    choices = 1
    for k in range(3):
        for base in (0,2*m+1):
            for j in range(m):
                i=k*(4*m+2)+base+2*j
                a,b=pow(2,i,t),pow(2,-i,t)
                e=d.copy()
                for (x,y),z in d.items():
                    u=((x+a)%t,(y+b)%t)
                    e[u]=e.get(u,0)+z
                d=e
                choices*=2
    check(sum(d.values())==choices)
    if t>3:
        # A stronger small-modulus control with just three patterns.
        check((t*sum(z*z for z in d.values()))**16*t**7 <= choices**32)
    else:
        check(t*sum(z*z for z in d.values()) >= choices**2)
    return len(d)


def dyadic(a,x):
    k=(a+2)//3
    L=3*k+a+7
    w=[]
    for b,r,c in product(range(3),range(3),range(2)):
        row=[0]*L
        for i in range(k):
            s=3*(k-1-i)
            d=((x>>(3*i+b))&1)^c
            if not r:
                row[s]=d
            else:
                row[s+(d^(r-1))]=1
        if not r and not c:
            row[3*(k-1)+2+b]=1
        w+=row
    return w


def first_widths(m):
    # Exact image at fixed width. Retain the least integer prefix per state
    # as a witness. Later transitions depend only on the state.
    vals = {(1,1%m):1}
    want = m//gcd(2,m)
    for n in range(2,100):
        nxt = {}
        for (p,h),w in vals.items():
            for b in range(2-(p&1)):
                key = ((2*p+b)%(2*m),(h+(1-b)*(p+(p&1)))%m)
                nxt.setdefault(key,2*w+b)
        vals=nxt
        good={h:w for (p,h),w in vals.items() if not p&1}
        if len(good)==want:
            for h,w in good.items():
                check(w.bit_length()==n and not w&(w>>1) and not w&1)
                check(count(map(int,bin(w)[2:]))%m==h)
            return n
    raise ArithmeticError(m)


def run():
    for n in range(2,10):
        for mid in product(range(2),repeat=n-2):
            w=(1,)+mid+(0,)
            if any(i&j for i,j in zip(w,w[1:])):
                continue
            p=[i for i,d in enumerate(reversed(w)) if d]
            y=sum(1<<(i-1) for i in p)-sum(1<<(i-j-2) for i in p for j in p if i>j)
            check(1+2*y==direct(w)==count(w))
    for a in range(1,10):
        h=(count(dyadic(a,0))-1)//2
        for x in range(1<<a):
            v=dyadic(a,x)
            check(not any(i&j for i,j in zip(v,v[1:])))
            check(((count(v)-1)//2-h+x)%(1<<a)==0)
    print("moment support after three patterns",[(t,collision(t)) for t in range(3,40,2)])
    print("first covering widths",[(m,first_widths(m)) for m in (3,5,7,9,15,16,21,23,31,32,49,63,64,105,128)])
    # All bits of the six-site middle, sampling every 31st
    # target for k=4 through k=6 on the two outside words.
    for k in range(4,7):
        n = 2*k+6
        for p in range(1<<(n-2),1<<(n-1),31):
            x = (p << (2*k))//(1<<n) + (3<<k)
            from math import isqrt
            a = tuple(map(int,bin(isqrt(x))[2:]))
            check(len(a)==k and a[0])
            for mid in product(range(2),repeat=6):
                w = a+mid+tuple(1-z for z in reversed(a))
                check(p<=count(w)<=p+6*(1<<(n-k)))
    # Exact integer constants for the exponential estimate.
    check(400*90>57*625)
    check(sum(57**j*10**(10-j)*factorial(10)//factorial(j) for j in range(11))
          > 257*10**10*factorial(10))


if __name__=='__main__':
    run()

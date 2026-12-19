"""Certificates for the antiperiodic Thue-Morse carry criterion. Standard library."""
from fractions import Fraction as F
from itertools import product


def check(ok):
    if not ok:
        raise AssertionError


def mul(x, y):
    a,b,c,d = x
    e,f,g,h = y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def vertex(ts):
    u = 1,0,0,1
    for t in ts:
        u = mul(u, (0, 1, t, (t-1)/3))
    return u


def trace(ts):
    a,_,_,d = vertex(ts)
    return a+d


def vertices():
    box = (-F(1,2), F(1,4))
    for ts in product(box, repeat=3):
        a,b,c,d = vertex(ts)
        check(max(abs(a)+abs(b), abs(c)+abs(d)) <= F(1,2))
    for s in (7,9,11):
        lo = min(trace(ts) for ts in product(box,repeat=s))
        check(lo > -F(1,6))
        print('minimum vertex',s,lo)
    for s in (3,5):
        short = (-F(1,2),F(1,16)) if s == 3 else (-F(1,8), F(1,4))
        values = []
        for index in range(1,s):
            b = [(-F(1,32),F(1,16))] + [box]*(s-1)
            b[index] = short
            values.extend(trace(ts) for ts in product(*b))
        check(min(values) > -F(1,6))
        print('outside extremal patterns',s,min(values))
    for t in (F(0),F(1)):
        check(trace([t,F(1,4),F(1,4)]) == -F(1,6)-7*t/48)
        check(trace([t]+[-F(1,2)]*4) == -F(1,6)+17*t/48)


def corr(k,a):
    """Integer correlation, including the zero sites."""
    q = 1 << k
    a %= q+1
    if not a:
        return q
    u = 1,0,0,1
    for i in range(k):
        u = mul(u, (-1,-1,0,2) if ((a-1)>>i)&1 else (2,0,-1,-1))
    return u[1]+u[2]


def sign(r):
    return 0 if not r else 1-2*((r-1).bit_count() & 1)


def explicit(k):
    q = 1<<k
    p = q+1
    h = {pow(2,j,p) for j in range(2*k)}
    values = [corr(k,a) for a in range(p)]
    if k <= 10:
        for a in range(p):
            check(values[a] == sum(sign(x)*sign((x+a)%p) for x in range(p)))
    check(all(3*values[a] == 1-q for a in h))
    check(min(values[a] for a in range(1,p) if a not in h)*6 == -q-14)
    check(values[13]*6 == -q-14)
    print('width',k,'off-rotation minimum',values[13])


def half_orbit(n):
    k = 1<<n
    p = (1<<k)+1
    d = k-n-1
    l = 1<<(d-1)
    j = 1+(1<<(k//2))
    a = pow(3,l,p)*pow(j,-1,p)%p
    if n <= 4:
        check(3*corr(k,a) == 2-p)
    else:
        check(6*corr(k,a) >= -(p-1)-14)
    print('n, half-block correlation',n,corr(k,a))
    if n <= 4:
        # Direct doubling of the parity and the physical tripling permutation.
        image = [(3*r)%p for r in range(p)]
        bits = [sign(r)*sign(image[r]) for r in range(p)]
        for _ in range(d-1):
            bits = [u*bits[v] for u,v in zip(bits,image)]
            image = [image[v] for v in image]
        test = {bits[r]*sign(r)*sign((j*r)%p) for r in range(1,p)}
        check(len(test) == 1)
        check(all(bits[r] == sign(r)*sign((a*j*r)%p) for r in range(p)))


if __name__ == '__main__':
    vertices()
    for k in (8,10,12,14,16):
        explicit(k)
    for n in range(3,13):
        half_orbit(n)

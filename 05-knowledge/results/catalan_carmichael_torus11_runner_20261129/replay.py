#!/usr/bin/env python3
from itertools import combinations,product
from fractions import Fraction as Q
from math import gcd

def loneliness(V):
    candidate={Q(0),Q(1,2)}
    for v in V:
        candidate.update(Q(i,2*v) for i in range(v+1))
    for u,v in combinations(V,2):
        for m in (v-u,v+u):
            candidate.update(Q(i,m) for i in range(m//2+1))
    def d(t):
        return min(abs(v*t-round(v*t)) for v in V)
    z=max(map(d,candidate))
    return z,sorted(t for t in candidate if d(t)==z)

def torus_phase_kernel(m):
    return [(x,y) for x,y in product(range(m),repeat=2)
            if (2*x+7*y)%m==0 and (3*x+5*y)%m==0]

def phi(m):
    return sum(gcd(i,m)==1 for i in range(m))

def exponent(m):
    e=1
    while not all(pow(i,e,m)==1 for i in range(m) if gcd(i,m)==1):
        e+=1
    return e

def main():
    for V,m,t in [
            ((2,3,5,7),Q(1,4),Q(1,4)),
            ((2,3,8,9),Q(4,11),Q(2,11)),
            ((2,3,5,7,8,9),Q(2,11),Q(1,11))]:
        out=loneliness(V)
        assert out==(m,[t])
        print('speeds, margin, witness:',V,m,t)
    for m in (4,6,7,8,9,10,11,22,25,33):
        K=torus_phase_kernel(m)
        assert len(K)==gcd(m,11)
        assert set(K)=={((2*y)%m,y) for y in range(m) if 11*y%m==0}
    assert (phi(5),exponent(5))==(4,4)
    assert (phi(8),exponent(8))==(4,2)
    assert (phi(7),exponent(7))==(6,6)
    assert (phi(9),exponent(9))==(6,6)
    assert (phi(12),exponent(12))==(4,2)
    full=next(i for i in range(1,11) if pow(2,i,11)==1)
    unoriented=next(i for i in range(1,11) if pow(2,i,11) in (1,10))
    assert (unoriented,full)==(5,10)
    orbit=[min(r,11-r) for i in range(5) if (r:=pow(2,i,11))]
    assert orbit==[1,2,4,3,5]
    print('kernel first split over F_',2**full,'; inverse pairs over F_',2**unoriented)
    print('Frobenius cycle on the 5 inverse pairs:',orbit)

if __name__=='__main__':
    main()

"""Exact rational dual certificates. d is the number of removed edges at one site."""
from fractions import Fraction as F
from math import ceil, floor
from itertools import combinations_with_replacement

n = 53*56
target = n*5//2
pairs = list(combinations_with_replacement(range(5,53), 2))
# Successive intervals [1,100] through [2701,2800].
multipliers = [150,155,160,166,172,179,185,191,200,210,220,228,236,
               108,115,127,140,161,185,212,245,49,63,85,122,187,303,300]
print("lower_k upper_k ceil_1000V multiplier_numerator floor_1000margin")
for i, t in enumerate(multipliers):
    lo, hi = 100*i+1, 100*i+100
    # Use a fixed center over the entire interval.
    h = F(52*hi,n)
    V = 64*(1-F(lo,n))
    lam = F(t,10000)
    def cost(a,b):
        u = max(0, max(a,57-b)-h)
        v = max(0, max(b,57-a)-h)
        return (1-lam*u*u)/a+(1-lam*v*v)/b
    C = max(F(0),max(cost(a,b) for a,b in pairs))
    margin = lo*(1-lam*V)-target*C
    assert margin > 0, (lo,t,float(margin))
    print(lo,hi,ceil(V*1000),t,floor(margin*1000))
print("Verified",len(multipliers)*len(pairs),"endpoint cases")
# For k >= 2801, l=n-k>0 the ratio of boundary vertices to l exceeds 6.
ratio = (45*F(2801,n))**2/(64+52**2*F(n-2801,n))
assert ratio>6
print("Boundary ratio lower bound",ratio)

"""Exact inequalities for the fixed-incidence distance. Python 3 stdlib."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import floor

n = 53*56
target = 8159
pairs = [(a, b) for a, b in combinations_with_replacement(range(5, 53), 2)
         if b >= 6]
widths = [100]*26+[50]*3+[10]*5
numerators = [421,472,521,564,610,663,723,791,869,959,1174,1786,
              1055,1112,1205,1346,1517,1725,1977,2277,432,552,730,
              1009,1487,2405,2998,3181,2473,3516,2970,3292,3683,1738]
hi = 0
margins = []
for width, num in zip(widths, numerators):
    lo, hi = hi+1, hi+width
    h = F(52*hi,n)
    V = 64*(1-F(lo,n))
    lam = F(num,100000)
    def part(a, b):
        excess = max(0, max(a,57+(a==5)-b)-h)
        return (1-lam*excess**2)/a
    C = max(F(0),max(part(a,b)+part(b,a) for a,b in pairs))
    margin = lo*(1-lam*V)-target*C
    assert margin > 0, (lo,hi,num,margin)
    margins.append(margin)
assert hi==2800
print('Intervals',len(margins),'endpoint types',len(pairs),'cases',len(margins)*len(pairs))
print('Minimum dual margin',min(margins))
def boundary(u):
    return u*(F(105**2,205+4*u)-1)
def bound(u):
    return (30*(n-u)+3*boundary(u))/11
for u in (7,167):
    assert bound(u)>target
    print('Boundary endpoint',u,'lower bound',bound(u))
assert boundary(6)>45*6
assert 7200**2 > F(30*47488**2,4*395)
print('All inequalities verified')

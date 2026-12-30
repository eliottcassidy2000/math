"""Degree-six matching trade certificate. Integer operations and Fractions."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import ceil

n = 2968
target = 8399
pairs = [(a,b) for a,b in combinations_with_replacement(range(5,53),2)
         if b >= 6]
widths = [100]*26+[50]*3+[10]*3
numerators = [421,472,521,564,610,663,723,791,869,959,1174,1786,
              1055,1112,1205,1346,1517,1725,1977,2277,432,552,730,
              1009,1487,2405,2998,3181,2473,3516,2970,3292]
hi = 0
margins = []
for width, num in zip(widths,numerators):
    lo, hi = hi+1, hi+width
    h = F(52*hi,n)
    V = 64*(1-F(lo,n))
    lam = F(num,100000)
    def part(a,b):
        excess = max(0,max(a,57+(a==5)-b)-h)
        return (1-lam*excess**2)/a
    C = max(F(0),max(part(a,b)+part(b,a) for a,b in pairs))
    margin = lo*(1-lam*V)-target*C
    assert margin > 0, (lo,hi,num,margin)
    margins.append(margin)
assert hi==2780
print('Intervals',len(margins),'endpoint types',len(pairs),'cases',len(margins)*len(pairs))
print('Minimum dual margin',min(margins))

tested = 0
retained = 0
triples = 0
survivors = []
for u in range(n-hi):
    k = n-u
    boundary = ceil(u*(F(105**2,205+4*u)-1))
    for x in range(target//5+1):
        tested += 1
        y = k-x
        H = 2*target-6*k+x
        if H < 0 or 5*x > 6*y+H:
            continue
        Vn = 45*(x*(n-x)+4*u*k)
        if Vn > n*(6*y + 53*H):
            continue
        if 690*n*boundary > 115*n*(6*y+H-5*x) + 6*(n*(185*H+18*y)-3*Vn):
            continue
        retained += 1
        E10 = 10*max(0,5*x-6*y)
        if 2*x >= n:
            E10 = max(E10,50*(x-y)-1190-H)
        wn = max(24*n,52*(x+u))
        assert wn<40*n
        for z in range(H//35+1):
            triples += 1
            gap = Vn -90*u*k -n*(6*y+41*H-E10) + z*(35*(40*n-wn)-6*wn)
            if gap<=0 or gap*gap<=n*n*47488*z*(51+z):
                survivors.append((u,x,y,H,z))
                break
print('Support pairs tested',tested,'retained',retained,'large-degree triples',triples)
print('Survivors',len(survivors),survivors[:3])
assert not survivors

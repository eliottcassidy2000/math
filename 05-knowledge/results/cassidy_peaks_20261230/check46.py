"""Simultaneous matching trade certificate. Integer operations and Fractions."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import ceil

n = 2968
target = 8599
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

# The local inequality on Y. At h=0 the contribution vanishes.
for t in range(2,47):
    for h in range(1,47):
        for a in range(h+7):
            used = (6+h-a)*min(h,t) + min(max(a-6,0),t)
            assert 7*((t+6)*h-used) >= (t+5)*max(a,7*(a-6))
print('Local supply bound verified')

def clipped(x,y,u,H,g,b):
    # penalty is 42 times a lower bound on sum over h>0 of max(a/7, a-6).
    penalty = 5*max(0,6*b-g)
    if 2*x >= n:
        penalty = max(penalty,42*(5*(x-y)-119-H//10))
    for m in range(6,-1,-1):
        q = 52*(x+m*u)-6*n
        Wn = 64*(n*(x+m*m*u)-(x+m*u)**2)
        for t in range(2,min(46,(q-1)//n)+1):
            gap = 42*(t*y-(t+6)*H)+(t+5)*penalty
            if 2*n*t <= q:
                if gap*q*q > 42*n*t*Wn:
                    return True
            elif gap*4*(q-n*t) > 42*Wn:
                return True
    return False

counts = [0]*4
for u in range(188):
    k = n-u
    b = ceil(u*(F(105**2,205+4*u)-1))
    M = 52*u-n
    b2 = 0 if M<=0 else max(0,ceil(F(n*M*M,64*u*k+M*M))-u)
    for x in range(target//5+1):
        counts[0] += 1
        y = k-x
        H = 2*target-6*k+x  # upper bound
        g = 6*y+H-5*x
        if H<0 or g<0:
            continue
        counts[1] += 1
        if 6*(b-x)>g or 6*b2-min(x,b2)>7*H:
            continue
        counts[2] += 1
        if 45*(x*(n-x)+4*u*k)+n*(target-5*x)>n*(6*y+53*H):
            continue
        counts[3] += 1
        assert clipped(x,y,u,H,g,b), (x,y,u,H,b)
print('Pairs tested, after degree, boundary, cut',*counts)
print('None survives clipped demand at D <=',target)

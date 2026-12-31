"""Uniform angular placement for all charts of one fixed reference graph."""
from collections import Counter
from fractions import Fraction as F
from math import ceil, comb, factorial, perm

sizes = Counter(i*i+j*j+k*k for i in range(-8,9) for j in range(-8,9)
                for k in range(-8,9) if 0 < i*i+j*j+k*k <= 80)
n = sum(sizes.values())
charts = 3250*comb(57,4)
assert n == 2968 and charts == 1283782500
p = F(sum(a*a for a in sizes.values()),n*n)
# Each repeated site costs p^(-1/2), rounded up.
cost = F(6946,1000)
assert cost**2*p > 1
print("Same shell with replacement",p,"overlap cost at most",cost)

def local(d,good):
    if d < good:
        return 0
    cap = {5:(530,52,4),6:(1768,210,20)}[d][min(good,2)]
    return cap*factorial(d)*p**d*cost**(d-good)

def event(center,rows,limit):
    # For j labeled exceptions, each assigned to one of the chosen rows,
    # T[j] sums the resulting product. The center chooses the j labels.
    T = [F(1)]+[F(0)]*limit
    for _ in range(rows):
        T = [sum(comb(j,i)*T[j-i]*sum(local(d,center-i) for d in (5,6))
                 for i in range(j+1)) for j in range(limit+1)]
    total = sum(comb(center,j)*T[j] for j in range(limit+1))
    total *= charts*n*{5:530,6:1768}[center]*comb(52-center,rows)
    total *= F(n**(12*rows),perm(n,12*rows))
    print("center, rows, faults at most", center, rows, limit,
          "failure upper in millionths", ceil(10**6*total))
    return total

failure = sum(event(*triple) for triple in
              [(5,5,0),(6,4,0),(6,5,3),(6,6,6)])
# From READINGS and PACKING. The old global distance event is unnecessary.
failure += F(1111,10**12)+F(919819,10**6)
print("combined failure upper in millionths",ceil(10**6*failure))
assert failure < F(98,100)

for f in range(7):
    for moved_misses in range(6):
        if moved_misses >= 4 and f == 0 or moved_misses == 5 and f <= 3:
            continue
        for untouched in (0,1):
            if untouched and (f < 6 or moved_misses >= 4):
                continue
            assert 3*moved_misses + 8*untouched <= 11 + f
assert F(105**2,205+4*35)-1 >= 30
assert 14*n//138 == 301
print("guaranteed changes",n-301,"both ends",46-4-5)

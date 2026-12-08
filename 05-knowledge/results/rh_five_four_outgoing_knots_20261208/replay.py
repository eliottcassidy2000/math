#!/usr/bin/env python3
"""Exact rational 24-phase margin. Zero enclosures come from LMFDB/Platt."""
from fractions import Fraction as Q
from math import isqrt

GAMMA = tuple(map(Q, """14.134725 21.022040 25.010858 30.424876
32.935062 37.586178 40.918719 43.327073 48.005151 49.773832
52.970321 56.446248 59.347044 60.831779 65.112544 67.079811
69.546402 72.067158 75.704691 77.144840 79.337375 82.910381
84.735493 87.425275""".split()))
ERR = Q(1, 10**6)
S = 10**12
C_HI = Q(46192, 10**6)
PI_LO = Q("3.14159265358979")
PI_HI = Q("3.14159265358980")

def atan_partial(x, n):
    return sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(n))

def log_partial(x, n=20):
    u = (x-1)/(x+1)
    return 2*sum(u**(2*k+1)/(2*k+1) for k in range(n))

def check_constants():
    # Machin and alternating upper/lower truncations.
    aa, bb = Q(1,5), Q(1,239)
    assert PI_LO < 16*atan_partial(aa,16)-4*atan_partial(bb,17)
    assert 16*atan_partial(aa,17)-4*atan_partial(bb,16) < PI_HI
    # First omitted signed term of harmonic Euler-Maclaurin gives this upper bound.
    n = 32
    gamma_hi = sum(Q(1,j) for j in range(1,n+1))-5*log_partial(Q(2))-Q(1,2*n)+Q(1,12*n*n)
    log_4pi_lo = 3*log_partial(Q(2))+log_partial(PI_LO/2)
    assert 2+gamma_hi-log_4pi_lo < C_HI

def floor_to_grid(a):
    return Q((S*a.numerator)//a.denominator,S)

def sqrt_floor(a):
    assert a >= 0
    return Q(isqrt((S*S*a.numerator)//a.denominator),S)

def cos_lower(lam, log_approx, ordinate):
    # True gamma differs by at most ERR. At lam <= 4/3,
    # log error after rounding is < 2e-12; the phase error is < 4e-7.
    p = (PI_LO + PI_HI)/2
    x = log_approx * ordinate
    k = (x/(2*p) + Q(1,2))//1
    y = floor_to_grid(x-2*k*p)
    assert 0 <= k <= 5 and abs(y) < Q(315,100)
    assert Q(315,100)**26 / 403291461126605635584000000 < Q(1,10**10)  # 26!
    term = total = Q(1)
    for j in range(1,13):
        term *= -y*y/Q((2*j)*(2*j-1))
        total += term
    return max(Q(-1), floor_to_grid(total)-ERR)

C_TAIL_HI = C_HI-sum(2/((g+ERR)**2+Q(1,4)) for g in GAMMA)
assert 0 < C_TAIL_HI < C_HI and min(GAMMA)-ERR > 14
assert (Q(2,3)+C_HI)/2 + 24*(Q(2,14)+Q(1,196)) < 4

def margin_lower(lam):
    assert Q(5,4) <= lam <= Q(4,3)
    # The t=atanh((lam-1)/(lam+1)) tail after 20 terms is below 1e-30.
    assert 2*Q(1,7)**41/(41*(1-Q(1,49))) < Q(1,10**30)
    log_approx = floor_to_grid(log_partial(lam))
    rlo = sqrt_floor(1/lam)
    rhi = rlo+Q(1,S)
    v = Q(2,3)*(1-rhi)-(1+rhi)*C_TAIL_HI
    for g in GAMMA:
        co = cos_lower(lam,log_approx,g)
        product_lo = (rlo if co >= 0 else rhi)*co
        abs_hi = sqrt_floor(1+rhi*rhi-2*product_lo)+Q(1,S)
        u = (g-ERR)**2
        denom_lo = sqrt_floor((u+Q(1,4))*(u+Q(9,4)))
        v -= 2*abs_hi/denom_lo
    return v

if __name__ == "__main__":
    check_constants()
    grid = [Q(j,10000) for j in range(12500,13334)]+[Q(4,3)]
    lower, point = min((margin_lower(lam),lam) for lam in grid)
    assert lower > Q(6,10000)
    assert lower - Q(4,10000) > Q(1,5000)
    print("grid points:",len(grid),"minimum certified grid margin:",float(lower),"at",point)
    print("continuous margin > 1/5000; derivative bound 4 and grid spacing <= 1/10000")

"""Rational checks for two shifts and the short difference lemma."""
from fractions import Fraction as F
from math import isqrt
from bisect import bisect_right

half = F(1, 2)
cut = F(7, 12)
# 1 <= tau <= 3/2 - 4 delta, 0 <= xi <= 2 delta.
# Projecting to delta,tau gives a triangle.
left, right = [], []
for tau, delta in [(1, F(0)), (F(3, 2), F(0)), (1, F(1, 8))]:
    for xi in [F(0), 2*delta]:
        s = delta-xi/2
        low = (1-xi)/2
        for beta in (low, cut):
            alpha = 1-beta-xi
            j = beta-half+delta
            z = tau+delta+2*s-alpha
            left.append((3*alpha-10*s, 3*beta-5*j, tau-alpha,
                         1+delta+2*s-alpha-4*s, beta+j-4*s, alpha-2*s,
                         alpha+2*s+beta+j-z-4*s))
        # For the second shift it is enough to use beta >= cut.
        # W is nonincreasing in beta. Bound each margin separately.
        beta = cut
        wr = max(0, tau+delta+6*s-3*beta)
        wh = max(0, tau+3*delta+2*s-1-beta)
        # wr+wh is a maximum of affine functions. Check vertices.
        # z >= tau+delta+2s-1 suffices for nonnegative z, but for
        # the first margin use beta <= (tau+delta+6s)/3.
        zmin = 1+delta+2*s-(tau+delta+6*s)/3
        wmax = tau+delta+2*s-beta
        right.append((half-delta, beta-2*s, 4*(beta-2*s)-wmax,
                      4*(half-delta)-wmax, zmin-4*s-wr-wh,
                      1-cut-2*delta-wr-wh,
                      1-(tau+delta+6*s)/3-2*delta,
                      1-2*tau/3-8*delta/3,
                      2*beta-half+delta-4*s-wr-wh,
                      2*beta+half-tau-xi-4*s-wr-wh))
for name, rows in [('First shift',left), ('Second shift',right)]:
    minima = [min(col) for col in zip(*rows)]
    print(name, *minima)
    assert min(minima) >= 0
print('Critical delta and squared-label width', F(19,160), F(99,160))
assert (F(3,2)-F(41,40))/4 == F(19,160)
print('At t = M^(41/40), rows', F(37,48)-F(19,160))

# Finite probes in both Farey ranges with rigorous root rounding.
D = 10**21
ratio, count = F(0), 0
for A in (16, 32, 64, 128, 256):
    for Q in range(1, A+1):
        if Q**5 > A**3:
            break
        values = sorted(isqrt(D*D*A*(a+q))-isqrt(D*D*A*a)
                        for a in range(A,2*A) for q in range(Q,2*Q))
        for Z in (A, A*Q, A*A, (A*Q)**2):
            budget = D*Q//Z+2
            upper = 2*sum(bisect_right(values, x+budget)-i-1 for i,x in enumerate(values))+len(values)
            ratio = max(ratio, upper/(A*Q+F((A*Q)**2,Z)))
            count += 1
print('Short difference samples and largest ratio upper', count, ratio)
assert ratio < 20

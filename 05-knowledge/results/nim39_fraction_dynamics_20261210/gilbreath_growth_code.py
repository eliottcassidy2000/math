"""Exact margins for the adjacent growth entropy proof, plus finite controls."""
from fractions import Fraction as Q
from itertools import product


def require(value):
    if not value:
        raise ArithmeticError("check failed")


p = Q(4663, 10000)
a, b = Q(7828, 10000), Q(7542, 10000)
lo, hi = Q(114435, 100000), Q(114437, 100000)
require(lo**6 < 1 / (a * b**2) < hi**6)
require(Q(8848, 10000)**2 > a)
require(1 - p + p*p*hi < a)
require(1 - p + p*p*hi*Q(8848, 10000) < b)
require(hi*max(p, 1-p) < b < a < 1)
# max(-log(pw), -log(1-p)) < 0.9062, log(1/b) < 1/2
require(min(p*lo, 1-p)**5000 * 2**4531 > 1)
require(2*b*b > 1)
require(9062+2+15 < 9080)
# h_2(x) <= x log2(e/x), evaluated at the upper bound on minority mass.
eta = Q(1, 10000)
# sharpen log2(e/x) to 14.9, using e < 3
require((3/eta)**10 < 2**149)
require((eta + Q(1, 10**10))*Q(149, 10) < Q(15, 10000))
# log 2 < 0.7 and e > 8/3 by exponential series
require(1 + Q(7, 10) + Q(7, 10)**2 / 2 + Q(7, 10)**3 / 6 > 2)
require(Q(8, 3)**10 > 1/eta)
require(10**10 * Q(7, 10) / (2 * 10**20) < Q(6, 10**6)**2)
require(2*eta + Q(12, 10**6) + Q(100001, 10**10)
        + Q(1, 10**10) < Q(4, 10000))
print("two-state code, entropy and occupancy margins passed")

count = ordinary = fast = 0
for x, y, z in product(range(41), repeat=3):
    u, v = abs(x-y), abs(y-z)
    for skew in (-1, 1):
        if 2*x+skew < 0:
            continue
        count += 1
        if 2*x+skew > 2*y:
            continue
        if v > y:
            ordinary += 1
            require(2*u+1 < 2*v)
        if v > 2*y:
            fast += 1
            require(abs(u-v) > u)
require(ordinary > fast > 0)
print(f"{count} triples with skew, {ordinary} forced, {fast} transferred rises")

"""The radius-squared 80 ball, color tests, and neighbor certificates."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

ball = [(x,y,z) for x,y,z in product(range(-8, 9), repeat=3)
        if 0 < x*x + y*y + z*z <= 80]
N = len(ball)
squares = [x*x + y*y + z*z for x,y,z in ball]
assert N == 53*56 and squares.count(80) == 24
assert sum(x == y == z for x,y,z in ball) == 10
print("Nonzero ball, outer shell, cyclic fixed rows:", N, squares.count(80), 10)


def bound(sizes):
    return [sum(s % p for s in sizes) for p in (3, 5, 7)]


for k in range(1, 11):
    counts = Counter(n % k for n in squares)
    sizes = [counts[i] for i in range(k)]
    lower = bound(sizes)
    if k < 10:
        assert lower[0] in (1, 4)
    else:
        print("Last digit sizes:", sizes)
        assert lower == [10, 23, 28]
    print("Modulus", k, "fixed lower bounds at 3,5,7:", lower)

markers = [{1,3}, {4,12}, {16,48}, {5}, {6}]
sizes = [sum(n in m for n in squares) for m in markers]
sizes.append(N - sum(sizes))
assert sizes == [14,14,14,24,24,2878] and bound(sizes) == [7,23,7]
print("Six colors:", sizes, "fixed lower bounds:", bound(sizes))
assert min(105*m - 3*m*m for m in range(1, 25)) == 102
r = Q(49846957, 50000000)
assert (2*r).denominator == 25000000
gap = (1-r)**5 * (1 - 52*(1-r)/r)
assert gap > Q(2, 10**13)
print("Minimum certified row count 102, compressed gap >", Q(2,10**13))

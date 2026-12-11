"""Verify two actual conductor ledgers that have the same signed-area bit."""

from fractions import Fraction
from math import isqrt, log


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


q, z, p = 18480, 9500, 18481
conductors = [46199, 341879]
assert all(prime(n) for n in [p] + conductors)
assert all(d % q == q//2 - 1 for d in conductors)
assert list(range(q+1, 2*z+1, q)) == [p]
assert [pow(p, (d-1)//2, d) for d in conductors] == [1, conductors[1]-1]
phi = 8 * 2 * 4 * 6 * 10
signed_without_receipt = Fraction(3*z*z, 2*phi)
prior_to_receipt = Fraction(p*p-z*z, 2*phi)
# Integer comparisons: 8 < log(p) < 12 follows from 2 < e < 3,
# 3^8 < p < 2^15; for the upper bound use e > 5/2.
assert 3**8 < p and Fraction(5, 2)**12 > p
assert 2*z < 8 * phi
assert signed_without_receipt > 2 * (2*z-p) * 12
signed_with_receipt = float(signed_without_receipt) - 2*(2*z-p)*log(p)
gain = (signed_without_receipt - prior_to_receipt) / 2
print(f"signed areas {float(signed_without_receipt):.5f}, {signed_with_receipt:.5f}")
print(f"gain from one receipt bit over the best fixed mask {float(gain):.5f}")

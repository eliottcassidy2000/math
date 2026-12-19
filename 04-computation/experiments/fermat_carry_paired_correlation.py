"""Finite checks for the averaged powers-of-two shift and the paired lags."""
from fractions import Fraction as F
from math import gcd

from fermat_carry_correlation import corr, sign


def check(ok):
    if not ok:
        raise ArithmeticError("failed paired-lag control")


def weight(q, x):
    return ((x-1) ^ (3*x % (q+1) - 1)).bit_count()


def check_word(k):
    q = 1 << k
    p = q+1
    word = [sign(x) for x in range(p)]
    shifts = [1 << i for i in range(k)]
    e = sum((k*word[x] + 3*sum(word[(x+t) % p] for t in shifts))**2
            for x in range(p))
    # Check (3) without extracting roots. Use 1/sqrt(Q) = 2^(-k/2).
    b = F(5, k)+F(1, 1 << (k//2))
    delta = F(e, 9*k*k*q)-F(1, k)-b*b
    check(delta <= 0 or delta**2 <= 4*b*b/k)
    j = 1+(1 << (k//2))
    for a in [1, 3, j, 13]:
        if gcd(a, p) != 1:
            continue
        g = [word[(a*x+7) % p] for x in range(p)]
        actual = sum(sum(g[(x-t) % p] for t in shifts)**2 for x in range(p))
        expected = sum(corr(k, a*(s-t)) for s in shifts for t in shifts)
        check(actual == expected)
        mixed = sum(f*h for f, h in zip(word, g))
        # Exact Cauchy estimate before replacing either norm by a bound.
        excess = mixed*mixed*k*k - e*q - 9*actual*q
        check(excess <= 0 or excess**2 <= 36*e*actual*q*q)


def half(n, c):
    k = 1 << n
    q = 1 << k
    p = q+1
    z = pow(3, c//2, p)
    j = 1 + (1 << (k//2))
    a = z * pow(j, -1, p) % p
    lags = [2**v-2**u for v in range(k) for u in range(v)]
    check(all(gcd(d, p) == 1 for d in lags))
    weights = []
    for d in lags:
        y = d * pow(j, -1, p) % p
        x = a*d % p
        check(weight(q, y) <= 4)
        if n >= 5:
            check(x != y and x+y != p and (x*x-y*y) % p == 0)
        w = weight(q, x)
        weights.append(w)
        check(abs(corr(k, x)) * (1 << (w//3)) <= 2*q)
    if n < 5:
        check(abs(sum(sign(z*r % p)*sign(j*r % p) for r in range(1, p))) == q)
    print(n, "lags", len(lags), "min weight", min(weights))


if __name__ == "__main__":
    for k in (6, 8, 10, 12, 16):
        check_word(k)
    # At nondyadic width 6, the nonunit lag 15 conceals a sign.
    check(14**2 % 65 == 1 and 14*15 % 65 == 15 and gcd(15, 65) == 5)
    for n, c in [(3, 16), (4, 2048), (5, 11167360), (6, 10293904460540160)]:
        half(n, c)
    k = 1 << 33
    upper = F(885, 10000)
    check(upper**2 > F(1, k)+F(1, 128))
    check(3*(F(1, 65536)+F(5, k)+F(1, k)+upper) < F(266, 1000))
    print("exact bias bound < 0.266")

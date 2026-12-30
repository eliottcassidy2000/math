"""Exact finite checks for the prime restrictions and dilation calculation.
Run python3 -B 04-computation/experiments/torus_hardy_prime_factors.py.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product, permutations
from math import isqrt, prod


@lru_cache(None)
def factor(n):
    assert n >= 1
    ans = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            ans[p] = 1 + ans.get(p, 0)
            n //= p
        p += 1
    if n > 1:
        ans[n] = 1
    return ans


def local_parameters():
    # Coefficients of the two geometric factors agree with direct lattice counts.
    limit = 4096
    z = Counter(a*a+b*b for a, b in product(range(-64, 65), repeat=2))
    for n in range(1, limit+1):
        assert z[n] == 4*prod(sum((0 if p == 2 else 2-p % 4)**k
                                  for k in range(j+1))
                             for p, j in factor(n).items())
    for chi in (-1, 0, 1):
        coeff = [1] + [0]*24
        for x in (1, chi, chi, chi*chi):
            for j in range(1, len(coeff)):
                coeff[j] += x*coeff[j-1]
        for j, v in enumerate(coeff):
            correction = chi*chi*coeff[j-2] if j >= 2 else 0
            assert v-correction == sum(chi**k for k in range(j+1))**2
    print("lattice coefficients through 4096 and 3 local tensor identities through degree 24")


def exhaustive(labels, excluded, limits):
    # Enumerate all nonempty subsets. Multiplying the labels and inspecting
    # valuations of that product differs from the algorithm below.
    for mask in range(1, 1 << len(labels)):
        group = [i for i in range(len(labels)) if mask >> i & 1]
        counts = Counter()
        for i in group:
            counts.update(factor(labels[i]))
        singles = {p for p in counts if counts[p] == 1} - excluded
        if all(prod(p for p in singles if labels[i] % p == 0)
               <= limits[i] for i in group):
            return False
    return True


def triangular(labels, excluded, limits):
    remaining = list(range(len(labels)))
    order, primes = [], []
    while remaining:
        for i in remaining:
            choices = sorted(p for p, v in factor(labels[i]).items()
                             if v == 1 and p not in excluded and
                             all(i == j or labels[j] % p for j in remaining))
            if prod(choices) > limits[i]:
                order.append(i)
                primes.append(choices[0])
                remaining.remove(i)
                break
        else:
            return False
    a = [[factor(labels[i]).get(p, 0) for p in primes] for i in order]
    assert all(a[i][i] == 1 and not any(a[i][:i]) for i in range(len(a)))
    return True


def determinant(a):
    n = len(a)
    return sum((-1)**sum(row[i] > row[j] for i in range(n) for j in range(i+1, n))
               * prod(a[i][j] for i, j in enumerate(row))
               for row in permutations(range(n)))


def restrictions():
    labels = (5, 13, 17, 29, 37, 25, 65, 85, 221, 125, 325)
    for E, L in (({2}, (1,)*4), ({2}, (12, 12, 8, 8)), ({2, 5}, (1,)*4)):
        allowed = 0
        for row in product(labels, repeat=4):
            actual = triangular(row, E, L)
            assert actual == exhaustive(row, E, L)
            allowed += actual
        assert 0 < allowed < len(labels)**4
        print("excluded", sorted(E), "thresholds", L, "retained", allowed, "of", len(labels)**4)
    cycle = (1040, 1768, 1105)
    matrix = [[factor(n).get(p, 0) for p in (5, 13, 17)] for n in cycle]
    assert abs(determinant(matrix)) == 1
    assert not exhaustive(cycle, {2}, (1,)*3)
    assert triangular((65, 221, 493), {2}, (1,)*3)
    print("non-removable triple", cycle, "minor determinant", determinant(matrix))


def squarefull():
    # Compare exponent tests and independent b^2*d^3 enumeration.
    for R in (16, 32, 64, 128, 256):
        start, end = R**2, R**2+R
        F = Counter()
        for n in range(start, end+1):
            for s in range(1, n+1):
                if n % s == 0 and 1 not in factor(n//s).values():
                    F[s] += 1
        G = Counter()
        d = 1
        while d**3 <= end:
            if all(k == 1 for k in factor(d).values()):
                for b in range(1, isqrt(end//d**3)+1):
                    w = b*b*d**3
                    G.update(range((start-1)//w+1, end//w+1))
            d += 1
        assert G == F
        print("squared norm on", (start, end), sum(v*v for v in F.values()))


def dilations():
    # Use Laurent polynomials in lambda rather than truncated decimal values.
    coeff = Counter({(0, 0): 1})
    for k in [0] + list(range(1, 26, 2)):
        new = coeff.copy()
        for (i, j), val in coeff.items():
            new[i+1, j-k] -= val
        coeff = new
    zero = []
    for power in range(28):
        evaluated = Counter()
        for (i, j), val in coeff.items():
            evaluated[i*power+j] += val
        if not any(evaluated.values()):
            zero.append(power)
    assert zero == [0]+list(range(1, 26, 2))
    print("symbolic dilation zeros through 27", zero)
    assert Fraction(1, 5)-Fraction(3, 5*160) == Fraction(157, 800)
    for q in range(80, 400):
        p = 2*q
        m = (q+3)//6
        assert Fraction(p, 4)-1 <= 3*m < Fraction(p, 4)+2
        assert (Fraction(p, 4)+Fraction(1, 2))*4*Fraction(3061, 10**6)/(q-13) < Fraction(1, 100)
    print("endpoint arithmetic for q = 80 through 399")


if __name__ == "__main__":
    local_parameters()
    restrictions()
    squarefull()
    dilations()

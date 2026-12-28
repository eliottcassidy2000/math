"""Exact tests on inherited register arithmetic and abstract residue supports."""
from itertools import combinations, product
from math import gcd
from collections import Counter

G, F, L = 65, 249856, 999424
RAW = (53711, 164879)
WRAP = (607199, 829535)
K = 189*1597**2


def prefix(bits, T=1, I=0):
    p, f, g = I, T, 1
    for i, bit in enumerate(bits):
        h, w = (F, RAW) if i == 0 else (L, WRAP)
        p, f, g = p*h+g*w[bit], f*h, g*G
    return p, f


def address():
    assert gcd(K, G) == gcd(111168, 65*23) == gcd(55584, 65*23) == 1
    for d in (1, 2, 3, 8, 12):
        m = G**d
        vals = {p*pow(f, -1, m) % m for p, f in map(prefix, product((0,1), repeat=d))}
        n5, n13 = (len({x % q**d for x in vals}) for q in (5, 13))
        assert len(vals) == n5 == n13 == 2**d
        print("sites, support modulo 65^d, 5^d, 13^d", d, len(vals), n5, n13)
    # Multiplication by a nonunit may lose a digit.
    a, b = RAW
    assert a != b and 5*a % 5 == 5*b % 5
    assert all((3*k*pow(2, i, G)) % G for k in range(1, G) for i in range(12))
    counts = Counter()
    for x in range(1 << 16):
        rev = int(f'{x:016b}'[::-1], 2)
        counts[x % 65, rev % 21] += 1
    assert len(counts) == 65*21
    print("16-bit forward modulo 65 and reverse modulo 21", min(counts.values()), max(counts.values()))


def solve():
    cases = 0
    T, Z, p = 2**80, 2**100, 1000003
    for a, c in [(5, 12), (23, 10), (25, 13), (1597, 7), (7, 65)]:
        for bits in product((0,1), repeat=6):
            q, f = prefix(bits, T, 0)
            m = G**len(bits)
            good = []
            for i in range(G):
                h = q+i*(f//T)
                coeff = a*h+2*c*f
                if coeff % 5 and (coeff*(62*Z)-p*f) % 13 == 0:
                    good.append(i)
            assert len(good) == (5 if a % 5 == 0 else 4)
            h, f = prefix(bits, T, good[0])
            # Bezout parametrization, also when a is not invertible mod 5.
            v0 = p*pow(2*c, -1, a) % a
            b0 = (p-2*c*v0)//a
            t = (f*b0-h*v0)*pow(2*c*f+a*h, -1, m) % m
            v, b = v0+a*t, b0-2*c*t
            assert a*b+2*c*v == p and (f*b-h*v) % m == 0
            assert gcd(v, 65) == 1 and (v-62*Z) % 13 == 0
            assert gcd(13*f*976*272, a*K*m) == 13
            cases += 1
    print("CRT cases", cases)


def slice_tests():
    def full(a, m):
        return len({x % m for x in a}) == m

    def gap(a, m, t):
        sums = [sum(x) for x in product(*a) if sum(x) % m == t]
        return gcd(*(s-sums[0] for s in sums))

    count = 0
    for m in (2, 3, 4):
        banks = [(0,)+s for s in combinations(range(1, 2*m), m-1) if full((0,)+s, m)]
        for a in product(banks, repeat=3):
            if gcd(*(i for group in a for i in group)) == 1:
                assert all(gap(a, m, t) == m for t in range(m))
                count += 1
    # A two-group completion can be constant despite gcd one.
    assert gap([(0, 1), (0, 1)], 2, 1) == 0
    print("three-group cases", count, "two-group constant control passed")


if __name__ == "__main__":
    address()
    solve()
    slice_tests()

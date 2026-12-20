"""Exact checks for fermat-actual-alternation-bound.md. No floating point."""
from collections import deque
from fractions import Fraction as F
from math import gcd


def check(value):
    if not value:
        raise AssertionError("failed orbit control")


def constants():
    check((291*291-78400, 2*291*106-78400, 106*106) == (6281, -16708, 11236))
    check(16708**2 < 4*11236*6281)
    # Coefficients of 3(w-1)^2 (3w^3+6w^2+5w+5), low to high.
    coeff = [0]*6
    for i, a in enumerate((3, -6, 3)):
        for j, b in enumerate((5, 5, 6, 3)):
            coeff[i+j] += a*b
    check(coeff == [15, -15, 3, -12, 0, 9])
    rho2 = 2*F(53, 80)**2
    check(rho2**500 * 2**94 < 1)
    check((F(3, 4)/rho2)**50 * 2**11 < 1)
    check(14**20 < 2**77 and 15**200 < 14**200 * 2**21)
    check(9**100000 * 2**15198 < 10**100000)
    ratio6 = F(7, 4)**2 / 8 / F(9, 10)
    check(ratio6**5 * 2**6 < 1)
    check(129**100000 < 128**100000 * 2**1127)
    check((14+2*33)*125000 < 2**33)
    print("rational bounds and exponent comparisons passed")


def h(x):
    check(x != 0)
    return (x-1).bit_count() % 2


def seam_weight(x, p):
    return ((x-1) ^ (3*x % p - 1)).bit_count()


def trace(p, k):
    # The trace as a Laurent polynomial in Z[X]/(X^P-1).
    one, zero = [1]+[0]*(p-1), [0]*p
    a, b, c, d = one, zero, zero, one
    for j in range(k):
        r = 1 << j
        def row(x, y):
            return ([u+v for u, v in zip(x, y)],
                    [-x[i-r]-x[(i+r) % p] for i in range(p)])
        a, b = row(a, b)
        c, d = row(c, d)
    return [u+v for u, v in zip(a, d)]


def all_digits(k):
    p = (1 << k)+1
    # Independent shortest path with all signed powers of two.
    shifts = [s*(1 << j) for s in (-1, 1) for j in range(k)]
    distance = [-1]*p
    distance[0] = 0
    queue = deque([0])
    while queue:
        x = queue.popleft()
        for r in shifts:
            y = (x+r) % p
            if distance[y] == -1:
                distance[y] = distance[x]+1
                queue.append(y)
    check(all(distance[x] == seam_weight(x, p) for x in range(1, p)))
    check(trace(p, k) == [(-1)**w for w in distance])
    digits = [1]
    for _ in range(k):
        digits += [-c for c in digits]
    check(digits == [(-1)**h(x) for x in range(1, p)])
    print("coefficient identities at width", k, "residues", p)


def orbit(x, v, p):
    out = [x]
    while True:
        y = out[-1]*v % p
        if x == y:
            return out
        out.append(y)


def grid_control():
    cases = 0
    # The orbit-size inequality holds on composite and prime rings.
    for p in range(3, 40, 2):
        for v in range(1, p):
            if gcd(v, p) > 1:
                continue
            lengths = [len(orbit(t, v, p)) for t in range(p)]
            for b in lengths:
                for t, w in enumerate(lengths):
                    check(w*gcd(t, p) >= b)
                    cases += 1
    print("orbit-frequency triples", cases)


def longest(word):
    if all(a != b for a, b in zip(word, word[1:] + word[:1])):
        return None
    length = best = 1
    for a, b in zip(word+word, (word+word)[1:]):
        length = 1 if a == b else length + 1
        best = max(best, length)
    return best


def actual(n, r=1):
    k = 1 << n
    p = (1 << k)+1
    length = (p-1)//(4*k)
    v = pow(3, length, p)
    powers = orbit(r, v, p)
    u = [h(x) ^ h(v*x % p) for x in powers]
    w = [seam_weight(x, p) % 2 for x in powers]
    check((longest(u) is None) == (n < 5))
    if n < 5:
        check(longest(w) is None and len(powers) == 4*k)
    else:
        check(len(powers) % 2 == 1 and longest(w) is not None)
    print("n, start, period, longest U and W runs", n, r, len(powers),
          longest(u), longest(w))
    wrong = 1+(1 << (k//2))
    check(pow(wrong, 2, p) == pow(2, 1+k//2, p))
    fake = orbit(1, wrong, p)
    check(longest([h(x) ^ h(wrong*x % p) for x in fake]) is None)


if __name__ == "__main__":
    constants()
    grid_control()
    for width in (4, 8, 16):
        all_digits(width)
    for index in (3, 4, 5):
        actual(index)
    for start in (641, 6700417):
        actual(5, start)

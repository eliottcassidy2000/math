"""Exact controls for sparse signed expressions at Fermat numbers. Python 3.10+."""

from itertools import combinations, product
from math import gcd


def check(condition):
    if not condition:
        raise AssertionError("finite comparison failed")


def fermat(n):
    return (1 << (1 << n)) + 1


def budget(s, leaves):
    """Maximum sum of s nonnegative offsets with sum(2**offset - 1) <= leaves-2."""
    cap = leaves - 2
    level = ((s + cap) // s).bit_length() - 1
    step = 1 << level
    return level * s + (cap - s * (step - 1)) // step


def first_unexcluded(n, t):
    # t = 2 denotes the square-root test and t = 3 the cube test.
    b = 2 if t == 2 else 1
    s = 3  # Two-term cases are ruled out directly.
    while True:
        limit = 1 + b * (s - 1) ** t
        if (1 << n) <= b * t ** (s - 2) * budget(s, limit):
            return s
        s += 1


def signed_words(m, length, normalized=False):
    """Distinct positions in [0,m), fixing a positive unit term if normalized."""
    start = int(normalized)
    for indices in combinations(range(start, m), length - start):
        for terms in product(*((1 << j, -(1 << j)) for j in indices)):
            yield start + sum(terms)


def check_prime_controls():
    for n, x, y, total in [(3, 1, 11, 4), (4, 129, 3824, 5)]:
        m = 1 << n
        f = fermat(n)
        u = 1 + (1 << (m // 2))
        check(gcd(y, f) == 1 and (x * x - u * y * y) % f == 0)
        check(x == 1 and y == 8 + 2 + 1 if n == 3
              else x == 128 + 1 and y == 4096 - 256 - 16)
        for s in range(2, total):
            for p in range(1, s):
                right = {u * v * v % f for v in signed_words(m, s - p)}
                check(all(v * v % f not in right for v in signed_words(m, p, True)))
        print(f"F_{n} minimum total weight for square root of 1+i = {total}")


def check_cube_control():
    f = fermat(5)
    x = 2 - 2**8 - 2**14 - 2**28
    y = 1 + 2**7 - 2**20 - 2**22
    check(gcd(x, f) == gcd(y, f) == 1 and (x - y) % f != 0)
    check(x**3 % f == y**3 % f == 3742037687)
    counts = []
    for p in range(1, 7):
        # The larger side was normalized to start with +1.
        cubes = {}
        for q in range(1, min(p, 7 - p) + 1):
            for v in signed_words(32, q):
                if gcd(v, f) == 1:
                    key = v**3 % f
                    # Distinct residues with the same cube already contradict minimality.
                    check(cubes.setdefault(key, v % f) == v % f)
        count = 0
        for v in signed_words(32, p, True):
            other = cubes.get(v**3 % f)
            check(other is None or other == v % f)
            count += 1
        counts.append(count)
    check(counts == [1, 62, 1860, 35960, 503440, 5437152])
    print("F_5 minimum total weight for nontrivial cube-root quotient = 8")
    print("Normalized longer words", counts)


def check_exclusion():
    # Both inequalities exclude total weight <= 4 at n=8.
    n = 8
    m = 1 << n
    f = fermat(n)
    u = 1 + (1 << (m // 2))
    check(first_unexcluded(n, 2) > 4 and first_unexcluded(n, 3) > 4)
    words = {v % f for k in (1, 2) for v in signed_words(m, k)}
    check(len({v**3 % f for v in words}) == len(words))
    squares = {v * v % f for v in words}
    check(all(u * w % f not in squares for w in squares))
    print("F_8 distinct nonzero words with one or two terms", len(words))


def main():
    # A non-dyadic exponent admits a signed monomial cube root.
    check(4**3 % (2**3 + 1) == 1)
    for s in range(1, 5):
        for cap in range(24):
            brute = max(sum(ds) for ds in product(range(5), repeat=s)
                        if sum((1 << x) - 1 for x in ds) <= cap)
            check(budget(s, cap + 2) == brute)
    minimum = first_unexcluded(33, 2), first_unexcluded(33, 3)
    check(minimum == (27, 19))
    print("F_33 lower bounds for square root and nontrivial cube quotient", minimum)
    check_prime_controls()
    check_cube_control()
    check_exclusion()


if __name__ == "__main__":
    main()

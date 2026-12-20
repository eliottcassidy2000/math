"""Finite controls for research/gilbreath-rounded-prime-cones.md."""

from itertools import combinations, product
from math import comb, gcd, isqrt


def require(ok):
    if not ok:
        raise AssertionError("rounded-prime control failed")


def primes(limit):
    return tuple(i for i in range(2, limit + 1)
                 if all(i % j for j in range(2, isqrt(i) + 1)))


def diff(x, d, h=1):
    for _ in range(d):
        x = tuple(b - a for a, b in zip(x, x[h:]))
    return x


def key(x):
    divisor = gcd(*x) or 1
    if next((z for z in x if z), 1) < 0:
        divisor = -divisor
    return tuple(z // divisor for z in x)


def direct(x, d):
    return tuple(sum((-1)**(d - j) * comb(d, j) * x[i + j]
                     for j in range(d + 1)) for i in range(len(x) - d))


def controls():
    cases = 0
    for d in range(1, 5):
        words = list(product(range(-1, 2), repeat=5))
        v = [direct(x, d) for x in words]
        for w, row in zip(words, v):
            require(diff(w, d) == row)
        for x, y in combinations(v, 2):
            aligned = any(x) == any(y) and all(
                a * r == b * s for (a, b), (s, r) in combinations(zip(x, y), 2))
            require((key(x) == key(y)) == aligned)
            cases += 1
    print("projective comparisons", cases)
    polys = 0
    for j in range(1, 9):
        # Integer-valued polynomials with leading Newton coefficient +/-1.
        for a in (-1, 1):
            poly = tuple(a * comb(i, j) - 3 * comb(i, j-1) + 2
                         for i in range(6 * (j + 1)))
            for h in range(1, 7):
                require(set(diff(poly, j, h)) == {a * h**j})
                polys += 1
    print("leading coefficient checks", polys)
    # Finite drift example. Each possible rounding cost gets its own prime.
    rs = (3, 5, 7, 11, 13)
    menu = range(-2, 3)
    size = 3 * 5 * 7 * 11 * 13
    tests = 0
    for sign, t in product((-1, 1), range(-9, 10)):
        for c in (0, 1, 3, 7, 105):
            for drift in (-2, -1, 0, 1, 2):
                ranks = [i for i in range(size)
                         if all((sign * t + c + drift * i + e) % r == 0
                                for r, e in zip(rs, menu))]
                if drift:
                    require(len(ranks) == 1)
                else:
                    require(len(ranks) in (0, size))
                tests += 1
    print("simultaneous residue tests", tests)


def longest(source, d, rounded):
    def data(word):
        return tuple(6 * ((p + 3) // 6) for p in word) if rounded else word

    winner = None
    for length in range(d + 1, len(source) + 1):
        lo = {}
        for i in range(len(source) - length + 1):
            p = source[i:i+length]
            lo.setdefault(key(diff(data(p), d)), []).append(p)
        other = None
        for i in range(len(source) - length + 1):
            q = source[i:i+length]
            for word in (q, q[::-1]):
                choices = lo.get(key(diff(data(word), d)), [])
                if choices and choices[0] != word:
                    other = (choices[0], word)
        if not other:
            break
        winner = other
    require(winner is not None)
    p, q = winner
    require(p != q and key(direct(data(p), d)) == key(direct(data(q), d)))
    return (len(p), p[0], p[-1], q[0], q[-1])


if __name__ == "__main__":
    controls()
    labels = primes(1000)[2:]
    print("d and maximal witnesses (length, first and last labels in order)")
    for order in (1, 2, 3, 4, 8, 16, 32):
        print(order, longest(labels, order, False), longest(labels, order, True))

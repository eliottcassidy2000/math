"""Power traces, order-five Latin charts, and rooted primitive walk sums."""
from itertools import product
from math import comb, isqrt


group = list(product(range(1, 5), range(5)))
identity = (1, 0)


def compose(g, h):
    a, b = g
    c, d = h
    return a * c % 5, (a * d + b) % 5


def fixed(g, m):
    h = identity
    for _ in range(m):
        h = compose(g, h)
    a, b = h
    return sum((a * x + b) % 5 == x for x in range(5))


def indicator(m):
    return int(m % 2 == 0) + int(m % 5 == 0) + 2 * (m % 4 == 0)


def mobius(n):
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            return 0 if n % (p * p) == 0 else -mobius(n // p)
    return 1 if n == 1 else -1


def primitive_power(n, exponent=1):
    return sum(mobius(d) * 20 ** (n // d) * indicator(exponent * d)
               for d in range(1, n + 1) if n % d == 0)


if __name__ == "__main__":
    winning = frozenset((1, 2))
    orbit = {frozenset((a*d) % 5 for d in winning) for a in range(1, 5)}
    assert len(orbit) == 4
    pairs = {frozenset((w, frozenset((-d) % 5 for d in w))) for w in orbit}
    assert len(pairs) == 2
    for m in range(1, 61):
        assert sum(fixed(g, m) - 1 for g in group) == 20 * indicator(m)
    # A nonuniform multiset checks that inversion doesn't assume uniformity.
    sample = [g for i, g in enumerate(group) for _ in range(i % 7)]
    returns = {m: sum(fixed(g, m) for g in sample) for m in (2, 7, 8, 9)}
    num_trans = (5 * len(sample) - returns[8]) // 5
    assert num_trans == sum(a == 1 and b != 0 for a, b in sample)
    assert (returns[7] - len(sample) + num_trans) // 4 == sample.count(identity)
    assert (returns[2] - returns[7]) // 4 == sum(a == 4 for a, b in sample)
    assert returns[7] == returns[9]
    for a, c in product(range(1, 5), repeat=2):
        if a != c:
            assert len({((a*x+b) % 5, (c*x+b) % 5)
                        for x, b in product(range(5), repeat=2)}) == 25
    for n in (1, 2, 3):
        total = 0
        for word in product(group, repeat=n):
            if any(word == word[:d] * (n // d)
                   for d in range(1, n) if n % d == 0):
                continue
            g = identity
            for letter in word:
                g = compose(g, letter)
            total += fixed(g, 1) - 1
        assert total == primitive_power(n)
    assert [primitive_power(n) for n in (7, 8, 9)] == [0, -160000, 0]
    counts = [primitive_power(8 // d, d) for d in (1, 2, 4, 8)]
    assert counts == [-160000, 158800, 1140, 60]
    print("Length-eight contributions by repetition count 1, 2, 4, 8:", counts)
    print("Twice the mean fourth trace at orders 7, 8, 9:",
          [3 * comb(n, 4) for n in (7, 8, 9)])

"""Finite controls for research/gilbreath-signed-prime-blocks.md.
Only consecutive blocks are enumerated. No asymptotic threshold is inferred.
"""

from collections import defaultdict
from math import gcd, isqrt


def check(ok):
    if not ok:
        raise AssertionError("failed signed-row control")


def least_prime(n):
    for d in range(2, isqrt(n) + 1):
        if n % d == 0:
            return d
    return n


def lists(limit):
    # 1 survives every cutoff. Even the smallest cutoff here removes 2.
    factors = {x: least_prime(x) for x in range(2, limit + 1)}
    primes = tuple(x for x, d in factors.items() if x == d)
    yield 0, primes[2:]
    for z in primes:
        yield z, (1,) + tuple(x for x, d in factors.items() if d > z)


def windows(word, length):
    for i in range(len(word) - length + 1):
        yield word[i:i + length]


def key(word):
    g = [abs(a - b) // 2 for a, b in zip(word, word[1:])]
    row = [b - a for a, b in zip(g, g[1:])]
    common = gcd(*row) or 1
    return tuple(x // common for x in row)


def affine(source, target):
    # Independent test from distances, with no primitive-row normalization.
    # f_i - f_0 = scale * (g_i - g_0) for some strictly positive scale.
    x0 = source[1] - source[0]
    y0 = abs(target[1] - target[0])
    u = v = 0
    for i in range(1, len(source) - 1):
        x = source[i + 1] - source[i] - x0
        y = abs(target[i + 1] - target[i]) - y0
        if not x and not y:
            continue
        if x * y <= 0:
            return False
        if not u:
            u, v = x, y
        if x * v != y * u:
            return False
    return True


def independent():
    (_, source), *targets = lists(71)
    targets.insert(0, (0, source))
    tested = 0
    for m in range(3, len(source) + 1):
        for p in windows(source, m):
            src = key(p)
            for _, target in targets:
                for raw in windows(target, m):
                    for q in (raw, raw[::-1]):
                        check(affine(p, q) == (src == key(q)))
                        tested += 1
    print("all pairs to 71", tested)


def census(limit):
    (_, source), *targets = lists(limit)
    targets.insert(0, (0, source))
    primes = set(source)
    records = {}
    for m in range(3, len(source) + 1):
        table = defaultdict(list)
        for p in windows(source, m):
            table[key(p)].append(p)
        counts = [0, 0, 0, 0]
        for z, target in targets:
            for raw in windows(target, m):
                for q in (raw, raw[::-1]):
                    for p in table.get(key(q), ()):
                        if q == p:
                            counts[0] += 1
                            continue
                        rev = q[0] > q[1]
                        counts[1 + rev] += 1
                        records["rough"] = (m, z, p, q)
                        if all(x in primes for x in raw):
                            # As a nontrivial rough list cannot have a label
                            # in [2,z], it contains all intervening primes.
                            counts[3] += 1
                            records["prime"] = (m, z, p, q)
        print("length, identical, forward, reverse, prime subset", m, *counts)
        check(counts[0] > 0)
        if not counts[1] + counts[2]:
            # Every longer match has a matching prefix and suffix of
            # length m (iteratively). Inequality persists in one of them.
            break
    for kind in ("prime", "rough"):
        print(kind, records[kind])
        m, z, p, q = records[kind]
        check(p != q and affine(p, q) and len(p) == m == len(q))
    return records


if __name__ == "__main__":
    check(key((5, 7, 11)) == key((11, 13, 17)))
    check(key((5, 7, 11)) != key((17, 13, 11)))
    check(key((5, 7, 11, 17)) == key((1, 7, 17, 31)))  # scale 2, drift 1
    check(key((3, 5, 7)) == (0,) != key((5, 7, 11)))
    independent()
    result = census(1000)
    check(result["prime"][0] == 12 and result["rough"][0] == 26)
    (_, primes), *targets = lists(1000)
    p = tuple(x for x in primes if 137 <= x <= 193)
    check(len(p) == 12 and affine(p, p[::-1]))
    p = tuple(x for x in primes if 11 <= x <= 113)
    q = tuple(x for x in dict(targets)[7] if 851 <= x <= 953)
    check(len(p) == len(q) == 26 and affine(p, q))
    check(all(b == a + 840 for a, b in zip(p, q)))

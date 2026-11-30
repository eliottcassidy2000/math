"""Exact checks for reflected table observations of signed accelerated Collatz words."""

from collections import Counter
from itertools import product
from math import gcd


def observations(q, start, word):
    alpha = pow(2, -1, q)
    x = start
    record = []
    for k, sign in word:
        y = (3 * x + sign) * pow(2, -k, q) % q
        record.append((x * y % q, (alpha - x) * (alpha - y) % q))
        x = y
    return tuple(record)


def signature(q, word):
    g = gcd(q, *(2**k + 3 for k, _ in word))
    varying_sign = len({sign for _, sign in word}) > 1
    if varying_sign:
        return g, 0, 1

    remaining, order = q, g
    maximum = 1
    units_weighted_by_order = q
    p = 3
    while remaining > 1:
        if p * p > remaining:
            p = remaining
        e = a = 0
        while remaining % p == 0:
            remaining //= p
            e += 1
        while order % p == 0:
            order //= p
            a += 1
        if a:
            maximum *= p ** min(a, e // 2)
            if e % 2 and 2 * a > e:
                maximum *= 2
            units_weighted_by_order = units_weighted_by_order // p * (p + a * (p - 1))
        p += 2
    return g, (units_weighted_by_order - q) // 2, maximum


def test(q, word):
    alpha = pow(2, -1, q)
    words = [observations(q, x, word) for x in range(q)]
    paired = Counter(words)
    sums = [tuple((alpha + (p - r) * 2) % q for p, r in frame) for frame in words]
    g, pairs, largest = signature(q, word)
    assert set(Counter(sums).values()) == {g}
    assert max(paired.values()) == largest
    assert sum(n * (n - 1) // 2 for n in paired.values()) == pairs
    for i in range(len(word) - 1):
        if word[i][1] != word[i + 1][1]:
            thin = {(sums[x], (frame[i + 1][0] - frame[i][0]) % q)
                    for x, frame in enumerate(words)}
            assert len(thin) == q
    return pairs, largest


if __name__ == "__main__":
    menu = ((1, 1), (2, 1), (3, 1), (5, 1), (2, -1), (5, -1))
    checked = 0
    for q in range(3, 106, 2):
        for length in (1, 2, 3):
            for word in product(menu, repeat=length):
                test(q, word)
                checked += 1
    for q, k in ((7, 2), (21, 2), (49, 2), (343, 17), (35, 1)):
        print("modulus", q, "valuation", k, "collision pairs and largest fibre",
              test(q, ((k, 1),)))
    print("word/modulus cases checked", checked)

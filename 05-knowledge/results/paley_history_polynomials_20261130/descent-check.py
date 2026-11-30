"""Check the descent identities by enumerating labelled orderings."""
from itertools import permutations
from math import factorial
from seam import extend, paley


def descent(rows):
    counts = [0] * len(rows)
    for word in permutations(range(len(rows))):
        backwards = sum(1 - ((rows[i] >> j) & 1) for i, j in zip(word, word[1:]))
        counts[backwards] += 1
    return counts


def subtract(left, right):
    return [a - b for a, b in zip(left, right)]


def reversal_gain(base, x, y):
    first_card = extend(base, x)
    return subtract(descent(extend(first_card, y)),
                    descent(extend(first_card, y | (1 << len(base)))))


def double_zero(poly):
    result = [0] * (len(poly) + 2)
    for i, val in enumerate(poly):
        result[i] += val
        result[i + 1] -= 2 * val
        result[i + 2] += val
    return result


def imbalance(base, x, y):
    return sum(((x >> i & 1) * (y >> j & 1) - (y >> i & 1) * (x >> j & 1))
               for i, row in enumerate(base) for j in range(len(base)) if row >> j & 1)


def check(base, contacts, symmetric):
    n = len(base)
    if symmetric:
        reference = reversal_gain(base, 0, 1)
        flipped = list(base)
        flipped[0] ^= 1 << 1
        flipped[1] ^= 1
        lifted = double_zero(subtract(descent(flipped), descent(base)))
    for x, y in contacts:
        gain = reversal_gain(base, x, y)
        weight_diff = y.bit_count() - x.bit_count()
        assert sum(gain) == sum(i * c for i, c in enumerate(gain)) == 0
        assert sum(i * (i - 1) // 2 * c for i, c in enumerate(gain)) == 2 * factorial(n) * weight_diff
        if symmetric:
            cross = imbalance(base, x, y)
            assert gain == [weight_diff * a + cross * b for a, b in zip(reference, lifted)]


if __name__ == '__main__':
    for n in range(1, 4):
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for orientation in range(1 << len(edges)):
            rows = [0] * n
            for k, (i, j) in enumerate(edges):
                if orientation >> k & 1:
                    i, j = j, i
                rows[i] |= 1 << j
            check(rows, ((x, y) for x in range(1 << n) for y in range(1 << n)), rows == paley(3))
    triangle = extend(paley(3), 1)
    lower, upper = descent(extend(triangle, 2)), descent(extend(triangle, 10))
    assert lower == [11, 34, 30, 34, 11] and upper == [13, 26, 42, 26, 13]
    assert [sum(c * 2**i for i, c in enumerate(poly)) for poly in (lower, upper)] == [647, 649]
    print('Two completions above P3', lower, upper)
    check(paley(7), [(0, 1), (1, 2), (7, 41), (7, 90)], True)
    print('All labelled bases through order 3 and four P7 contact pairs passed')

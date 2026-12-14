"""Integer checks for GILBREATH-ARITHMETIC-TURNS.md. No asymptotic tests."""

from collections import Counter
from itertools import product
from math import gcd, isqrt


def difference(row):
    return tuple(abs(a - b) for a, b in zip(row, row[1:]))


def apex(row):
    while len(row) > 1:
        row = difference(row)
    return row[0]


def profiles():
    # L=M=8 and base-2 log prices. Generate all paths by appending each
    # newly exposed value at the side named by the next direction.
    width = 8
    total = 0
    for length in range(1, 5):
        for directions in product((0, 1), repeat=length):
            counts = Counter()
            for word in product(range(1, width + 1), repeat=length + 1):
                known = word[:1]
                profile = []
                for step, left in enumerate(directions, 1):
                    new = word[step:step+1]
                    sibling = new + known[:-1] if left else known[1:] + new
                    known = new + known if left else known + new
                    denominator = (apex(sibling) + 1) << (step - 1)
                    price = max(0, (width // denominator).bit_length() - 1)
                    profile.append(price)
                counts[tuple(profile)] += 1
                total += 1
            for profile, count in counts.items():
                assert count * 2**sum(profile) <= width**(length + 1)
    assert total == sum(2**k * width**(k + 1) for k in range(1, 5))
    return total


def actual_winner():
    primes = [p for p in range(5483, 5642)
              if all(p % k for k in range(2, isqrt(p) + 1))]
    gaps = tuple((b - a) // 2 for a, b in zip(primes, primes[1:]))
    assert gaps == (9, 1, 2, 6, 1, 3, 2, 13, 3, 3, 2, 4, 5, 16, 8, 1)
    rows = [gaps]
    while len(rows[-1]) > 1:
        rows.append(difference(rows[-1]))
    cut_gcd = [gcd(*row) for row in rows]
    assert cut_gcd == [1] * 13 + [3] * 3
    column = 0
    previous = None
    payments = {}
    selected, unpaid = [], []
    for j in range(len(rows) - 1, 0, -1):
        x, y = rows[j - 1][column:column + 2]
        assert x != y
        right = x < y
        turn = previous is not None and right != previous
        payments[j] = min(x, y)
        if (max(x, y) if turn else min(x, y)) % 2:
            selected.append(j)
            if payments[j] == 0:
                unpaid.append(j)
        column += int(right)
        previous = right
    assert column == 7 and rows[-1] == (3,)
    assert {j: m for j, m in payments.items() if m} == {1: 3, 3: 1, 10: 2, 12: 2, 13: 2}
    assert unpaid[::-1] == [4, 6, 8, 14]
    weights = [sum((j ^ (j << 1)).bit_count() // 2 for j in indices)
               for indices in (selected, unpaid)]
    assert weights == [7, 4]
    return payments, unpaid[::-1], weights


if __name__ == "__main__":
    print("word and direction pairs", profiles())
    print("actual prime winner", actual_winner())

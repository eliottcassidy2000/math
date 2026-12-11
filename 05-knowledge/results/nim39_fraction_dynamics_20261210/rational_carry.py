"""Exact two-bit transfer, arithmetic-carry Gram and marked rational section counts.

Run python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/rational_carry.py
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations


def code(address, width):
    word = 0
    for index in range(width):
        if address & 1:
            word |= 1 << index
            address = 3 * address + 1
        address //= 2
    return word, address


def affine_table(width, denominator, intercept):
    modulus = 1 << width
    inverse = pow(denominator, -1, modulus)
    return [code(((x + intercept) * inverse) % modulus, width)[0]
            for x in range(modulus)]


def walsh_numerators(table):
    size = len(table)
    rows = []
    for output_mask in range(size):
        row = [(-1) ** ((value & output_mask).bit_count()) for value in table]
        step = 1
        while step < size:
            for start in range(0, size, 2 * step):
                for index in range(start, start + step):
                    lhs, rhs = row[index], row[index + step]
                    row[index], row[index + step] = lhs + rhs, lhs - rhs
            step *= 2
        rows.extend(row)
    return rows


def check_four_corner_transfer(width):
    sections = [affine_table(width - 2, d, b) for d, b in [(3, 1), (1, 1), (9, 0)]]
    native = walsh_numerators(affine_table(width, 9, -2))
    high = list(map(walsh_numerators, sections))
    # The full-width integer transform has a size four times the high one.
    formula = sum((2*a+b+c)**4 + (2*a-b-c)**4 + 2*(b-c)**4
                  for a, b, c in zip(*high))
    assert sum(v**4 for v in native) == 4 * formula


@cache
def carry_gram(first, second):
    if first > second:
        return carry_gram(second, first)
    if first == 0:
        return Fraction(second == 0)
    if first % 2 != second % 2:
        return Fraction(0)
    if first == second == 1:
        return Fraction(1, 3)
    if first % 2 == 0:
        return carry_gram(first // 2, second // 2)
    return sum(carry_gram(i, j) for i in (first // 2, (first + 1) // 2)
               for j in (second // 2, (second + 1) // 2)) / 4


def inverse_square_sum(width, inverse_offset=2, marked=False, two_flip_only=False):
    size = 1 << width
    target_mask = 1 + size // 2
    groups = defaultdict(list)
    for address in range(size):
        word, endpoint = code(address, width)
        weight = word.bit_count()
        if marked and weight != 2:
            continue
        groups[weight, endpoint % (3 ** max(0, weight - 2))].append(
            (word, address, endpoint))

    bins = defaultdict(lambda: defaultdict(int))
    for (weight, residue), members in groups.items():
        for (w, a, t), (v, b, u) in combinations(members, 2):
            output_xor = w ^ v
            if (marked or two_flip_only) and output_xor != target_mask:
                continue
            first = (9 * a + inverse_offset) % size
            second = (9 * b + inverse_offset) % size
            signed_gap = 9 * (b - a) + 9 * size * (t - u) // 3**weight
            carry, remainder = divmod(first + signed_gap - second, size)
            assert remainder == 0 and abs(carry) <= 9
            bins[output_xor, first ^ second][abs(carry)] += 2
    result = Fraction(0)
    for counts in bins.values():
        result += sum(n * m * carry_gram(i, j) for i, n in counts.items()
                      for j, m in counts.items())
    return result / size**2


if __name__ == '__main__':
    for h in range(2, 8):
        check_four_corner_transfer(h)
    for h in range(3, 13):
        competitor = 2 + 2**(h-1)
        gap = inverse_square_sum(h, 2, True) - inverse_square_sum(h, competitor, True)
        expected = Fraction(1, 24) if h == 3 else Fraction(8*(h-3), 3*4**h)
        assert gap == expected
        full_true = inverse_square_sum(h, 2, two_flip_only=True)
        full_other = inverse_square_sum(h, competitor, two_flip_only=True)
        exact_count = {3: 1, 4: 1, 5: 3, 6: 7}.get(h, h**2//4 + h//2 - 6)
        assert full_true - full_other == Fraction(8 * exact_count, 3 * 4**h)
        if h == 3:
            assert (full_true, full_other) == (Fraction(1, 12), Fraction(1, 24))
    for h in (2, 3, 4, 7, 11):
        value = inverse_square_sum(h)
        print(f'width={h} all-row squared mass={value} ({float(value):.9f})')
    assert value == Fraction(3696247, 3145728)

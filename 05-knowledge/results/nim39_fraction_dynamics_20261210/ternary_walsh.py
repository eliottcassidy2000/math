"""Exact reverse-column squares and signed bucket transfer for ordinary Collatz.

  python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/ternary_walsh.py 14 19
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from itertools import combinations


def word_buckets(depth):
    buckets = defaultdict(list)
    for address in range(1 << depth):
        word = 0
        endpoint = address
        for bit in range(depth):
            if endpoint & 1:
                word |= 1 << bit
                endpoint = 3 * endpoint + 1
            endpoint //= 2
        buckets[word.bit_count(), endpoint].append(word)
    return buckets


def signed_transfer(depth, character):
    current = {(0, 0): 1}
    for bit in range(depth):
        following = defaultdict(int)
        sign = -1 if character & (1 << bit) else 1
        for (weight, target), coefficient in current.items():
            modulus = 3 ** weight
            even = (target + (target & 1) * modulus) // 2
            lifted_odd = target + (1 - (target & 1)) * modulus
            odd = (3 * lifted_odd + 1) // 2
            following[weight, even] += coefficient
            following[weight + 1, odd] += sign * coefficient
        current = following
    return current


def walsh_check(depth):
    buckets = word_buckets(depth)
    width = 1 << depth
    for character in range(width):
        computed = signed_transfer(depth, character)
        for key, words in buckets.items():
            expected = sum((-1) ** ((w & character).bit_count()) for w in words)
            assert computed[key] == expected


def boolean_failure(depth, require_both=False):
    # Each tuple is an oriented pair of raw addresses and its parity words.
    groups = defaultdict(list)
    endpoint_from_word = {}
    for address in range(1 << depth):
        value = address
        word = 0
        for bit in range(depth):
            if value & 1:
                word |= 1 << bit
                value = 3 * value + 1
            value //= 2
        key = (word.bit_count(), value)
        endpoint_from_word[word] = key
        groups[key].append((address, word))

    edits = defaultdict(list)
    for group in groups.values():
        for (a, w), (b, z) in combinations(group, 2):
            edits[a ^ b, w ^ z].extend([(a, b, w, z), (b, a, z, w)])
    for bank in edits.values():
        for (a, b, w, z), (c, d, u, v) in combinations(bank, 2):
            if len({a, b, c, d}) < 4:
                continue
            or_fails = endpoint_from_word[w | u] != endpoint_from_word[z | v]
            and_fails = endpoint_from_word[w & u] != endpoint_from_word[z & v]
            if or_fails and (and_fails or not require_both):
                return a, b, c, d
    return None


def column_squares(depth):
    width = 1 << depth
    counts = [0] * width
    for words in word_buckets(depth).values():
        for first, second in combinations(words, 2):
            counts[first ^ second] += 2
    total = sum(count * count for count in counts)
    shell = sum(count * count for count in counts[width // 2:])
    return Fraction(total, width * width), Fraction(shell, width * width)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('depths', nargs='*', type=int, default=[8, 14])
    args = parser.parse_args()
    for h in range(1, 8):
        walsh_check(h)
    assert all(boolean_failure(h) is None for h in range(1, 9))
    assert boolean_failure(9) == (196, 204, 197, 205)
    assert boolean_failure(11, require_both=True) == (11, 14, 1907, 1910)
    for h in args.depths:
        if h < 1:
            parser.error('depths must be positive')
        total, shell = column_squares(h)
        print(f'h={h} total={total} ({float(total):.10f}) '
              f'shell={shell} ({float(shell):.10f})')

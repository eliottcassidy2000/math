"""T(2,11) branch-set and field encodings, all trace fibers, and a one-crossing braid receipt."""
from collections import Counter, defaultdict
from functools import reduce
from operator import xor

MODULUS = (1 << 11) - 1  # 1+t+...+t^10, irreducible over F_2
ROOT = 2


def multiply(left, right):
    result = 0
    while right:
        if right & 1:
            result ^= left
        right >>= 1
        left <<= 1
        if left & (1 << 10):
            left ^= MODULUS
    return result


def power(value, exponent):
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(result, value)
        value = multiply(value, value)
        exponent >>= 1
    return result


def quintic_trace(value):
    assert power(value, 32) == value
    bit = reduce(xor, (power(value, 1 << i) for i in range(5)))
    assert bit in (0, 1)
    return bit


def field_census():
    branch = [power(ROOT, j) for j in range(11)]
    assert len(set(branch)) == 11 and power(ROOT, 11) == 1
    periods = [branch[j] ^ branch[-j] for j in range(1, 6)]
    mask_of = {reduce(xor, (periods[i] for i in range(5) if m & (1 << i)), 0): m
               for m in range(32)}
    assert len(mask_of) == 32 and mask_of[1] == 31
    by_mask = defaultdict(Counter)
    seen = set()
    for bits in range(1 << 11):
        size = bits.bit_count()
        if size % 2:
            continue
        z = reduce(xor, (branch[j] for j in range(11) if bits & (1 << j)), 0)
        assert z not in seen
        seen.add(z)
        z_bar = power(z, 32)
        q = (size // 2) % 2
        assert quintic_trace(multiply(z, z_bar)) == q
        by_mask[mask_of[z ^ z_bar]][q] += 1
    assert len(seen) == 1024
    assert all(by_mask[m] == Counter({0: 16, 1: 16}) for m in range(31))
    assert by_mask[31] == Counter({1: 32})
    print('quadratic values by mask: 0..30 -> (16,16), 31 -> (0,32)')
    print('all classes:', sum(row[0] for row in by_mask.values()), 'even,',
          sum(row[1] for row in by_mask.values()), 'odd')


def braid_move(word, position):
    i = position - 1
    block = word[i:i+3]
    assert block in ('aba', 'bab')
    return word[:i] + {'aba': 'bab', 'bab': 'aba'}[block] + word[i+3:]


def crossing():
    word = 'ab' * 5
    for position in (2, 5, 3, 8, 6, 4):
        word = braid_move(word, position)
    assert word == 'aaaabaabba' and word[7:9] == 'bb'
    after = word[:7] + word[9:]
    assert after == 'aaaabaaa'
    print('3-braid:', word, '->', after, '-> closure of a^7')


if __name__ == '__main__':
    field_census()
    crossing()

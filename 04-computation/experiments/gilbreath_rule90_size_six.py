"""Exact checks for research/gilbreath-rule90-size-six-all-age-distribution.md."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product


def check(condition, *data):
    if not condition:
        raise AssertionError(data)


def dyadic_top(n):
    return 1 << (n.bit_length() - 1)


def multiplicity(r):
    q = dyadic_top(r)
    s = r & -r
    return (s - 1) * (2 * q // (s << bin(r).count("1")))


def histogram(length):
    """Positive and zero finite ages, including the all-zero front."""
    result = Counter({0: length + 1})
    for r in range(2, 2 * length, 2):
        q = dyadic_top(r)
        count = multiplicity(r) * ((length + q) // (2 * q))
        if count:
            result[r] = count
    return result


@lru_cache(None)
def front_word(m, r):
    """Little-endian bits of the infinite witness, which is eventually zero."""
    s = m & -m
    word = 1 << (m - 1)
    power = 1
    for h in range(r // s):
        if h & (m // s):
            word ^= power << (m + s - 1)
        # Over F_2, multiply by 1 + x^s to account for pair expansion.
        power ^= power << s
    return word


def predicted(length):
    """Map each front of finite age to its first age via the dyadic formula."""
    table = {0: 0}
    mask = (1 << length) - 1
    for m in range(1, length + 1):
        table[1 << (m - 1)] = 0
        for r in range(2, 2 * length, 2):
            q = dyadic_top(r)
            if m & r or (m & -m) >= (r & -r) or m // q >= length // q:
                continue
            word = front_word(m, r) & mask
            check(word not in table, "collision", length, m, r, word)
            table[word] = r
    return table


def direct_strip(seed):
    """Absolute differences with an infinite zero tail, no period assumption."""
    row = seed + (3,)
    word = 0
    for i in range(len(seed)):
        check(row[0] < 2, "early failure", seed, i)
        bit = row[len(seed) - i - 1]
        check(bit in (0, 1), "front cell", seed, i)
        word |= bit << i
        row = tuple(abs(a - b) for a, b in zip(row, row[1:] + (0,)))
    seen = set()
    while row not in seen:
        if row[0] > 1:
            return word, len(seen)
        seen.add(row)
        row = tuple(abs(a - b) for a, b in zip(row, row[1:] + (0,)))
    return word, None


def physical_check(max_length):
    total = 0
    for length in range(max_length + 1):
        table = predicted(length)
        words = set()
        for seed in product((0, 1), repeat=length):
            word, age = direct_strip(seed)
            check(word not in words, "front not injective", seed)
            words.add(word)
            if any(seed):
                z = seed[::-1].index(1)
                check((word & -word) == 1 << z, "left wall", seed, z, word)
            else:
                check(word == 0, "missing wall", seed, word)
            check(table.get(word) == age, "strip", seed, word, age)
        total += len(words)
    print("Physical left words checked through L =", max_length, "total =", total)


def finite_tail_check():
    total = 0
    for length in range(9):
        table = predicted(length)
        for seed in product((0, 1), repeat=length):
            word, _ = direct_strip(seed)
            age = table.get(word)
            for tail in product((0, 1, 2), repeat=4):
                run = next((i for i, x in enumerate(tail) if x), len(tail))
                target = length + age + 1 if age is not None and age <= run else None
                row = (1,) + tuple(2 * x for x in seed + (3,) + tail)
                failure = None
                for update in range(1, len(row)):
                    row = tuple(abs(a - b) for a, b in zip(row, row[1:]))
                    if row[0] != 1:
                        failure = update
                        break
                check(failure == target, "finite row", seed, tail, target, failure)
                total += 1
    print("Finite rows with four ternary right entries checked =", total)


def step(v, bit):
    out = []
    for x in v:
        bit = abs(bit - x)
        out.append(bit)
    return tuple(out)


def wall_product(length, z):
    m = z + 1
    result = Fraction(1)
    p = 2 * (m & -m)
    while p <= length:
        if not (m & p) and p * (1 + m // p) <= length:
            result *= 1 + Fraction(1, 1 << p)
        p *= 2
    return 2 * (result - 1)


def check_walls(length, actual, past):
    weights = Counter()
    for word, age in actual.items():
        if age:
            z = (word & -word).bit_length() - 1
            weights[z] += Fraction(2, 1 << age)
    for z in range(length + 1):
        check(weights[z] == wall_product(length, z), "wall product", length, z)
    h = dyadic_top(length)
    if h >= 2:
        first = Fraction(2, 3) * (1 - Fraction(1, 4 ** (h - 1)))
        check(weights[0] == first, "first wall", length)
    if h >= 4:
        next_two = Fraction(2, 15) * (1 - Fraction(1, 16 ** (h // 2 - 1)))
        check(weights[1] == weights[2] == next_two, "second walls", length)
    for z in range(length - h + 1):
        check(weights[z + h] == past[length - h][z], "wall shift", length, z)
    if length == h and h >= 4:
        check(weights[h // 2] != past[h // 2][0], "shift boundary", h)
    past.append(weights)


def rotated_check(max_length):
    # Nemenyi's exact period theorem allows a single fixed block for all levels.
    period = 1 << max_length.bit_length()
    survivors = {0: (3,) * period}
    walls = [Counter()]
    total = 0
    for length in range(1, max_length + 1):
        children = {}
        for word, v in survivors.items():
            for bit in (0, 1):
                w = step(v, bit)
                if max(w) >= 2:  # Binary parents have only binary children.
                    children[word | (bit << (length - 1))] = w
        actual = {word: (v.index(2) if word else 0) for word, v in children.items()}
        check_walls(length, actual, walls)
        check(actual == predicted(length), "front addresses", length)
        check(Counter(actual.values()) == histogram(length), "multiplicity", length)
        a = (length & -length).bit_length() - 1
        check(len(children) - len(survivors) == (3**a + 1) // 2, "increment", length)
        total += len(children)
        survivors = children
    print("Exact wall contributions and shifts through F =", len(walls))
    print("Rotated fronts checked through L =", max_length,
          "finite-age total for L >= 1 =", total)


def controls():
    # A legal-looking ternary word outside the reachable class has two colors.
    hostile = (0, 0, 2, 1, 2, 0)
    check([step(hostile, b).index(2) for b in (0, 1)] == [2, 4], "hostile")
    check(predicted(2) == {0: 0, 1: 0, 2: 0, 3: 2}, "short front")
    check(predicted(4)[0b1010] == 4, "paired expansion")
    p = sum(Fraction(count, 1 << (22 + r)) for r, count in histogram(22).items())
    check(p == Fraction(26993564653, 4503599627370496), "F=23", p)
    print("Hostile branches at ages 2 and 4, short controls passed, p6(23) =", p)


def limiting_ratio():
    cutoff = 80
    lower = 1 + sum(Fraction(multiplicity(r), dyadic_top(r) << (r + 1))
                    for r in range(2, cutoff + 1, 2))
    upper = lower + Fraction(1, 1 << (cutoff + 1))
    digits = 18
    scale = 10**digits
    integral = int(lower * scale)
    check(integral == int(upper * scale), "unresolved digits")
    print("Limiting ratio truncated to 18 decimal places =",
          f"{integral // scale}.{integral % scale:018d}")


if __name__ == "__main__":
    controls()
    physical_check(13)
    finite_tail_check()
    rotated_check(128)
    limiting_ratio()

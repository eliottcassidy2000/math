"""Fixed inverse parity-code derivative collisions via independent integer carries."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache


def collatz(n):
    return (3*n+1)//2 if n%2 else n//2


def parity_table(h):
    result = []
    for raw in range(1 << h):
        tail, word = raw, 0
        for j in range(h):
            word |= (tail % 2) << j
            tail = collatz(tail)
        result.append((word, tail))
    return result


def sections(s):
    r = s.bit_length()
    inverse = {word: (raw, word.bit_count(), tail)
               for raw, (word, tail) in enumerate(parity_table(r))}
    parts = []
    for word in range(1 << r):
        if word >= word ^ s:
            continue
        x, y = inverse[word], inverse[word ^ s]
        if x[1] < y[1]:
            x, y = y, x
        low = x[0] ^ y[0]
        multiplier = 3**(x[1]-y[1])
        offset = Fraction(x[2]-y[2], 3**y[1])
        parts.append((low, multiplier, offset))
    return parts


def pop_digit(q):
    bit = q.numerator % 2  # denominator is odd
    return bit, (q-bit)/2


@lru_cache(maxsize=None)
def joint_carry(h, a, b, other_a, other_b):
    paths = Counter({(0, 0): 1})
    for _ in range(h):
        digit, b = pop_digit(b)
        other_digit, other_b = pop_digit(other_b)
        new = Counter()
        for (u, v), count in paths.items():
            u += digit
            v += other_digit
            if (u-v) % 2:
                continue
            for x, y in ((0,0), (0,1), (1,0), (1,1)):
                new[(u+a*x)//2, (v+other_a*y)//2] += count
        paths = new
    return Fraction(sum(paths.values()), 4**h)


def predicted(h, s):
    parts = sections(s)
    total = sum(joint_carry(h-s.bit_length(), a, b, c, d)
                for first, a, b in parts for second, c, d in parts if first == second)
    return total / len(parts)**2


def direct(h, s):
    n = 1 << h
    inv = [None]*n
    for x, (q, _) in enumerate(parity_table(h)):
        inv[q] = x
    hist = Counter(inv[w] ^ inv[w ^ s] for w in range(n))
    return Fraction(sum(c*c for c in hist.values()), n*n), len(hist)


def carry_block(length, multiplier):
    n = 1 << length
    def count(c):
        hist = Counter((x ^ ((multiplier*x+c) % n), (multiplier*x+c)//n) for x in range(n))
        return sum(k*k for k in hist.values())
    return min(count(c) for c in range(n))


def main():
    for h in range(1, 10):
        for s in range(1, min(1 << h, 16)):
            assert direct(h, s)[0] == predicted(h, s)
    one, two = Fraction(1), Fraction(1,2)
    f1, f2 = 1, 2
    for h in range(2, 13):
        assert direct(h, 1) == (one, f1)
        one, two = two, (one+two)/4
        f1, f2 = f2, f1+f2
    minima = [carry_block(i, 3) for i in range(1, 9)]
    assert minima == [2, 4, 8, 18, 40, 88, 190, 412]
    assert carry_block(8, 1) == 1606
    print("Carry law matches all fixed masks 1 through 15 where available at depths 1 through 9.")
    print("Fibonacci support and collision recurrence verified at depths 2 through 12.")
    print("Minimum matching-output, matching-carry counts:", minima)


if __name__ == "__main__":
    main()

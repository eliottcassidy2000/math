"""Unit products and exact certificates for DECIMAL-ORDER.md."""
from collections import Counter
from itertools import product
from math import comb, prod
from decimal_sheets import LABEL, END, characters

Q = (1, 3, 9, 17, 19, 23, 31, 37)
A = dict(zip(Q, (0, 7, 2, 6, 1, 12, 2, 13)))
B = dict(zip(Q, (0, 15, 12, 2, 5, 14, 0, 3)))
C = ((0, 21, 29, 73), (0, 25, 115, 3), (0, 125, 81, 53))
PAIRS = {q: [(a, b) for a, b in product(range(4), repeat=2)
             if LABEL[a]*LABEL[b] % 40 == q] for q in Q}


def count(n, q):
    x, y, z = characters(q)
    b = x ^ y ^ z
    r = x + 2 * ((END.index(q % 10) // 2) ^ y)
    s = sum(comb(n, i) for i in range(r, n+1, 4))
    s += (r == 0) * (-1)**b + (r == n % 4) * (-1)**(b ^ y)
    return (s << n) // 4


def distribution():
    counts = Counter({1: 1})
    for n in range(1, 65):
        nxt = Counter()
        for q, c in counts.items():
            for u in LABEL:
                nxt[q*u % 40] += c
        counts = nxt
        for q in range(1, 40, 2):
            if q % 5:
                assert counts[q] == count(n, q)
        if n in (12, 13):
            print("length", n, "largest fiber", max(counts.values()))


class Units:
    def __init__(self, k):
        self.k = k
        self.mod = 10**k
        self.size = 5**(k-1)
        self.zlog = {pow(5, i, 2**k): i for i in range(2**(k-2))}
        self.jlog = {pow(3, i, 5**k): i for i in range(self.size)}

    def unit(self, q, z, j):
        assert z % 2 == characters(q)[2]
        m, n = 2**self.k, 5**self.k
        a = (-1)**(q//2) * pow(5, z, m)
        ell = j + self.size * (([1, 3, 4, 2].index(q % 5) - j) % 4)
        b = pow(3, ell, n)
        p = (a + m*((b-a)*pow(m, -1, n))) % self.mod
        assert p % 40 == q
        return p

    def read(self, p):
        q = p % 40
        z = self.zlog[(-1)**(p//2)*p % 2**self.k]
        n = 5**self.k
        for _ in range(4):
            if p % n in self.jlog:
                return q, z, self.jlog[p % n]
            p = p * pow(3, self.size, n) % n
        raise AssertionError("nonunit")


def head(units):
    length = units.k
    code = [[units.unit(q, characters(q)[2], d*4**i)
             for d, q in enumerate(LABEL)] for i in range(length)]
    for word in product(range(4), repeat=length):
        p = prod(row[d] for row, d in zip(code, word)) % units.mod
        q, z, j = units.read(p)
        assert tuple((j >> (2*i)) & 3 for i in range(length)) == word
        assert q == prod(LABEL[d] for d in word) % 40
        assert z == sum(d != 0 for d in word)
    print(length, "places, head words", 4**length)


def pair_unit(units, a, b, table, step):
    q = LABEL[a]*LABEL[b] % 40
    h = PAIRS[q].index((a, b))
    return units.unit(q, table[q] + step*h, 0)


def tail8(units):
    assert all(len(options) == 2 for options in PAIRS.values())
    lookup = {(a*b % 40, (A[a]+B[b]) % 16): (a, b) for a in Q for b in Q}
    assert len(lookup) == 64
    for word in product(range(4), repeat=4):
        p = 1
        for (a, b), table, step in zip((word[:2], word[2:]), (A, B), (16, 32)):
            u = pair_unit(units, a, 0, table, step)
            v = pair_unit(units, a, b, table, step)*pow(u, -1, units.mod) % units.mod
            assert (u % 40, v % 40) == (LABEL[a], LABEL[b])
            assert (a or u == 1) and (b or v == 1)
            p = p*u*v % units.mod
        q, z, j = units.read(p)
        assert j == 0
        s, t = lookup[q, z % 16]
        h = (z-A[s]-B[t]) % 64 // 16
        assert PAIRS[s][h % 2] + PAIRS[t][h // 2] == word
    print("eight places, 64 base pairs and 256 ordered tails passed")


def tail9(units):
    codes = [[units.unit(q, z, 0) for q, z in zip(LABEL, row)] for row in C]
    outputs = set()
    for word in product(range(4), repeat=3):
        p = prod(row[d] for row, d in zip(codes, word))
        q, z, j = units.read(p)
        assert j == 0
        outputs.add((q, z))
    assert len(outputs) == 64
    print("nine places, 64 independent tails passed")


if __name__ == "__main__":
    distribution()
    for precision, tail in [(8, tail8), (9, tail9)]:
        units = Units(precision)
        head(units)
        tail(units)


"""Evaluate triple-insertion cost and its Kloosterman formula on binary norm circles."""
from collections import Counter
from itertools import combinations

from petersen_circles import multiply, power


def test(m, modulus):
    q = 1 << m
    one = 1
    mul = lambda a, b: multiply(a, b, modulus)
    units = set()
    for x in range(1, q*q):
        units.add(power(x, q-1, modulus))
        if len(units) == q+1:
            break
    counts = Counter(a^b^c for a, b, c in combinations(units, 3))
    base = set()
    norms = []
    for x in range(q*q):
        norm = power(x, q+1, modulus)
        norms.append(norm)
        base.add(norm)
    assert len(base) == q
    inv = {x: power(x, q-2, modulus) for x in base if x}
    def sign(x):
        tr = 0
        for _ in range(m):
            tr ^= x
            x = mul(x, x)
        assert tr in (0, 1)
        return 1-2*tr
    char = {x: sign(x) for x in base}
    triple = {}
    for n in base - {0, one}:
        b = inv[1^n]
        a = mul(n, power(b, 4, modulus))
        kloosterman = sum(char[s^mul(a, inv[s])] for s in base if s)
        num = q+1 + char[b]*kloosterman
        assert num % 6 == 0 and (num-q-1)**2 <= 4*q
        triple[n] = num//6
    assert all(counts[z] == triple[n] for z, n in enumerate(norms) if n in triple)
    assert all(triple[n] == triple[inv[n]] if m%2 == 0
               else triple[n]+triple[inv[n]] == (q+1)//3 for n in triple)
    assert counts[0] == ((q+1)//3 if m%2 else 0)
    assert all(counts[u] == 0 for u in units)
    print(f'q={q} zero={counts[0]} ordinary costs across norms={dict(sorted(Counter(triple.values()).items()))}')


if __name__ == '__main__':
    for m, poly in ((1, 7), (2, 0x13), (3, 0x43), (4, 0x11b), (5, 0x409), (7, 0x402b), (8, 0x1100b)):
        test(m, poly)

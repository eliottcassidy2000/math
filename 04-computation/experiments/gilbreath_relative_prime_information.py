"""Exhaustive controls for relative prime information. Python 3.10 or newer."""
from collections import defaultdict
from math import comb, isqrt, gcd
from fractions import Fraction


def check(test, label="finite check"):
    if not test:
        raise ArithmeticError(label)


def sieve(n):
    t = bytearray(b"\1")*(n+1)
    t[:2] = bytes(2)
    for p in range(2, isqrt(n)+1):
        if t[p]:
            t[p*p::p] = bytes((n-p*p)//p+1)
    return [j for j in range(2, n+1) if t[j]]


def marks(p, k):
    def fl(u):
        return (isqrt(5*u*u)-u)//2
    return tuple(fl(1+(p << i))-(fl(p+1) << i) for i in range(1, k+1))


def triangle(values, hole):
    row = list(values)
    cols = [int(j == hole) for j in range(len(row))]
    signs = []
    depth = 0
    while len(row) > 1:
        d = [y-x for x, y in zip(row, row[1:])]
        sign = [(t > 0)-(t < 0) for t in d]
        signs.extend(sign)
        cols = [(s or 1)*(b-a) for a, b, s in zip(cols, cols[1:], sign)]
        row = list(map(abs, d))
        depth += 1
        for j, a in enumerate(cols):
            coeff = comb(depth, hole-j) if 0 <= hole-j <= depth else 0
            check((a-coeff) % 2 == 0)
    return tuple(signs), cols[0], row[0]


def xor_check(run):
    row = [p//2 for p in run]
    for d in range(1, len(run)):
        row = [abs(a-b) for a, b in zip(row, row[1:])]
        for j, x in enumerate(row):
            check(x % 2 == sum(run[j+u]//2 for u in range(d+1)
                               if u & d == u) % 2)


def test_information(primes):
    m, s = 4, 2
    runs = [primes[t:t+m] for t in range(len(primes)-m+1)]
    data = []
    for k in (3, 6, 9):
        words = defaultdict(set)
        for p in primes:
            c = marks(p, k)
            words[tuple(x % 2 for x in c)].add(c)
        check(max(map(len, words.values())) <= k+2)
        print("K, words, chambers, max fragments", k, len(words),
              sum(map(len, words.values())), max(map(len, words.values())))
    for v in runs:
        x = v[0]
        signs, a, h = triangle(v, s)
        check(a % 2 == 1)
        context = (v[1]-x, v[3]-x, tuple(z % 4 for z in v), signs)
        data.append((tuple(marks(z, 11) for z in v), context, v[s]-x, h))
    for k in (0, 1, 2, 4, 11):
        table = defaultdict(dict)
        for tags, key, t, h in data:
            obs = (tuple(c[:k] for c in tags), key)
            mapping = table[obs]
            check(mapping.setdefault(t, h) == h)
        check(all(len(set(v.values())) == len(v) for v in table.values()))
        nonunique = sum(len(v) > 1 for v in table.values())
        if k == 11:
            print("largest span", max(v[-1]-v[0] for v in runs))
            check(6*max(v[-1]-v[0] for v in runs) < 1 << k)
            check(not nonunique)
        print("m=4 K", k, "records", len(table), "ambiguous records", nonunique,
              "max choices", max(map(len, table.values())))
    # Exact agreement on all revealed data including every sign and mod-four
    # label, but different missing offset. Seek a changing and a constant apex.
    for m, s in ((4, 2), (5, 2)):
        obs = {}
        found = None
        for t in range(len(primes)-m+1):
            v = primes[t:t+m]
            signs, a, h = triangle(v, s)
            if 0 in signs or (a != 0) != (m == 4):
                continue
            key = (tuple(j-v[0] for i, j in enumerate(v) if i != s),
                   tuple((p % 4, marks(p, 1)) for p in v), signs)
            prev, prev_h = obs.setdefault(key, (v, h))
            if prev[s]-prev[0] != v[s]-v[0]:
                check((h != prev_h) == (a != 0))
                check(h-prev_h == a*(v[s]-v[0] - (prev[s]-prev[0])))
                found = (prev, v, a, prev_h, h)
                break
        print("strict witness", m, found)
        check(found is not None)
        actual = (found[0][0], found[1][0], *found[2:])
        expected = (1000723, 1013431, 1, 24, 16) if m == 4 else (1192039, 1283479, 0, 4, 4)
        check(actual == expected)


def orthogonality():
    basis = [7, 11, 13]
    offsets = [0, 2, 6]
    period = 7*11*13
    ds = [1, 7, 11, 13, 77, 91]
    moment = Fraction(0)
    for n in range(period):
        score = 0
        for d in ds:
            value = 1
            for q in basis:
                if d % q:
                    continue
                forbidden = {(-x) % q for x in offsets}
                b = Fraction(len(forbidden), q-len(forbidden))
                value *= -1 if n % q in forbidden else b
            score += value
        if all(gcd(n+x, period) == 1 for x in offsets):
            G = score
        moment += score**2
    check(moment == period*G)
    print("square sieve second moment", G)


if __name__ == "__main__":
    check(triangle([0, 2, 6, 14, 30], 2)[1] == 6)
    ps = sieve(2000000)
    for m in range(2, 11):
        for t in range(100):
            v = ps[1+t:1+t+m]
            xor_check(v)
            for s in range(1, m):
                triangle(v, s)
    retained = [p for p in ps if p >= 1000000]
    check(len(retained) == 70435)
    test_information(retained)
    orthogonality()

"""Independent scaled incidence and small Moore controls for decoder.py."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys

from decoder import (Rejected, bits, close, extend, finish, graph, reading,
                     split, U, Q, R, H)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moore57_exact_20261227"))
from check_decode import hs, table


def gf8(x, a):
    out = 0
    for _ in range(3):
        if a & 1:
            out ^= x
        x <<= 1
        if x & 8:
            x ^= 11
        a >>= 1
    return out


def incidence():
    # Points (x,y) over F7 x F8 with x restricted to the first 53 ring elements.
    columns = [0] * (Q * R)
    for x in range(H):
        for y in range(Q):
            for a in range(R):
                lo = (y % 8) ^ gf8(x % 8, a)
                hi = ((y // 8) + a * (x // 8)) % 7
                columns[Q * a + 8 * hi + lo] |= 1 << (x * Q + y)
    assert all(v.bit_count() == H for v in columns)
    assert all((a & b).bit_count() <= 1 for a, b in combinations(columns, 2))
    missing = [0] * (Q * H)
    for v in columns:
        for x in bits(v):
            missing[x] |= v ^ (1 << x)
    assert all(row.bit_count() == 208 for row in missing)
    return columns, missing


def check_incidence():
    columns, missing = incidence()
    # Both exceptional triples lie on columns 0 and 1. Same signs at
    # distance <=2 must not meet. Choose other coordinates by simple search.
    pairs = {}
    used = set()
    for i in [2, 5, 7, 1, 3, 4, 6]:
        base = (i * 7 + 1) * Q
        for a, b in combinations(range(base, base + Q), 2):
            pair = (b, a) if i == 5 else (a, b)
            if i in [2, 5, 7] and a == base and b == base + 1:
                if any(missing[v] & (1 << w) and v % Q != w % Q
                       for v in pair for w in used):
                    raise AssertionError("unwanted coincidence")
            elif any(missing[v] & (1 << w) for v in pair for w in used):
                continue
            pairs[i] = pair
            used.update(pair)
            break
        else:
            raise AssertionError("no clean placement")
    g, seed = reading(pairs, missing)
    f = {v: U[i] * (1 - 2 * t) for i, pair in pairs.items()
         for t, v in enumerate(pair)}
    tag = [sum(f.get(x, 0) for x in bits(v)) % 71 for v in columns]
    touched = {v for v in columns if any(x in f for x in bits(v))}
    assert touched == seed and tag[:2] == [0, 0]
    assert sum(t != 0 for t in tag) == len(seed) - 2
    assert all(g[x] == sum(t for t, a in zip(tag, columns) if a >> x & 1) % 71
               for x in range(H * Q))
    lines, full = close(seed, missing)
    assert lines == set(columns) and len(full) == H * Q
    # Three disjoint lines from distinct classes simulate an internal deficit.
    sample = next((a, b, c) for a, b, c in combinations(columns, 3)
                  if not (a & b or a & c or b & c)
                  and len({columns.index(v) // Q for v in (a, b, c)}) == 3)
    assert set(split(sum(sample), missing, H)) == set(sample)
    print("Incidence only, slots, zero triples, seeds, after intersections",
          len(full), 2, len(seed), len(lines))
    assert set(reading({7: pairs[7], 6: pairs[6]}, missing)[1]) <= lines
    corrupt = missing[:]
    x, y = next((x, v) for x, row in enumerate(corrupt) for v in bits(row))
    corrupt[x] ^= 1 << y
    corrupt[y] ^= 1 << x
    try:
        close(seed, corrupt)
    except Rejected:
        print("Deleted incidence edge rejected")
    else:
        raise AssertionError("undetected deletion")


def small_moore():
    good = 0
    g = hs()
    for root in range(50):
        full = table(g, root)
        for erased in combinations(range(7), 2):
            kept = [i for i in range(7) if i not in erased]
            data = {(i, j): full[kept[i], kept[j]] for i, j in combinations(range(5), 2)}
            lmat, missing = graph(data, 5, 6)
            lines = []
            for j in erased:
                for v in range(6):
                    a = 0
                    for k, i in enumerate(kept):
                        t = full[i, j].index(v) if i < j else full[j, i][v]
                        a |= 1 << (6 * k + t)
                    lines.append(a)
            out = finish(data, lmat, missing, lines, 5, 6, 2)
            assert all(out[k] == p for k, p in data.items())
            good += 1
    print("Hoffman-Singleton uncolored C,P and full-route checks", good)
    try:
        extend({a: list(range(56)) for a in combinations(range(53), 2)})
    except Rejected as exc:
        print("Constant matching rejection", exc)
    else:
        raise AssertionError("accepted triangles")


def bounds():
    prob = Fraction(12**4 * 11, 49 * 46 * 41 * 38 * 33)
    assert prob == Fraction(1728, 877933) < Fraction(1, 508)
    assert 3 * 17 <= 53 < 3 * 18 and 3 * 5 + 3 == 18
    for k in range(2, 5):
        assert 25 + k >= 8 + 5*k
        assert 18 + 2*k > 6*k
    for s in range(7, 13):
        d, m = divmod(s * (52-s), 208-s)
        cost = (208-s)*d*(d-1)//2 + d*m
        assert cost > 5*s*(s-1)//2
    assert 71 < Fraction(199*224, 623) < 72
    print("Stall bound", prob)


if __name__ == "__main__":
    bounds()
    check_incidence()
    small_moore()

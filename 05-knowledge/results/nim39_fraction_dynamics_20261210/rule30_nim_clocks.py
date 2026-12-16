"""Exact four-read clock checks. Python 3.10+, standard library."""
from collections import Counter
import hashlib
from itertools import combinations
from pathlib import Path
import sys


def require(ok):
    if not ok:
        raise ArithmeticError("clock certificate failed")


def rectangles(width, d, sparse=False):
    """One origin per rectangle. In sparse mode only two backgrounds."""
    for i in range(width-d):
        u = (1 << i) | (1 << (i+d))
        other = [j for j in range(width) if j not in (i, i+d)]
        pairs = combinations(other, 2) if sparse else ((other[0], l) for l in other[1:])
        for j, l in pairs:
            v = (1 << j) | (1 << l)
            free = ((1 << width)-1) ^ (u | v)
            background = 0 if sparse else free
            while True:
                for w in (0, 1 << j):
                    y = background | w | (1 << i)
                    yield y, y ^ u, y ^ v, y ^ u ^ v
                if not background:
                    break
                background = (background-1) & free


def projection(d, offsets):
    """Dimension on [0,512) after eliminating every higher address first."""
    basis = {}
    for rect in rectangles(10, d):
        mask = sum(1 << x for x in rect)
        for s in offsets:
            row = mask << s
            while row:
                j = row.bit_length()-1
                if j not in basis:
                    basis[j] = row
                    break
                row ^= basis[j]
    return 512 - sum(j < 512 for j in basis)


def witness(data, a, d):
    for s in (0, 3):
        for r in range(min(16, 1 << a)):
            for rect in rectangles(max(4, d+1), d, sparse=True):
                times = [r+((s+y) << a) for y in rect]
                if max(times) < (1 << 24) and sum(data[x] for x in times) % 2:
                    return s, r
    raise ArithmeticError((a, d))


def main():
    data = Path(sys.argv[1]).read_bytes()
    require(hashlib.sha256(data).hexdigest() ==
            "a442930e1399646559714be93c0bd6d803cbce84c5b712157aa2bb7235130837")
    hist = Counter(witness(data, a, d) for a in range(21) for d in range(1, 24-a))
    print("first successes", hist, sum(hist.values()))
    require(hist == {(0, 0): 264, (0, 1): 5, (0, 4): 1, (3, 0): 3})
    for d in range(1, 6):
        gaps = []
        for s in range(1, 16):
            k = (s & -s).bit_length()-1
            gap = projection(d, (0, s)) - ((1 << d)+k+2)
            require(gap > 0 if s == 1 << k else gap == 0)
            gaps.append(gap)
        triple = projection(d, (0, 1, 2)) - ((1 << d)+2)
        require(triple == 1)
        print("d", d, "excess dimensions", gaps, "triple", triple)


if __name__ == "__main__":
    main()

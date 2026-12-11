"""Plane preservation by cyclic Rule 30 on one row or independent rows."""
from collections import Counter
from fractions import Fraction
from itertools import combinations


def cyclic_rule(x,h):
    mask = (1 << h)-1
    left = ((x << 1) & mask) | (x >> (h-1))
    right = (x >> 1) | ((x & 1) << (h-1))
    return left ^ (x | right)


def row_counts(h):
    n = 1 << h
    values = [cyclic_rule(x,h) for x in range(n)]
    energy = same_direction = all_equal = 0
    for d in range(n):
        derivative = Counter()
        common = Counter()
        for x,v in enumerate(values):
            w = values[x ^ d]
            derivative[v ^ w] += 1
            if v == w:
                common[v] += 1
        energy += sum(count**2 for count in derivative.values())
        same_direction += sum(common.values())**2
        all_equal += sum(count**2 for count in common.values())
    straights = [2,2]
    for _ in range(2,h+1):
        straights.append(2*straights[-1]+2*straights[-2])
    assert energy == n*(straights[h]+2)
    return n, energy, same_direction, all_equal


def rows_result(h, rows):
    n, e, c, b = row_counts(h)
    addresses = n**rows
    nondegenerate = e**rows-3*c**rows+2*b**rows
    total = addresses*(addresses-1)*(addresses-2)
    assert nondegenerate % 24 == 0
    return (n,e,c,b), nondegenerate//24, total//24, Fraction(nondegenerate,total)


if __name__ == "__main__":
    for width, edges, expected in [(5,list(combinations(range(5),2)),0),
                                    (6,[(a,b) for a in range(3) for b in range(3,6)],224)]:
        directions = 0
        for u in range(1,1 << width):
            for v in range(1,1 << width):
                if u != v and all(((u >> a & v >> b) ^ (u >> b & v >> a)) & 1 == 0
                                  for a,b in edges):
                    directions += 1
        assert (1 << width)*directions//24 == expected
    for h, rows in ((3,1),(8,1),(8,8)):
        counts, surviving, total, prob = rows_result(h,rows)
        print(f"{rows} rows of {h} bits; local N,E,C,B={counts};",
              f"{surviving} / {total} planes; probability {float(prob):.12g}")

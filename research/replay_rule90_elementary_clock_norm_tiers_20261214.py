#!/usr/bin/env python3
"""Exact small-rank replay for the first elementary-clock norm tiers."""
from collections import Counter
from fractions import Fraction

def walsh(a):
    h = 1
    while h < len(a):
        for i in range(0, len(a), 2*h):
            for j in range(i, i+h):
                a[j], a[j+h] = a[j]+a[j+h], a[j]-a[j+h]
        h *= 2

def census(d):
    n = 1 << d
    count = Counter()
    for word in range(1 << (n-1)):
        a = [1] + [1-2*((word >> j) & 1) for j in range(n-1)]
        walsh(a)
        norm = Fraction(sum(map(abs, a)), n)
        if norm in (2, Fraction(5,2)):
            support = {i for i,x in enumerate(a) if x}
            center = max(support, key=lambda i: abs(a[i]))
            shifted = {i ^ center for i in support}
            assert len(support) == (4 if norm == 2 else 8)
            assert all(u ^ v in shifted for u in shifted for v in shifted)
        count[norm] += 1
    return count

if __name__ == "__main__":
    for d, expected in [(2,(4,4,0)),(3,(8,56,64)),(4,(16,560,1920))]:
        count = census(d)
        assert tuple(count[x] for x in (1,2,Fraction(5,2))) == expected
        print(d, sorted(count.items()))

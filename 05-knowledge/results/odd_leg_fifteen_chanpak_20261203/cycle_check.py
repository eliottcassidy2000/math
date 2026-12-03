"""Balanced color cuts in Petersen and Hoffman–Singleton. --histogram checks every labeling."""
from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moore_30240_two_center_function_20261203"))
from arith_check import hoffman_singleton


def transport(graph, root=0):
    fibers = [sorted(graph[head] - {root}) for head in sorted(graph[root])]
    tables = {}
    for i, j in combinations(range(len(fibers)), 2):
        dest = []
        for v in fibers[i]:
            contacts = graph[v].intersection(fibers[j])
            assert len(contacts) == 1
            dest.append(fibers[j].index(contacts.pop()))
        assert sorted(dest) == list(range(len(dest)))
        tables[i, j] = dest
        tables[j, i] = [dest.index(k) for k in range(len(dest))]
    return fibers, tables


def signs(q):
    return [tuple(1 if i in block else -1 for i in range(q))
            for block in combinations(range(q), q//2)]


def contrast(x, y, perm):
    return sum(a*y[j] for a,j in zip(x, perm))


def audit_triangle(tables, q):
    choices = signs(q)
    trace = 0
    for x, y, z in product(choices, repeat=3):
        trace += (contrast(x,y,tables[0,1]) * contrast(y,z,tables[1,2])
                  * contrast(z,x,tables[2,0]))
    assert Fraction(trace, len(choices)**3) == -Fraction(q, q-1)**3


def statistics(d):
    q = d-1
    return (Fraction(comb(d,2)*q, 2), Fraction(comb(d,2)*q*q, 4*(q-1)),
            Fraction(3*comb(d,3)*q**3, 4*(q-1)**3))


def histogram(d, tables):
    import numpy as np

    q = d-1
    choices = signs(q)
    count = len(choices)
    costs = {(i,j): np.array([[(q-contrast(x,y,tables[i,j]))//2 for y in choices]
                             for x in choices], dtype=np.int16)
             for i,j in combinations(range(d), 2)}
    # Broadcast the last four fibers. Complementing all colors doubles the first half of the cases.
    split = max(1, d-4)
    width = d-split
    tail_shape = (count,)*width
    tail_indices = list(np.ogrid[tuple(slice(count) for _ in range(width))])
    base = np.zeros(tail_shape, dtype=np.int16)
    for i,j in combinations(range(width), 2):
        base += costs[i+split,j+split][tail_indices[i], tail_indices[j]]
    bins = np.zeros(comb(d,2)*q+1, dtype=np.int64)
    for first in product(range(count//2), *(range(count) for _ in range(split-1))):
        start = sum(int(costs[i,j][first[i],first[j]]) for i,j in combinations(range(split), 2))
        values = base + start
        for j, idx in enumerate(tail_indices, split):
            incident = sum(costs[i,j][s] for i,s in enumerate(first))
            values += incident[idx]
        bins += 2*np.bincount(values.ravel(), minlength=len(bins))
    dist = {i:int(v) for i,v in enumerate(bins) if v}
    mean, var, third = statistics(d)
    assert sum(dist.values()) == count**d
    for power, predicted in [(1,0),(2,var),(3,third)]:
        assert sum(n*(e-mean)**power for e,n in dist.items()) == predicted*count**d
    print("degree", d, "cut: number of colorings", dist)
    return dist


def five_address_square():
    choices = list(map(frozenset, combinations(range(5), 2)))
    translation = lambda subset: frozenset((i+1) % 5 for i in subset)
    # Work with 5Z = 5 times the overlap minus 4, reducing only at the end.
    overlap = {(x,y): 5*len(x & y) - 4 for x,y in product(choices, repeat=2)}
    total = sum(overlap[x,y]*overlap[y,z]*overlap[z,w]*overlap[w,translation(x)]
                for x,y,z,w in product(choices, repeat=4))
    assert Fraction(total, (5*len(choices))**4) == -Fraction(3,10)**4


def main():
    five_address_square()
    vertices = list(combinations(range(5),2))
    petersen = [{j for j,w in enumerate(vertices) if set(v).isdisjoint(w)} for v in vertices]
    for leg, graph in [(3,petersen),(5,hoffman_singleton())]:
        d=(leg**2+3)//4
        fibers, tables = transport(graph)
        assert len(fibers) == d
        audit_triangle(tables, d-1)
        print("leg", leg, "mean, variance, central third moment", statistics(d))
        if "--histogram" in sys.argv:
            dist = histogram(d, tables)
            assert (min(dist), max(dist)) == {3:(2,6), 7:(42,90)}[d]
            if d == 7:
                assert dist[42] == 1140 and dist[90] == 5460
                assert sorted(dist) == [42, *range(46,88,2), 90]
    leg, d = 15, 57
    q, r, n = d-1, (leg-1)//2, d*(d-1)
    lower = Fraction(n,4)*(q-r+Fraction(1,leg))
    first_even = 2*(-(-lower//2))
    assert first_even == 39156 and n*(q+r+1)//4 == 51072
    assert comb(d,2)*24+26*(q-24) < first_even
    print("degree 57 conditional crossing bounds", first_even, 51072)


if __name__ == "__main__":
    main()

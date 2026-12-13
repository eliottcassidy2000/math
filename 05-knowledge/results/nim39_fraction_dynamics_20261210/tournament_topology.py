"""Exhaust the labeled tournament topology, triangle and score-cubic fibers."""
import argparse
from collections import defaultdict
from itertools import combinations
from math import comb


def triangle_max(size):
    return (size**3 - (1 if size % 2 else 4)*size)//24


def component_sizes(out):
    n = len(out)
    reach = [row | (1 << i) for i,row in enumerate(out)]
    for k in range(n):
        for i in range(n):
            if reach[i] & (1 << k):
                reach[i] |= reach[k]
    parts = set()
    for i in range(n):
        group = frozenset(j for j in range(n) if reach[i] >> j & reach[j] >> i & 1)
        parts.add(group)
    return tuple(sorted(map(len,parts)))


def topology_check(out, triangles):
    n = len(out)
    vertices = (1 << n)-1
    neighborhoods = [vertices]*n
    for tri in triangles:
        for v in range(n):
            if tri >> v & 1:
                neighborhoods[v] &= tri
    discrete = all(mask == 1 << v for v,mask in enumerate(neighborhoods))
    for w in range(n):
        union = 0
        for tri in triangles:
            if not tri >> w & 1:
                union |= tri
        if union != vertices ^ (1 << w):
            assert not discrete
            return discrete
    assert discrete
    return discrete


def count_automorphisms(out):
    n = len(out)
    degrees = [neighbors.bit_count() for neighbors in out]
    images = []

    def extend(unused):
        v = len(images)
        if v == n:
            return 1
        count = 0
        for w in range(n):
            if not (unused >> w & 1) or degrees[v] != degrees[w]:
                continue
            if any(((out[v] >> u) ^ (out[w] >> image)) & 1
                   for u, image in enumerate(images)):
                continue
            images.append(w)
            count += extend(unused ^ (1 << w))
            images.pop()
        return count

    return extend((1 << n) - 1)


def check_ternary_fiber():
    # The first tree and round tournaments with different symmetry orders.
    def tree(i, j):
        if i // 3 == j // 3:
            return (j - i) % 3 == 1
        return (j // 3 - i // 3) % 3 == 1

    def circular(i, j):
        return 1 <= (j - i) % 9 <= 4

    for rule, order in ((tree, 81), (circular, 9)):
        for size in (9, 18):
            def beats(i, j):
                if size == 9:
                    return rule(i, j)
                if i // 2 == j // 2:
                    return i < j
                return rule(i // 2, j // 2)

            out = [sum(1 << j for j in range(size) if beats(i, j)) for i in range(size)]
            scores = [2 * row.bit_count() - size + 1 for row in out]
            assert sum(s*s for s in scores) == (0 if size == 9 else 18)
            assert sum(s**3 for s in scores) == 0
            assert count_automorphisms(out) == order
    print("Ternary and round automorphism orders at 9 and 18 vertices:", 81, 9)


def check_eight_vertex_reversal():
    first, second = (0, 1, 2), (3, 4, 5)
    v, w = 6, 7
    out = [0] * 8

    def arc(a, b):
        out[a] |= 1 << b

    for group in (first, second):
        for i, a in enumerate(group):
            arc(a, group[(i + 1) % 3])
    for a in first:
        arc(a, v)
        arc(w, a)
        for b in second:
            arc(a, b)
    for b in second:
        arc(v, b)
        arc(b, w)
    arc(v, w)
    expected_scores = [3, 3, 3, -3, -3, -3, 1, -1]
    for reversed_triangle in (False, True):
        if reversed_triangle:
            for a, b in ((0, 3), (3, 7), (7, 0)):
                out[a] ^= 1 << b
                out[b] ^= 1 << a
        assert [2 * row.bit_count() - 7 for row in out] == expected_scores
        triangles = []
        for triple in combinations(range(8), 3):
            mask = sum(1 << i for i in triple)
            if all((out[i] & mask).bit_count() == 1 for i in triple):
                triangles.append(mask)
        assert len(triangles) == 14
        assert topology_check(out, triangles) == reversed_triangle


def audit(n):
    pairs = list(combinations(range(n),2))
    triples = [sum(1 << x for x in t) for t in combinations(range(n),3)]
    block_slices = defaultdict(set)
    count_slices = defaultdict(set)
    cubic_components = defaultdict(set)
    cubic_groups = defaultdict(set)
    for code in range(1 << len(pairs)):
        out = [0]*n
        for i,(a,b) in enumerate(pairs):
            if (code >> i) & 1:
                a,b = b,a
            out[a] |= 1 << b
        sizes = component_sizes(out)
        degrees = [x.bit_count() for x in out]
        triangles = [mask for mask in triples
                     if all((out[v]&mask).bit_count()==1 for v in range(n) if mask>>v&1)]
        c = len(triangles)
        assert c == comb(n,3)-sum(comb(d,2) for d in degrees)
        signed = [2*d-(n-1) for d in degrees]
        I,J = sum(r*r for r in signed),sum(r**3 for r in signed)
        discriminant = (n-2)**2*I**3 - n*(n-1)*J*J
        assert discriminant >= 0
        assert (discriminant==0) == (max(degrees.count(x) for x in degrees)>=n-1)
        if c==triangle_max(n) and n>=5:
            assert topology_check(out,triangles)
        else:
            topology_check(out,triangles)
        block_slices[sizes].add(c)
        count_slices[len(sizes)].add(c)
        cubic_components[I,J].add(len(sizes))
        if n<=5:
            automorphisms = count_automorphisms(out)
            cubic_groups[I,J].add(automorphisms)
    for sizes,cs in block_slices.items():
        assert cs==set(range(sum(m-2 for m in sizes if m>=3),
                             1+sum(triangle_max(m) for m in sizes)))
    assert set(count_slices) == set(range(1,n+1))-{n-1}
    for k,counts in count_slices.items():
        d=n-k
        assert counts==set(range(d-min(k,d//2),triangle_max(d+1)+1))
    assert any(len(v)>1 for v in cubic_components.values()) == (n==6)
    if n<=5:
        assert any(len(v)>1 for v in cubic_groups.values()) == (n==5)
    print(n, 1 << len(pairs), {k:(min(v),max(v)) for k,v in sorted(count_slices.items())})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('last',type=int,choices=range(3,7),default=6,nargs='?')
    check_eight_vertex_reversal()
    check_ternary_fiber()
    for size in range(3,parser.parse_args().last+1):
        audit(size)

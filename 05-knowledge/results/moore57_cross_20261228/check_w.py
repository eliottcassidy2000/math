"""One-leaf ordered quartet test. Standard library, Python 3.10 or newer."""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moore57_exact_20261227"))
from check_decode import hs


def test(w, n, colors=None, direct=None):
    v = range(n)
    pairs = tuple(permutations(v, 2))
    e = Counter()
    for (a, b), us in w.items():
        assert len(us) == n - 2
        assert {x for x, _ in us} == {y for _, y in us} == set(v) - {a, b}
        for z in us:
            assert (a, b) in w[z]
            if (a, b) < z:
                e[frozenset((a, b, *z))] += 1
    assert sum(e.values()) == n*(n-1)*(n-2)//2
    for t in combinations(v, 3):
        assert sum(e[frozenset((*t, d))] for d in v if d not in t) == 12
    # W^2 and W^3 by extension, with multiplicity.
    two = {u: Counter(z for t in w[u] for z in w[t]) for u in pairs}
    failures = 0
    for a, b in pairs:
        u = a, b
        three = Counter()
        for t in w[u]:
            three.update(two[t])
        for f, c in pairs:
            z = f, c
            err = (three[z] + 2*two[u][z] - (n-1)*(z in w[u]) -
                   n*(z == u) - (n-4) - (a == c) - (b == f))
            if z != u and z not in w[u]:
                failures += err % 71 != 0
            if colors is not None:
                assert err == 0
                r = n*(z == u) + 1 - (a == f) - (b == c) - two[u][z] - (z in w[u])
                assert r == (colors[u] == colors[z])
    if colors is None:
        assert failures
        return failures
    assert not failures
    s = sum(colors[a,b] == colors[b,a] for a, b in combinations(v, 2))
    qt = 0
    for block in combinations(v, 4):
        Q = frozenset(block)
        q = 0
        for f, c in pairs:
            if c in Q:
                m = sum(a in Q and b in Q for a, b in w[f,c])
                q += m*(m-1)//2
        qt += q
        assert (e[Q], q) == direct(Q)
    assert qt == n*(n-1)*(n-2) + (n-5)*(n*(n-1)//2 - s)
    return s, qt


def controls():
    n = 6
    v = range(n)
    g = hs()
    counts = Counter()
    for root in range(50):
        branches = {i: g[i] - {root} for i in g[root]}
        for r in branches:
            b = [branches[i] for i in sorted(branches) if i != r]
            for x in branches[r]:
                p = [next(iter(g[x] & a)) for a in b]
                cells = {(a, j): next(iter(g[p[a]] & b[j])) for a, j in permutations(v, 2)}
                lookup = {z: u for u, z in cells.items()}
                assert len(lookup) == n*(n-1)
                w = {u: {lookup[t] for t in g[z] if t in lookup} for u, z in cells.items()}
                colors = {u: next(iter(g[z] & branches[r])) for u, z in cells.items()}
                def direct(Q):
                    allowed = set().union(*(b[i] for i in Q))
                    marks = {p[i] for i in Q}
                    paths = [(h, h, h) for h in marks]
                    value = []
                    for j in range(1, 5):
                        paths = [(source, u, z) for source, prev, u in paths
                                 for z in g[u] & allowed if z != prev]
                        if j >= 3:
                            value.append(sum(z in marks and source < z for source, _, z in paths))
                    return tuple(value)
                counts[test(w, n, colors, direct)] += 1
    assert sum(counts.values()) == 50*7*6
    print("Hoffman-Singleton all root and leaf pairs, (s, sum q) histogram", sorted(counts.items()))
    print("Four-sets checked directly", sum(counts.values())*15)
    def factor(i, j):
        if max(i, j) == 5:
            return min(i, j)
        return 3*(i+j) % 5
    pairs = list(permutations(v, 2))
    bad = {u: {z for z in pairs if set(u).isdisjoint(z) and factor(*u) == factor(*z)}
           for u in pairs}
    print("Six labels, factorization design, ordered nonedge failures", test(bad, n))


def degree57():
    n = 56
    assert n*(n-1)*(n-2) == 166320
    assert 166320 + (n-5)*1540 == 244860
    assert 54**3 + 2*54**2 == 55*54 + 56 + 52*3080 + 110
    assert 54 - 2*55 - 54 + 1562*7 - 1353*8 == 0
    assert 1 + 110 + 54 + 1562 + 1353 == 3080
    assert [(54*t + 62) % 71 for t in (-1, 7, -8)] == [8, 14, 56]
    print("Degree 57 cubic and trace constants passed")


if __name__ == "__main__":
    degree57()
    controls()

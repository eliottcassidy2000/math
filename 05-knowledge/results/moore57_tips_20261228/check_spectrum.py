"""Exact local walk profiles and spectral constants for the degree 57 test."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations

COLORS = tuple(range(4))
ARMS = tuple(permutations(COLORS, 2))
EDGES = tuple((a, b) for a, b in combinations(ARMS, 2) if len(set(a + b)) == 4)
PAIR = {ab: 1 << i for i, ab in enumerate(combinations(ARMS, 2))}
assert len(EDGES) == 12


def renamed(edges, perm):
    def arm(x):
        return tuple(perm[i] for i in x)
    return tuple(sorted(tuple(sorted((arm(a), arm(b)))) for a, b in edges))


@lru_cache(None)
def partitions(stubs):
    """Blocks have distinct first coordinates and distinct second coordinates."""
    if not stubs:
        return [(0, 0)]
    first = stubs[0]
    out = []
    for k in range(min(3, len(stubs))):
        for subset in combinations(stubs[1:], k):
            block = (first,) + subset
            if any(len({x[t] for x in block}) != len(block) for t in (0, 1)):
                continue
            mask = sum(PAIR[ab] for ab in combinations(block, 2))
            remaining = tuple(x for x in stubs if x not in block)
            for rest, w in partitions(remaining):
                out.append((mask | rest, w + k*(k+1)//2))
    return out


def profiles(edges):
    nb = {x: set() for x in ARMS}
    for x, y in edges:
        nb[x].add(y)
        nb[y].add(x)
    if any(len(nb[x] & nb[y]) > 1 for x, y in PAIR):
        return None
    initial = sum(len(nb[x]) == 2 for x in ARMS)
    forbidden = sum(mask for (x, y), mask in PAIR.items()
                    if (nb[x] & nb[y]) or y in nb[x])
    choices = []
    for k in COLORS:
        stubs = tuple(x for x in ARMS if k not in x and
                      all(a[1] != k for a in nb[x]))
        choices.append([(m, w) for m, w in partitions(stubs) if not (m & forbidden)])
    result = set()

    def visit(depth, mask, weight):
        if depth == 4:
            result.add(weight)
            return
        for bits, cost in choices[depth]:
            if not bits & mask:
                visit(depth+1, mask | bits, weight+cost)

    visit(0, 0, initial)
    assert result
    return result


def census():
    ntotal = 0
    for e in range(10):
        count, q = 0, set()
        for sub in combinations(EDGES, e):
            if any(renamed(sub, p) < sub for p in permutations(COLORS)):
                continue
            result = profiles(sub)
            if result is not None:
                count += 1
                q.update(result)
        ntotal += count
        holes = sorted(set(range(min(q), max(q)+1)) - q)
        print("e", e, "graphs", count, "q", min(q), max(q), "except", holes,
              "deficit", 72 - 4*e - 2*max(q), 72 - 4*e - 2*min(q))
        assert 72 - 4*e - 2*max(q) >= 18
    assert ntotal == 177
    print("graphs", ntotal)


def constants():
    assert 4**221 < 71**72
    assert all(p*(66-p) - (2*p-4)*(50-p) <= 128 for p in range(2, 22))
    assert 169*Fraction(53, 56) > 159
    for d in range(-8, 10):
        # Check the polynomial identities on more inputs than their degrees.
        p1, p2, p3, p4 = d, d*d - 3, d**3 - 5*d, d**4 - 7*d*d + 6
        r, l = 56 - d - d*d, -1-d
        assert l*r**2 == -r**2 + r*(-51*p1 + p2 + p3 + 3)
        assert r**3 == r*(2818 - 102*p1 - 104*p2 + 2*p3 + p4)
        assert ((54*l + 62 - 14)*(54*l + 62 - 56) + 5*r) % 71 == 0
    n = 2968
    r, s, t, u, v = 212, 636, 1272, 2544, 5088
    assert 52*r*r == -r*r - 51*s + t + u + 3*r + 812*n
    assert r**3 == 2818*r - 102*s - 104*t + 2*u + v + 3072*n
    assert 52*r*r == 52*(56-52-52**2)**2 + 56*56 - 126936*n
    assert 52*(2*52 - 1) == 5356
    assert 600 - 2*5356 + 112*52 - 56 + 126936 == 122592
    assert 72 - 4*9 - 2*9 == 18
    assert 2968 - 224*(6+18)//2 == 280
    print("spectral, walk and lifting constants checked")


if __name__ == "__main__":
    constants()
    census()

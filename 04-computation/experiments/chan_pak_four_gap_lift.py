"""Finite certificates for four independently moving gaps in the +2 and x7 lift."""
from functools import lru_cache
from itertools import combinations
from math import gcd, prod

# (first spacer tag, g, d, low-core rows and contacts, high-core rows and contacts)
PAIRS = [
    (0, 17, 2, [246,252,216,241,224,196,128,0], 225, [222,252,248,240,224,193,128,0], 204),
    (0, 25, -2, [254,236,152,240,226,196,132,0], 116, [230,252,248,209,225,200,128,0], 112),
    (1, 131, -2, [254,156,56,240,224,194,6,68], 137, [234,156,185,240,225,194,134,0], 62),
    (0, 661, 8, [102,156,56,81,225,202,134,13], 133, [102,156,56,81,225,202,134,13], 152),
]
TERMINALS = [
    ([126,84,56,114,96,66,4], 118),
    ([126,84,56,114,32,66,20], 118),
    ([510,436,376,498,224,448,386,260,16], 502)
]


def profile(rows, contact):
    n = len(rows)
    allv = (1 << n)-1
    assert 0 <= contact <= allv
    assert all(0 <= a <= allv and not a >> i & 1 for i,a in enumerate(rows))
    assert all(((rows[i] >> j) ^ (rows[j] >> i)) & 1 for i,j in combinations(range(n), 2))
    back = [allv ^ (1 << i) ^ a for i,a in enumerate(rows)]

    def path_counts(graph):
        @lru_cache(None)
        def starts(mask, i):
            r = mask ^ (1 << i)
            if not r:
                return 1
            return sum(starts(r,j) for j in range(n) if (r & graph[i]) >> j & 1)
        return starts

    start, end = path_counts(rows), path_counts(back)
    g = sum(start(allv, i) for i in range(n))
    s = sum(end(allv, i) for i in range(n) if contact >> i & 1)
    t = sum(start(allv, i) for i in range(n) if not contact >> i & 1)
    f = p = q = 0
    k = g-s
    for a in range(1 << n):
        b = allv ^ a
        first = int(a == 0)+sum(end(a,i) for i in range(n) if a >> i & 1)
        last = int(b == 0)+sum(start(b,i) for i in range(n) if b >> i & 1)
        left = sum(end(a,i) for i in range(n) if (a & ~contact) >> i & 1)
        right = sum(start(b,i) for i in range(n) if (b & contact) >> i & 1)
        f += first*last
        p += first*right
        q += left*last
        k += (left+int(a == 0))*right
    return g, f, p, q, s, t, k


def main():
    j = prod(row[1] for row in PAIRS)
    steps = []
    ff = 1
    for tag,g,d,a,x,b,y in PAIRS:
        v, w = profile(a,x), profile(b,y)
        assert v[:4] == w[:4] and g == v[0]
        assert (v[6]-w[6])+(1-tag)*(v[4]-w[4]) == 2*d
        steps.append(-29*d*(j//g))
        ff *= v[1]
        print("pair", g, v, w)
    assert gcd(ff, 29*j) == 1
    for (rows, mask), expected in zip(TERMINALS, [(29,91,29,49), (29,91,29,51), (203,637,203,343)]):
        g, f, p, q, s, t, k = profile(rows, mask)
        assert (g,q,t,k) == expected
    assert j+sum(steps) == 1
    values = {sum(x for i, x in enumerate(steps+[j]) if mask >> i & 1)
              for mask in range(32)}
    assert len(values) == 32
    for i, g in enumerate([row[1] for row in PAIRS]+[29]):
        assert all((gcd(x, g) == 1 if i == h else x % g == 0)
                   for h, x in enumerate(steps+[j]))
    print("half steps", steps, j, "sum", j+sum(steps))


if __name__ == "__main__":
    main()

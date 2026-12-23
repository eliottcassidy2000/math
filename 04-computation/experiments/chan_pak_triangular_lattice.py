"""Integral contact lattice. Uses SymPy for integral Hermite normal form."""
from itertools import combinations, permutations
from math import comb
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form


def board(n, code=0):
    t = [0]*n
    for k, (i, j) in enumerate(combinations(range(n), 2)):
        if code >> k & 1:
            i, j = j, i
        t[i] |= 1 << j
    return t


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask -= bit


def paths(t):
    n = len(t)
    dp = [[0]*n for _ in range(1 << n)]
    for i in range(n):
        dp[1 << i][i] = 1
    for s in range(1, 1 << n):
        for i in bits(s):
            for j in bits(t[i] & ~s):
                dp[s | 1 << j][j] += dp[s][i]
    return dp


def profile(t):
    n = len(t)
    full = (1 << n)-1
    ends = paths(t)
    starts = paths([r ^ full ^ (1 << i) for i, r in enumerate(t)])
    p = (sum(ends[full])-1)//2
    w = []
    out = [0]*n
    for i, j in combinations(range(n), 2):
        twice = sum(ends[s][i]*starts[full ^ s][j]+ends[s][j]*starts[full ^ s][i]
                    for s in range(1, full))
        assert twice % 2 == 0
        w.append(twice//2)
        out[i if t[i] >> j & 1 else j] += twice//2
    return [p]+out[:-1]+w


def census(n):
    seen = set()
    pairs = list(combinations(range(n), 2))
    classes = 0
    examples = {23: set(), 25: set()}
    for code in range(1 << len(pairs)):
        if code in seen:
            continue
        classes += 1
        t = board(n, code)
        for order in permutations(range(n)):
            seen.add(sum(((t[order[j]] >> order[i]) & 1) << k
                         for k, (i, j) in enumerate(pairs)))
        full = (1 << n)-1
        h = [1]+[sum(row) for row in paths(t)[1:]]
        q = sum(h[s]*h[full ^ s] for s in range(full+1))
        p = (h[full]-1)//2
        cycles = 0
        for subset in combinations(range(n), 5):
            for rest in permutations(subset[1:]):
                seq = (subset[0],)+rest+(subset[0],)
                cycles += all(t[x] >> y & 1 for x, y in zip(seq, seq[1:]))
        if n == 6:
            cycles += 2*sum(h[s] == h[full ^ s] == 3 for s in range(full)
                            if s & 1 and s.bit_count() == 3)
        assert 2**(n-1)+2**(n-2)*p-q//2 == (6 if n % 2 else 12)*cycles
        assert sum(profile(t)[n:]) == q//2-h[full]
        if h[full] in examples:
            examples[h[full]].add(q//2-h[full])
    assert len(seen) == 1 << comb(n, 2)
    if n == 6:
        assert examples == {23: {113,125}, 25: {127}}
    print(n, "labelled parents", len(seen), "classes", classes)


def indices(n):
    pairs = list(combinations(range(n), 2))
    pos = dict(zip(pairs, range(len(pairs))))
    base = profile(board(n))
    # Any relabelled order difference telescopes through transitive swaps.
    def vector(order):
        location = [order.index(i) for i in range(n)]
        a = [base[i+1] if i < n-1 else 0 for i in location[:-1]]
        w = [base[n+pos[tuple(sorted((location[i], location[j])))]]
             for i, j in pairs]
        return [x-y for x, y in zip([0]+a+w, base)]
    generators = []
    for i in range(n-1):
        rest = [j for j in range(n) if j not in (i, n-1)]
        for k in (0, 1, n-2):
            x = vector(rest[:k]+[i,n-1]+rest[k:])
            y = vector(rest[:k]+[n-1,i]+rest[k:])
            generators.append([a-b for a,b in zip(x,y)])
    for i, j in combinations(range(2, n), 2):
        for u, v in ((i, j), (j, i)):
            quad = []
            for order in ([0, u, 1, v], [u, 0, 1, v], [0, u, v, 1], [u, 0, v, 1]):
                quad.append(vector(order+[x for x in range(n) if x not in order]))
            generators.append([a-b-c+d for a,b,c,d in zip(*quad)])
    for s in range(3, n+1):
        moved = profile(board(n, 1 << pos[0, s-1]))
        generators.append([x-y for x, y in zip(moved, base)])
        if s >= 5:
            basis = hermite_normal_form(Matrix(generators).T)
            t = s-(1-s%2)
            assert basis.is_square and abs(basis.det()) == 3*2**(n-t+1)
            print(n, "span at most", s, "index", abs(basis.det()))


if __name__ == "__main__":
    for raw, hp, W in ((81, 23, 113), (89, 25, 127)):
        u = profile(board(6, raw))
        assert 2*u[0]+1 == hp and sum(u[6:]) == W
    for n in (5, 6):
        census(n)
    for n in range(5, 9):
        indices(n)

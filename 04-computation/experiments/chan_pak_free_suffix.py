"""Exact second-apex suffix test at the prime in chan_pak_empty_center."""
from collections import Counter
from functools import lru_cache
from itertools import product

from chan_pak_empty_center import X, H, TERMINAL
from chan_pak_six_29 import components, canonical
from chan_pak_adaptive_gap import profile, covers
from chan_pak_two_apex_23_61 import OUT, STATES, START, TRANS

MAX_F = X//(1 << 19)


def bits(m):
    while m:
        a = m & -m
        yield a.bit_length()-1
        m -= a


def attach(rows, wins):
    bit = 1 << len(rows)
    return tuple(r if wins >> j & 1 else r+bit for j, r in enumerate(rows))+(wins,)


def bases():
    """All possible suffixes after deleting one second-apex win."""
    menu = {rows: f for rows, (_, f) in components() if f <= MAX_F}
    for a in list(menu):
        if len(a) == 6:
            for wins in range(1, 63):
                b = attach(a, wins)
                f = profile(b, 0)[1]
                if f <= MAX_F:
                    menu[canonical(b)] = f

    def extend(rows, f):
        yield rows
        for a, f0 in menu.items():
            if f*f0 <= MAX_F:
                offset = len(rows)
                tail = ((1 << len(a))-1) << offset
                yield from extend(tuple(r+tail for r in rows)
                                  + tuple(r << offset for r in a), f*f0)
    yield from extend((), 1)


def weights(rows):
    """Three slots, with the first start or first two starts prescribed."""
    @lru_cache(None)
    def paths(s):
        return sum(start(s, i) for i in bits(s)) if s else 1

    @lru_cache(None)
    def start(s, i):
        r = s ^ (1 << i)
        return sum(start(r, j) for j in bits(rows[i] & r)) if r else 1

    @lru_cache(None)
    def two(s):
        total = paths(s)
        a = s
        while a:
            total += paths(a)*paths(s ^ a)
            a = (a-1) & s
        return total

    @lru_cache(None)
    def one(s, i, k):
        r = s ^ (1 << i)
        return (two(r) if k == 3 else paths(r))+sum(
            one(r, j, k) for j in bits(rows[i] & r))

    @lru_cache(None)
    def both(s, i, j):
        if i == j:
            return 0
        r = s ^ (1 << i)
        return one(r, j, 2)+sum(both(r, t, j) for t in bits(rows[i] & r))

    allv = (1 << len(rows))-1
    return (two(allv), [one(allv, i, 3) for i in bits(allv)],
            lambda i, j: both(allv, i, j))


def candidates():
    for base in bases():
        m = len(base)
        f, starts, _ = weights(base)
        for wins in range(1 << m):
            if f+sum(starts[j] for j in bits(wins)) > MAX_F:
                continue
            rows = attach(base, wins)
            _, first, both = weights(rows)
            for b in range(1 << m, 2 << m):
                F = sum(first[j] for j in bits(b))
                if F > MAX_F:
                    continue
                v, need = divmod(X, F)
                w = [sum(both(i, j) for j in bits(b)) for i in range(m+1)]
                for a in range(2 << m):
                    if sum(w[j] for j in bits(a)) == need:
                        yield v, rows, a, b


@lru_cache(None)
def prefix(v, order):
    counts = Counter({START: 1})
    for j in bin(v)[2:]:
        nxt = Counter()
        for r, c in counts.items():
            for k in TRANS[int(j)*(1 if order else 2)][r]:
                nxt[k] += c
        counts = nxt
    return [(STATES[k], c) for k, c in counts.items()]


def suffix(rows, u, v):
    """Each of three gaps gets a directed path on its assigned vertices."""
    n = len(rows)
    full = (1 << n)-1
    paths = [Counter() for _ in range(full+1)]
    for i in range(n):
        paths[1 << i][i, i] = 1
    for m in range(1, full+1):
        for (a, b), c in paths[m].items():
            for j in bits(rows[b] & ~m):
                paths[m | 1 << j][a, j] += c
    for left, right in ((u, v), (v, u)):
        data = [[Counter() for _ in range(full+1)] for _ in range(3)]
        for z in data:
            z[0][-1] = 1
        for m in range(1, full+1):
            for (a, b), c in paths[m].items():
                data[0][m][left >> b & 1] += c
                data[1][m][2*(left >> a & 1)+(right >> b & 1)] += c
                data[2][m][right >> a & 1] += c
        out = Counter()
        for i in range(full+1):
            r = full ^ i
            j = r
            while True:
                for (a, c), (b, d), (e, t) in product(data[0][i].items(),
                                                       data[1][j].items(),
                                                       data[2][r ^ j].items()):
                    out[a, b, e] += c*d*t
                if not j:
                    break
                j = (j-1) & r
        yield out


def coefficients(value, rows, u, v):
    # Combine the front and back parts of each gap, for both apex orders.
    cols = [[0]*4 for _ in range(2)]
    for o, counts in enumerate(suffix(rows, u, v)):
        for (i, j, k), w in prefix(value, o):
            for (a, b, c), z in counts.items():
                middle = b if j < 0 else j if b < 0 else 2*(j//2)+b % 2
                idx = STATES.index((i if a < 0 else a, middle, k if k >= 0 else c))
                for orientation in range(2):
                    for l, p in enumerate(OUT[orientation ^ o][idx]):
                        cols[orientation][l] += p*w*z
    return (tuple(c[1:]) for c in cols)


def main():
    assert MAX_F == 574
    alpha, beta, gamma = TERMINAL
    b1, b2, b3 = covers()
    a, b, c = alpha*b1, beta*b2, gamma*b3
    target = (H-2*X, H+60+X, 2*X)
    p = sum(u*v for u, v in zip(target, (a, b, c)))
    assert p < 2*(X+1)*(c-3*b+3*a)
    bound = 8*3**39*3628800
    assert 2*bound*(a+b) < 2*c and 2*bound*a < b
    counts = Counter()
    delta = set()
    for value, rows, u, v in candidates():
        assert 1 << 19 <= value <= X
        counts[len(rows)] += 1
        for word in coefficients(value, rows, u, v):
            assert word[2] == 2*X
            assert word != target
            if word[0]-target[0] == word[1]-target[1]:
                delta.add(word[0]-target[0])
    assert {-2, 2} <= delta
    print("Cases with a distinguished second contact by size", sorted(counts.items()))
    print("Cases, orientations, smallest common absolute shift",
          sum(counts.values()), 2*sum(counts.values()), min(map(abs, delta)))


if __name__ == "__main__":
    main()

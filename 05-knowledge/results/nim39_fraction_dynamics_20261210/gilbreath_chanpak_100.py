"""Exact marked-tournament certificates for GILBREATH-CHANPAK-100.md.

Run with python3 -B gilbreath_chanpak_100.py. Only the strong-class
generator and canonical labeller come from the earlier repo code.
"""
from collections import Counter, defaultdict, deque
from functools import lru_cache
from itertools import combinations, permutations
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                       "chanpak_minimal_core_grammar_20261122"))
from grammar import canon, strong_classes, strongly_connected


def join(a, b):
    """Ordinal sum, all cross arcs going from a to b."""
    wins = ((1 << len(b)) - 1) << len(a)
    return tuple(x | wins for x in a) + tuple(x << len(a) for x in b)


def add(a, m):
    """Last vertex is the mark and beats exactly the bits in m."""
    return tuple(x | ((1 - (m >> i & 1)) << len(a))
                 for i, x in enumerate(a)) + (m,)


def delete(a, i):
    low = (1 << i) - 1
    return tuple((x & low) | ((x >> 1) & ~low)
                 for j, x in enumerate(a) if j != i)


def flip(a, i, j):
    b = list(a)
    b[i] ^= 1 << j
    b[j] ^= 1 << i
    return tuple(b)


def converse(a):
    return tuple(x ^ ((1 << len(a)) - 1) ^ (1 << i)
                 for i, x in enumerate(a))


def key(a):
    n = len(a)
    c = canon.canonical(n, canon.encode(a), (0,) * (n - 1) + (1,))
    return tuple(canon.rows(n, c.code))


@lru_cache(maxsize=250000)
def paths(a):
    """Counts by first vertex, by deletion, including their sum."""
    if len(a) == 1:
        return (1,), 1
    out = []
    for i, row in enumerate(a):
        if not row:
            out.append(0)
            continue
        first, total = paths(delete(a, i))
        if row.bit_count() == len(a) - 1:
            out.append(total)
        else:
            low = (1 << i) - 1
            wins = (row & low) | ((row >> 1) & ~low)
            out.append(sum(v for j, v in enumerate(first) if wins >> j & 1))
    return tuple(out), sum(out)


def pair(a):
    return paths(delete(a, len(a) - 1))[1], paths(a)[1]


def gain(a):
    h, k = pair(a)
    return k - h


def endpoint_inventory():
    strong = defaultdict(list)
    for n, code, h in strong_classes(27):
        if h in (3, 9, 13, 27):
            strong[h].append(tuple(canon.rows(n, code)))

    def bases(h, n):
        if not n:
            if h == 1:
                yield ()
            return
        for b in bases(h, n - 1):
            yield join((0,), b)
        for d, cores in strong.items():
            if h % d == 0:
                for a in cores:
                    if n >= len(a):
                        for b in bases(h // d, n - len(a)):
                            yield join(a, b)

    hits = []
    for h, sizes in [(13, [1, 2, 3, 4]), (27, [0, 2, 7, 16, 30])]:
        candidates = []
        for n, expected in enumerate(sizes, 5):
            boards = list(bases(h, n))
            assert len(boards) == expected
            for a in boards:
                assert paths(a)[1] == h
                for m in range(1 << n):
                    c = add(a, m)
                    if paths(c)[1] == h + 100 and strongly_connected(c, (2 << n) - 1):
                        candidates.append((a, m))
        assert len(candidates) == 2
        c, d = [add(a, m) for a, m in candidates]
        assert key(c) != key(d) and key(converse(c)) == key(d)
        print("pointed cores", h, candidates)
        hits.extend(candidates)
    return hits


def contacts():
    primes = [n for n in range(3, 151)
              if all(n % d for d in range(2, isqrt(n) + 1))]
    assert primes[28:30] == [113, 127]
    rows = [[(q - p) // 2 for p, q in zip(primes, primes[1:])]]
    for _ in range(8):
        a = rows[-1]
        rows.append([abs(x - y) for x, y in zip(a, a[1:])])
    for t, word in [(7, "RRRRRRR"), (8, "LLLLRRRR")]:
        x = 3 * t
        assert rows[t][x] == 2
        tolls, steps = [], ""
        for k in range(t - 1, -1, -1):
            l, r = rows[k][x:x + 2]
            assert l != r
            steps += "R" if r > l else "L"
            tolls.append(min(l, r))
            x += r > l
        assert steps == word and x == 28
        assert tolls[::-1] == [2, 1] + [0] * (t - 4) + [1, 1]
        print("contact", (3 * t, t), word, "forward tolls", tolls[::-1])


def pad(c, left, right):
    a = delete(c, len(c) - 1)
    m = c[-1]
    if left:
        a = join((0,), a)
        m <<= 1
    if right:
        m |= 1 << len(a)
        a = join(a, (0,))
    return add(a, m)


def internal(c):
    for i, j in combinations(range(len(c) - 1), 2):
        yield flip(c, i, j)


def exit_minima(c):
    n = len(c) - 1
    left, right, both = [pad(c, *s) for s in [(1, 0), (0, 1), (1, 1)]]
    return (min(gain(flip(left, 0, i + 1)) for i in range(n)),
            min(gain(flip(right, i, n)) for i in range(n)),
            gain(flip(both, 0, n + 1)))


def explore(start, radius):
    """At radius zero keep all labels. Otherwise only the mark is fixed."""
    normalize = key if radius else lambda a: a
    root = normalize(start)
    pending = deque([root])
    graph = {root: []}
    while pending:
        c = pending.popleft()
        for b in internal(c):
            if abs(gain(b) - 100) <= radius:
                d = normalize(b)
                graph[c].append(d)
                if d not in graph:
                    graph[d] = []
                    pending.append(d)
    bounds = tuple(map(min, zip(*(exit_minima(c) for c in graph))))
    assert min(bounds) > 100 + radius
    return graph, bounds


def connected_components(hits):
    for i in (0, 2):
        c = add(*hits[i])
        graph, bounds = explore(c, 0)
        profile = sorted((pair(x)[0], sorted(pair(y)[0] for y in nbrs))
                         for x, nbrs in graph.items())
        if i == 0:
            assert profile == [(13, [29]), (29, [13])]
        else:
            assert profile == [(27, [33])] * 2 + [(33, [27, 33, 39])] * 2 + [(39, [33])] * 2
        print("exact component", profile, "minimum exterior gains", bounds)
    graph, bounds = explore(add(*hits[0]), 24)
    assert len(graph) == 229 and bounds == (126, 134, 992)
    assert all(pair(x) != (27, 127) for x in graph)
    gates = []
    for x in graph:
        for i in range(1, len(x)):
            y = flip(pad(x, 1, 0), 0, i)
            if gain(y) == 126:
                gates.append((pair(x), pair(y)))
    assert gates == [((19, 95), (35, 161))]
    print("band [76,124]", len(graph), "pointed classes, minimum exterior gains", bounds)
    print("least direct exterior crossing", gates)


def matchings(n, m, r, s, p=()):
    """Partial bijections from n labels to m labels preserving the contact bit."""
    if len(p) == n:
        yield p
        return
    yield from matchings(n, m, r, s, p + (None,))
    for j in range(m):
        if (r >> len(p) ^ s >> j) & 1 == 0 and j not in p:
            yield from matchings(n, m, r, s, p + (j,))


def mismatch(a, b, r, s, p):
    """Lower bound ignoring free orders among same-side exterior singletons."""
    n, m = len(a), len(b)
    extra = [j for j in range(m) if j not in p]
    ia = tuple(range(n))
    ib = tuple(p.index(j) if j in p else n + extra.index(j) for j in range(m))
    k = n + len(extra)
    mask = r | sum(((s >> j) & 1) << (n + i) for i, j in enumerate(extra))

    def arc(board, labels, i, j):
        if i in labels and j in labels:
            return (board[labels.index(i)] >> labels.index(j)) & 1
        if i in labels:
            return mask >> j & 1
        if j in labels:
            return 1 - (mask >> i & 1)
        if (mask >> i ^ mask >> j) & 1:
            return mask >> j & 1
        return None

    forced = []
    for i, j in combinations(range(k), 2):
        u, v = arc(a, ia, i, j), arc(b, ib, i, j)
        if u is not None and v is not None and u != v:
            forced.append((i, j))
    return k, forced


def distances(hits):
    counts = defaultdict(Counter)
    minima = []
    for a, r in hits[:2]:
        for b, s in hits[2:]:
            for p in matchings(len(a), len(b), r, s):
                k, forced = mismatch(a, b, r, s, p)
                counts[k][len(forced)] += 1
                if len(forced) == 5:
                    minima.append((a, r, p))
    table = [(n, sum(v.values()), min(v), v[min(v)]) for n, v in sorted(counts.items())]
    assert table == [(7, 288, 5, 2), (8, 2016, 6, 8), (9, 3312, 9, 8),
                     (10, 2160, 13, 6), (11, 636, 18, 4), (12, 84, 25, 6),
                     (13, 4, 30, 2)]
    assert len(minima) == 2 and minima[0][0] != minima[1][0]
    print("aligned bases, matchings, forced minimum, multiplicity", table)


def walk(start, edges):
    seq = [pair(start)]
    for i, j in edges:
        start = flip(start, i, j)
        seq.append(pair(start))
    return seq


def examples():
    a = add((126, 68, 88, 98, 74, 86, 0), 81)
    b = add((86, 64, 82, 103, 10, 87, 16), 81)
    assert pair(a) == (13, 113) and pair(b) == (27, 127)
    changes = [(i, j) for i, j in combinations(range(7), 2) if (a[i] ^ b[i]) >> j & 1]
    assert changes == [(0, 3), (0, 5), (1, 2), (2, 3), (4, 6)]

    def peak(seq):
        return max(abs(y - x - 100) for x, y in seq)

    best = min((peak(walk(a, e)), e) for e in permutations(changes))
    assert best[0] == 34
    print("shortest peak", best[0], best[1], walk(a, best[1]))
    edges = [(0, 2), (1, 4), (4, 6), (0, 5), (0, 2), (0, 3), (2, 3), (2, 4)]
    witness = walk(a, edges)
    assert peak(witness) == 26 and witness[-1] == (27, 127)
    print("optimal peak", peak(witness), witness)
    low = walk(a, [(2, 4), (1, 2), (1, 6), (2, 4), (0, 5),
                   (0, 3), (2, 3), (4, 6), (1, 6)])
    assert low[-1] == (27, 127)
    assert min(y - x for x, y in low) == 74 and max(y - x for x, y in low) == 124
    print("optimal peak with upper cap 124", low)


if __name__ == "__main__":
    contacts()
    endpoints = endpoint_inventory()
    connected_components(endpoints)
    distances(endpoints)
    examples()

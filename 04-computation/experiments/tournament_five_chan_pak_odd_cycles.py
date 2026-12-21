"""Rotation classes, marked quarter-turns and tournaments extending a regular five."""
from collections import Counter
from itertools import combinations, permutations, product


def check(condition):
    if not condition:
        raise AssertionError("marked path count failed")


V = tuple(range(5))
P = list(permutations(V))
E = list(combinations(V, 2))
R = tuple((1 << ((i+1) % 5)) | (1 << ((i+2) % 5)) for i in V)


def arrows(mask):
    rows = [0]*5
    for k, (a, b) in enumerate(E):
        if not (mask >> k) & 1:
            a, b = b, a
        rows[a] |= 1 << b
    return tuple(rows)


def check_board(t):
    for i, row in enumerate(t):
        check(row < 1 << len(t) and not (row >> i) & 1)
        for j in range(i):
            check(((row >> j) ^ (t[j] >> i)) & 1)


def hamilton(t):
    n = len(t)
    end = [{} for _ in range(1 << n)]
    for i in range(n):
        end[1 << i][i] = 1
    for s, counts in enumerate(end):
        for i, ways in counts.items():
            free = t[i] & ~s
            while free:
                bit = free & -free
                j = bit.bit_length()-1
                target = end[s | bit]
                target[j] = target.get(j, 0) + ways
                free -= bit
    return sum(end[-1].values())


def paths(t):
    return [p for p in permutations(range(len(t)))
            if all((t[i] >> j) & 1 for i, j in zip(p, p[1:]))]


def closed(t, p):
    return (t[p[-1]] >> p[0]) & 1


def census():
    counts = Counter()
    for m in range(1 << 10):
        t = arrows(m)
        hp = paths(t)
        h = hamilton(t)
        check(h == len(hp))
        c = sum(closed(t, p) for p in hp)//5
        o = h-5*c
        a = sum(all(sum((t[i] >> j) & 1 for j in v) == 1 for i in v)
                for v in combinations(V, 3))
        check(h == 1+2*(a+c))
        check((o == a) == (o == 5 and c == 2) == all(bin(x).count('1') == 2 for x in t))
        key = min(sum(1 << k for k, (i, j) in enumerate(E) if t[p[i]] >> p[j] & 1)
                  for p in P)
        counts[key, h, c, o, o+c] += 1
    check(len(counts) == len(set(k[0] for k in counts)) == 12)
    print("mask H pentagons open quotient multiplicity")
    for key, n in sorted(counts.items()):
        print(*key, n)


def markings():
    # Underlying quadrangle edge sets, each with its omitted name.
    frames = set()
    for p in P:
        q = []
        for j in V:
            w = tuple(p[(j+h) % 5] for h in (0, 1, 3, 2))
            q.append(frozenset(frozenset((x, y)) for x, y in zip(w, w[1:]+w[:1])))
        frames.add(frozenset(q))
    check(len(frames) == 6)
    for a, b in permutations(frames, 2):
        check(len(a & b) == 1)
        q, = a & b
        origin, = set(V)-set().union(*q)
        def image(f, p):
            return frozenset(frozenset(frozenset(p[i] for i in e) for e in r) for r in f)
        stabilizer = [p for p in P if image(a, p) == a and image(b, p) == b]
        check(len(stabilizer) == 4 and all(p[origin] == origin for p in stabilizer))
        check(sum(any(p[p[i]] != i for i in V) for p in stabilizer) == 2)

    opens = [p for p in paths(R) if not closed(R, p)]
    check(set(opens) == {tuple((i+b) % 5 for b in (0, 2, 3, 4, 1)) for i in V})
    check(len({frozenset(p[:3]) for p in opens if closed(R, p[:3])}) == 5)
    check({p for p in paths(R) if closed(R, p)}
          == {tuple((i+j*b) % 5 for j in V) for b in (1, 2) for i in V})
    for j in range(6):
        m = 3**j
        unseen = set(product(range(7), product(range(3), repeat=j)))
        counts = Counter()
        while unseen:
            x, y = next(iter(unseen))
            r = 0
            while (x, y) in unseen:
                unseen.remove((x, y))
                x = (2*x) % 5 if x < 5 else 11-x
                y = tuple(-a % 3 for a in y)
                r += 1
            counts[r] += 1
        check(counts == {1: 1, 2: (3*m-1)//2, 4: m})
        check(counts[2]+2*counts[4] == (7*m-1)//2)
    print("six markings, 30 darts, six triangle depths")


def mixed(t):
    n = len(t)
    for k in range(1, (1 << n)-1):
        yield tuple(a + (((k >> i) & 1) << n) for i, a in enumerate(t)) + ((1 << n)-1-k,)


def extensions():
    # Extra vertex 5 dominates R, R dominates 6, 6 beats 5.
    pure_pair = tuple(a | 64 for a in R)+(31, 32)
    check_board(pure_pair)
    check(hamilton(pure_pair) == len(paths(pure_pair)) == 135)
    layer = [R]
    for n, target, minimum in [(6, {33: 10, 41: 10, 43: 10}, 33),
                               (7, {57: 10}, 57), (8, {}, 99)]:
        rows = [(g, hamilton(g)) for t in layer for g in mixed(t)]
        check(min(h for _, h in rows) == minimum)
        counts = Counter(h for _, h in rows if h < 65)
        check(counts == target)
        print(n, len(rows), "minimum", minimum, "below 65", dict(counts))
        layer = [g for g, h in rows if h < 65]

    for t, h in [((102, 12, 24, 17, 3, 30, 62), 65),
                 ((102, 140, 24, 17, 3, 158, 190, 29), 189)]:
        check_board(t)
        check(tuple(x & 31 for x in t[:5]) == R)
        check(hamilton(t) == len(paths(t)) == h)
        check(all(0 < (t[i] & ((1 << i)-1)) < (1 << i)-1 for i in range(5, len(t))))
    print("strong controls, H=65 and H=189")


if __name__ == "__main__":
    census()
    markings()
    extensions()

"""Exact path-query census on G(125,57). Standard library, Python >=3.10."""
from collections import deque
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb

EDGES = tuple(combinations(range(5), 2))
DIRECTIONS = tuple(product((-1, 1), repeat=10))
ALL = (1 << len(DIRECTIONS))-1
BANK = ((-6, 4, 2), (-4, -6, 1), (-4, -6, 4), (4, 6, 1), (6, -4, 3))


def check(ok, *detail):
    if not ok:
        raise AssertionError(detail)


def edge(i, j):
    a, b = i % 5, j % 5
    return EDGES.index((min(a, b), max(a, b))), (1 if a < b else -1)


def canonical(v):
    return min(v, tuple(-x for x in v))


def orbit_classes():
    images = [[edge(p[i], p[j]) for i, j in EDGES] for p in permutations(range(5))]
    out = []
    for t in DIRECTIONS:
        out.append(min(tuple(s*t[i] for i, s in perm) for perm in images))
    check(len(set(out)) == 12)
    return out


def neighbors(vertex):
    i, shore = vertex
    step = 57 if shore else 1
    return ((i, 1-shore), ((i+step) % 125, shore), ((i-step) % 125, shore))


def form(path):
    a = [0]*10
    for (i, s), (j, r) in zip(path, path[1:]):
        check((j, r) in neighbors((i, s)))
        if s == r:
            k, sign = edge(i, j)
            a[k] += sign
    return tuple(a)


def paths(root):
    queue = deque([root])
    depth, prev = {root: 0}, {root: []}
    while queue:
        u = queue.popleft()
        for v in neighbors(u):
            if v not in depth:
                queue.append(v)
                depth[v] = depth[u]+1
                prev[v] = []
            if depth[v] == depth[u]+1:
                prev[v].append(u)
    check(len(depth) == 250 and max(depth.values()) == 12)
    ends = {v for v in depth if depth[v] == 12}
    i, shore = root
    check(ends == {((i+t) % 125, shore) for t in (28, 29, 96, 97)})

    def back(v):
        if v == root:
            yield (v,)
        for u in prev[v]:
            for p in back(u):
                yield p+(v,)
    return [p for v in ends for p in back(v)]


def walk(i, x, y, j):
    # j outer steps, all inner steps, then the remaining outer steps.
    a = 1 if x > 0 else -1
    b = 57 if y > 0 else -57
    p = [(i, 0)]
    for s, step, n in ((0, a, j), (1, b, abs(y)), (0, a, abs(x)-j)):
        if s != p[-1][1]:
            p.append((p[-1][0], s))
        for _ in range(n):
            p.append(((p[-1][0]+step) % 125, s))
    return tuple(p)


def get_forms():
    every, local = set(), set()
    for v in product(range(125), (0, 1)):
        full = paths(v)
        check(len(full) == 24)
        forms = {canonical(form(p)) for p in full}
        check(len(forms) == 20)
        if v == (0, 0):
            local = forms
            check(all(walk(0, *args) in full for args in BANK))
        every.update(forms)
    # Independent construction from integer displacements and a quarter-turn.
    moves = {(x, y) for x in range(-10, 11) for y in range(-10, 11)
             if abs(x)+abs(y) == 10 and (x+57*y) % 125 in (28, 29, 96, 97)}
    check(moves == {(-6, 4), (-4, -6), (4, 6), (6, -4)})
    analytic = set()
    for i in range(5):
        for x, y in moves:
            for j in range(abs(x)+1):
                p = walk(i, x, y, j)
                analytic.add(canonical(form(p)))
                analytic.add(canonical(form(tuple((57*k % 125, 1-s) for k, s in p))))
    check(analytic == every and len(every) == 80)
    return sorted(every), sorted(local)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def inverse_test(t):
    def orientation(i, j):
        k, s = edge(i, j)
        return s*t[k]
    X = [orientation(i, i+1) for i in range(5)]
    Y = [orientation(i, i+2) for i in range(5)]
    A, B = sum(X), sum(Y)
    P, Q = [], []
    for i in range(5):
        p = walk(i, 6, -4, 6)
        q = tuple(((57*(k-i)+i) % 125, 1-s) for k, s in p)
        P.append(dot(form(p), t))
        Q.append(dot(form(q), t))
        check(P[i] == A-B+X[i]+Y[(i+1)%5])
        check(Q[i] == A+B+Y[i]-X[(i+1)%5])
        other = dot(form(walk(i, 6, -4, 1)), t) - dot(form(walk(i, 6, -4, 0)), t)
        check(other == X[i]+Y[(i+1)%5]-X[(i+2)%5]-Y[i])
    check(6*sum(P)+4*sum(Q) == 52*A and 6*sum(Q)-4*sum(P) == 52*B)
    p, q = [r-A+B for r in P], [r-A-B for r in Q]
    for i in range(5):
        check(sum((-1)**j*(p[(i+2*j)%5]-q[(i+2*j+1)%5]) for j in range(5)) == 2*X[i])
        check(sum((-1)**j*(q[(i+2*j)%5]+p[(i+2*j+1)%5]) for j in range(5)) == 2*Y[i])


def fixed(every, local, classes):
    vectors = [form(walk(0, *args)) for args in BANK]
    signatures = {tuple(dot(v, t) for v in vectors): t for t in DIRECTIONS}
    check(len(signatures) == 1024)
    # Base-three codes inject the half-differences. Orient them by the first nonzero.
    nums = [sum(x*3**i for i, x in enumerate(t)) for t in DIRECTIONS]
    bad = {abs(nums[i]-nums[j])//2 for i, j in combinations(range(1024), 2)
           if classes[i] != classes[j]}
    positive = []
    for d in product((-1, 0, 1), repeat=10):
        if sum(a*3**i for i, a in enumerate(d)) in bad:
            positive.append(d)
    check(len(positive) == len(bad) == 28762)
    print("cross-class differences up to sign", len(bad))
    masks = []
    for v in every:
        packed = bytearray((len(positive)+7)//8)
        for i, d in enumerate(positive):
            if dot(v, d) == 0:
                packed[i//8] |= 1 << (i % 8)
        masks.append(int.from_bytes(packed, 'little'))
    total = 0
    for a, b, c in combinations(range(80), 3):
        w = masks[a] & masks[b] & masks[c]
        for i in range(c+1, 80):
            check(w & masks[i], a, b, c, i)
            total += 1
    check(total == comb(80, 4))
    ids = [every.index(v) for v in local]
    count = 0
    injective = 0
    for a, b, c, d, e in combinations(ids, 5):
        if not masks[a] & masks[b] & masks[c] & masks[d] & masks[e]:
            count += 1
            trial = (every[a], every[b], every[c], every[d], every[e])
            injective += len({tuple(dot(v, t) for v in trial) for t in DIRECTIONS}) == 1024
    check((count, injective) == (74, 44))
    print("local fives separating labels", injective)
    print("failing fours, local fives separating classes", total, count)
    print("five path rows", vectors)


def adaptive(queries, classes, depth):
    # A single class is terminal. Use all answers at each node, including ties.
    parts = []
    for v in queries:
        groups = {}
        for i, t in enumerate(DIRECTIONS):
            r = dot(v, t)
            groups[r] = groups.get(r, 0) | (1 << i)
        parts.append(tuple(groups.values()))
    bins = {}
    for i, c in enumerate(classes):
        bins[c] = bins.get(c, 0) | (1 << i)
    same = [bins[c] for c in classes]

    def done(s):
        return not s or not (s & ~same[(s & -s).bit_length()-1])

    @lru_cache(None)
    def search(s, k):
        if done(s):
            return -1
        if k == 0:
            return None
        for j, group in enumerate(parts):
            if k == 1:
                if all(done(s & h) for h in group):
                    return j
            else:
                children = sorted((s & h for h in group if s & h),
                                  key=int.bit_count, reverse=True)
                if len(children)>1 and all(search(child, k-1) is not None for child in children):
                    return j
        return None

    winner = search(ALL, depth)
    if winner is None:
        return False
    # Replay every input through the synthesized decision tree.
    for i, t in enumerate(DIRECTIONS):
        S = ALL
        for k in range(depth, 0, -1):
            if done(S):
                break
            q = search(S, k)
            check(q is not None and q >= 0)
            r = dot(queries[q], t)
            S &= next(h for h in parts[q] if h & (1 << i))
            check(all(dot(queries[q], u) == r for j,u in enumerate(DIRECTIONS) if S & (1 << j)))
        check(done(S) and S & (1 << i))
    print("winning first query", queries[winner])
    return True


def main():
    classes = orbit_classes()
    every, local = get_forms()
    print("paths 6000, forms", len(every), "from one root", len(local))
    for t in DIRECTIONS:
        inverse_test(t)
    fixed(every, local, classes)
    check(not adaptive(every, classes, 3))
    check(not adaptive(local, classes, 4))
    check(adaptive(every, list(range(1024)), 4))
    print("adaptive minimum, free start 4, common start 5")


if __name__ == '__main__':
    main()

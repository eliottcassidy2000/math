"""Chord-preserving affine edit schedules. Integer certificates, no dependencies."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product

V = range(5)
EDGES = list(combinations(V, 2))
PERM = list(permutations(V))
AFF = [tuple((a*i+b) % 5 for i in V) for a in range(1, 5) for b in V]
INF = 1000


def require(ok, *detail):
    if not ok:
        raise ArithmeticError(detail)


def bit(t, i, j):
    return ((t >> EDGES.index((min(i, j), max(i, j)))) & 1) ^ (i > j)


def rename(t, p):
    return sum(bit(t, p[i], p[j]) << h for h, (i, j) in enumerate(EDGES))


def position(cycle, word):
    t = 0
    for i in V:
        for j, b in [((i+1) % 5, cycle or i < 4), ((i+2) % 5, int(word[i]))]:
            t |= (int(b) ^ (i > j)) << EDGES.index((min(i, j), max(i, j)))
    return t


def necklace(w):
    return min(w[i:]+w[:i] for i in V)


def threes(t):
    return sum(sum(bit(t, i, (i+d) % 5) for i in V) in (1, 4) for d in (1, 2))


def data():
    # Generate the full cube, then form Hamiltonian coordinates independently.
    affine = [min(rename(t, p) for p in AFF) for t in range(1024)]
    ordinary = [min(rename(t, p) for p in PERM) for t in range(1024)]
    sizes = Counter(ordinary)
    aut = [120//sizes[u] for u in ordinary]
    words = Counter()
    for t in sorted(sizes):
        for p in PERM:
            if not all(bit(t, p[i], p[i+1]) for i in range(4)):
                continue
            c = bit(t, p[-1], p[0])
            if c and p[0]:
                continue
            w = ''.join(str(bit(t, p[i], p[(i+2) % 5])) for i in V)
            words[c, necklace(w) if c else w] += 1
    require(Counter(c for c, w in words) == {0: 32, 1: 8})
    sources = []
    for c in (0, 1):
        for r in product('01', repeat=5):
            w = ''.join(r)
            if c and w != necklace(w):
                continue
            m = aut[position(c, w)]
            if c and m == 5:
                m = 1
            require(words[c, w] == m)
            sources.extend((c, w, z) for z in range(m))
    targets = sorted(set(affine))
    X, Y = [0, 1], [0, 1]
    for b in (0, 1):
        X[b] = tuple(i for i, (c, w, z) in enumerate(sources) if c == b)
        Y[b] = tuple(t for t in targets if (aut[t] > 1) == b)
        require(len(X[b]) == len(Y[b]) == (42, 10)[b])
    rev = {}
    for i, (c, w, z) in enumerate(sources):
        v = ''.join(w[(2-j) % 5] for j in V)
        rev[i] = sources.index((c, necklace(v) if c else v, -z % words[c, w]))
    dual = {t: affine[1023-t] for t in targets}
    require(all(rev[rev[i]] == i for i in rev) and all(dual[dual[t]] == t for t in dual))
    require([[sum(I[a] == a for a in g) for g in groups] for I, groups in
             [(rev, X), (dual, Y)]] == [[8, 8], [10, 6]])
    cost = []
    side = [1 << EDGES.index(tuple(sorted((i, (i+1) % 5)))) for i in V]
    for c, w, z in sources:
        t = position(c, w)
        row = {a: INF for a in targets}
        for flips in product((0, 1), repeat=5):
            a = affine[t ^ sum(f*s for f, s in zip(flips, side))]
            row[a] = min(row[a], sum(flips))
        cost.append(row)
    require(all(cost[i][a] == cost[rev[i]][dual[a]] for i in rev for a in dual))
    return sources, X, Y, rev, dual, cost


S, X, Y, R, D, C = data()


def classify(indices, inv):
    return tuple(i for i in indices if i == inv[i]), tuple(i for i in indices if i < inv[i])


def assignments(rows, cols, choices):
    """Count perfect matchings. Each allowed pair can have several orientations."""
    n = len(rows)
    require(n == len(cols))
    options = [[tuple(choices(i, j)) for j in cols] for i in rows]
    rbits = [sum(1 << j for j, z in enumerate(r) if z) for r in options]
    cbits = [sum(1 << i for i, r in enumerate(options) if r[j]) for j in range(n)]

    def bits(mask):
        while mask:
            b = mask & -mask
            yield b.bit_length()-1
            mask ^= b

    @lru_cache(None)
    def rec(p, q):
        if not p:
            return 1, ()
        u, i = min(((q & rbits[i]).bit_count(), i) for i in bits(p))
        v, j = min(((p & cbits[j]).bit_count(), j) for j in bits(q))
        candidates = ([(i, k) for k in bits(q & rbits[i])] if u <= v else
                      [(k, j) for k in bits(p & cbits[j])])
        count, first = 0, ()
        for a, b in candidates:
            m, word = rec(p ^ (1 << a), q ^ (1 << b))
            if m and not count:
                first = ((rows[a], options[a][b][0]),) + word
            count += m*len(options[a][b])
        return count, first

    ans = rec((1 << n)-1, (1 << n)-1)
    rec.cache_clear()
    return ans


def expand(items):
    out = dict(items)
    for i, t in items:
        out[R[i]] = D[t]
    return out


def profile(out):
    return (sum(C[i][t] for i, t in out.items()),
            sum(out[R[i]] != D[t] for i, t in out.items()),
            sum(S[i][0] != (t in Y[1]) for i, t in out.items()))


def opens():
    a = {i: threes(position(*S[i][:2])) for i in X[0]}
    b = {t: threes(t) for t in Y[0]}
    require((sum(a.values()), sum(b.values())) == (52, 28))

    def extra(i, t):
        return C[i][t]-a[i]+b[t]

    require(all(extra(i, t) >= 0 and (extra(i, t) == 0) == (C[i][t] <= 1)
                for i in a for t in b))
    n, first = assignments(X[0], Y[0], lambda i, t: [t] if C[i][t] <= 1 else [])
    require(n == 285742080 and profile(dict(first))[0] == 24)
    fixed, pairs = classify(X[0], R)
    singles, doubles = classify(Y[0], D)
    special = S.index((0, '10100', 0))
    require(special in fixed and min(extra(special, t) for t in singles) == 1)
    # A two-failure schedule breaks exactly one source pair. Its images are fixed.
    fp, pp = {}, {}
    for i in pairs:
        pp[i] = assignments(tuple(l for l in pairs if l != i), doubles,
                            lambda l, t: [j for j in (t, D[t]) if not extra(l, j)])
    for j, k in combinations(singles, 2):
        fp[j, k] = assignments(fixed, tuple(t for t in singles if t not in (j, k)),
                               lambda l, t: [t] if extra(l, t) == int(l == special) else [])
    total, chosen = 0, None
    for i, (p, pi) in pp.items():
        for (j, k), (f, fi) in fp.items():
            if not p*f or extra(i, j) or extra(i, k):
                continue
            require({S[i][1], S[R[i]][1]} == {'01100', '11000'})
            require((j, k, f, p) == (3, 10, 1, 640))
            total += 2*p*f
            if chosen is None:
                chosen = {**expand(pi), **dict(fi), i: j, R[i]: k}
    require(total == 3840 and profile(chosen) == (25, 2, 0))
    print('open minima and schedule counts', 24, n, 25, total)
    # A witness at the cost minimum that also minimizes converse failures there.
    cheap = dict(enumerate([8, 24, 102, 138, 13, 61, 26, 25, 43, 89, 41, 44, 57,
                            154, 153, 99, 16, 3, 137, 60, 9, 28, 4, 20, 7, 103, 1,
                            83, 33, 21, 59, 12, 18, 130, 10, 6, 45, 70, 0, 71, 29, 42]))
    require(profile(cheap) == (24, 5, 0) and set(cheap.values()) == set(Y[0]))
    return cheap, chosen


def cycles():
    hist, bounds, witness = Counter(), Counter(), {}
    out = {}

    def descend(r):
        if r == len(X[1]):
            a, b, _ = profile(out)
            hist[a, b] += 1
            bounds[max(C[i][t] for i, t in out.items())] += 1
            witness.setdefault((a, b), out.copy())
            return
        i = X[1][r]
        for t in Y[1]:
            if C[i][t] < INF and t not in out.values():
                out[i] = t
                descend(r+1)
                del out[i]

    descend(0)
    require(bounds == {3: 336, 4: 1008})
    require(min(hist) == (17, 5) and min((b, a) for a, b in hist) == (2, 19))
    require(hist[19, 2] == 16 and hist[17, 5] == 16 and hist[17, 6] == 8)
    # Two edits cannot serve these four targets.
    J = (2, 11, 17, 27)
    require(len({i for i in X[1] if any(C[i][t] <= 2 for t in J)}) == 3)
    print('cycle minima and schedule counts', 17, 24, 19, 16)
    return witness[17, 5], witness[19, 2]


def potentials(m):
    # Hungarian algorithm. The checked inequalities and a perfect tight matching
    # suffice to certify the bound independently of the optimization method.
    n = len(m)
    u, v, row, prev = [[0]*(n+1) for _ in range(4)]
    for i in range(1, n+1):
        row[0], j = i, 0
        used, slack = set(), [10**8]*(n+1)
        while row[j]:
            used.add(j)
            for k in range(1, n+1):
                if k in used:
                    continue
                x = m[row[j]-1][k-1]-u[row[j]]-v[k]
                if x < slack[k]:
                    slack[k], prev[k] = x, j
            d, h = min((slack[k], k) for k in range(1, n+1) if k not in used)
            for k in range(n+1):
                if k in used:
                    u[row[k]] += d
                    v[k] -= d
                else:
                    slack[k] -= d
            j = h
        while j:
            row[j] = row[prev[j]]
            j = prev[j]
    require(all(u[i+1]+v[j+1] <= m[i][j] for i in range(n) for j in range(n)))
    return u[1:], v[1:]


def crossed():
    ans, optimum, size = {}, 0, 1
    for ind in (0, 1):
        rows = classify(X[0]+X[1], R)[ind]
        cols = classify(Y[0]+Y[1], D)[ind]

        def allowed(i, j):
            if S[i][0] == ind and j in Y[1-ind]:
                return ()
            return (j, D[j]) if ind else (j,)

        m = [[min((C[i][t] for t in allowed(i, j)), default=INF)
              for j in cols] for i in rows]
        u, v = potentials(m)
        a, b = dict(zip(rows, u)), dict(zip(cols, v))
        value = sum(u)+sum(v)
        count, sol = assignments(rows, cols, lambda i, j:
                                 [t for t in allowed(i, j) if C[i][t] == a[i]+b[j] < INF])
        require((value, count) == [(16, 10), (12, 3840)][ind])
        print('converse orbits of size', ind+1, 'minimum and count', value, count)
        ans.update(expand(sol))
        size *= count
        optimum += (1+ind)*value
    require((optimum, size) == (40, 38400) and profile(ans) == (40, 0, 4))
    return ans


def main():
    a, b = opens()
    c, d = cycles()
    schedules = [{**a, **c}, {**b, **d}, crossed()]
    for label, f in zip(('least edits', 'split', 'converse'), schedules):
        require(sorted(f.values()) == sorted(D))
        print(label, profile(f), [f[i] for i in range(52)])
    for j in range(5):
        for mode in (1, 2):
            F = schedules[0]
            errors = [0, 0, 0]
            for suffix in product((-1, 0, 1), repeat=j):
                s = next((v for v in suffix if v), 0)
                h = schedules[mode] if not s else F
                opposite = h if not s else {i: D[h[R[i]]] for i in R}
                if s < 0:
                    h, opposite = opposite, h
                errors[0] += profile(h)[0]
                errors[1] += sum(opposite[R[i]] != D[h[i]] for i in R)
                errors[2] += profile(h)[2]
            require(errors == [[41*3**j+3, 4, 0], [41*3**j-1, 0, 4]][mode-1])
    print('suffix tests through depth four passed')


if __name__ == '__main__':
    main()

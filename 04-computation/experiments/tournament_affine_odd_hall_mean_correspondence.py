"""Odd-Hall marking checks. No third-party modules or external files."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd


def check(ok):
    if not ok:
        raise ArithmeticError("verification failed")


def xor(a, b):
    return tuple(x ^ y for x, y in zip(a, b))


def rot(x, k=1):
    k %= len(x)
    return x[-k:] + x[:-k]


def neck(x):
    return min(rot(x, i) for i in range(len(x)))


def derivative(x):
    return xor(x, rot(x))


def one(x):
    """The single twisted cycle. All lengths here are powers of two."""
    u = list(derivative(x))
    u[0] ^= 1
    u = tuple(u)
    for _ in range(len(x)):
        w = derivative(u)
        other = tuple(1 - b for b in u)
        if neck(u) > neck(other):
            return w
        u = w
    raise ArithmeticError("no branch")


def move(x, p):
    y = list(x)
    for i, j in enumerate(p):
        y[j] = x[i]
    return tuple(y)


def signed(x, p, t, k=1):
    for _ in range(k):
        x = xor(move(x, p), t)
    return x


def route(x, p, t, order):
    """Free cyclic affine action, with p the forward permutation."""
    if order == 1:
        return x
    m = order // 2
    cycles, seen = [], set()
    v = [0]*len(x)
    for i in range(len(x)):
        if i in seen:
            continue
        c = [i]
        seen.add(i)
        while p[c[-1]] != i:
            j = p[c[-1]]
            v[j] = v[c[-1]] ^ t[j]
            c.append(j)
            seen.add(j)
        cycles.append((c, sum(t[j] for j in c) % 2))
    x = xor(x, v)
    main = next(c for c, neg in cycles if neg and len(c) == m)
    a = tuple(x[i] for i in main)
    r = tuple((j+1) % m for j in range(m))
    flip = (1,) + (0,)*(m-1)
    rest = [(c, neg) for c, neg in cycles if c is not main]

    def zword(c, neg):
        w = tuple(x[i] for i in c)
        if not neg:
            return w
        return xor(w, tuple(sum(a[i::len(c)]) % 2 for i in range(len(c))))

    z = tuple(zword(c, neg) for c, neg in rest)
    words = [tuple(rot(w, i) for w in z) for i in range(order+1)]
    d = words.index(z, 1)
    if d == 1:
        beta = one(a)
    else:
        k = words.index(min(words))
        b = signed(a, r, flip, k)
        sub = tuple((j+d) % m for j in range(m))
        shift = signed((0,)*m, r, flip, d)
        beta = rot(route(b, sub, shift, order//d), -k)
    y = [0]*len(x)
    for (c, neg), w in zip(rest, z):
        for i, b in zip(c, w):
            y[i] = b
        if neg:
            beta = xor(beta, w*(m//len(c)))
    for i, b in zip(main, beta):
        y[i] = b
    return tuple(y)


def cyclic_test(lengths, signs, order):
    p, t = [], []
    for m, s in zip(lengths, signs):
        b = len(p)
        p.extend(b+(j+1) % m for j in range(m))
        t.extend([s]+[0]*(m-1))
    p, t = tuple(p), tuple(t)
    n = len(p)
    image, good = set(), set()
    for x in product(range(2), repeat=n):
        y = route(x, p, t, order)
        check(route(signed(x, p, t), p, t, order) == move(y, p))
        image.add(y)
        z = x
        parity = 0
        for d in range(1, order+1):
            z = move(z, p)
            parity ^= sum(a*b for a, b in zip(z, t)) % 2
            if z == x:
                break
        if not parity:
            good.add(x)
    check(image == good)
    types = sum(1 for x in good if x == min(
        signed(x, p, (0,)*n, d) for d in range(order)))
    check(types * order == 2**n)
    return len(image), types


def perm_order(g):
    a = tuple(range(len(g)))
    x = g
    r = 1
    while x != a:
        r += 1
        x = tuple(g[j] for j in x)
    return r


def board(n, only_shifts):
    v = range(n)
    edges = tuple(combinations(v, 2))
    k = len(edges)
    group = sorted({tuple((a*i+b) % n for i in v)
                    for a in v if gcd(a, n) == 1 and (not only_shifts or a == 1)
                    for b in v})
    h = [g for g in group if perm_order(g) % 2]
    check(not (len(group)//len(h) & (len(group)//len(h)-1)))
    basis = []
    lines = []
    for e in edges:
        if any(edges.index(e) in c for c in lines):
            continue
        i, j = e
        orbit = {(g[i], g[j]) for g in h}
        check(not any((b, a) in orbit for a, b in orbit))
        lines.append(sorted(edges.index(tuple(sorted(a))) for a in orbit))
        basis.extend(orbit)
    basis = sorted(basis, key=lambda x: sorted(x))
    idx = {e: i for i, e in enumerate(edges)}
    ell = len(lines)
    owner = {a: i for i, c in enumerate(lines) for a in c}
    labels = [sum(1 << i for i in c) for c in lines]
    lookup = {g: j for j, g in enumerate(group)}
    ps, ts, table, induced = [], [], [], []
    for g in group:
        p = [idx[tuple(sorted((g[i], g[j])))] for i, j in basis]
        t = sum(1 << p[e] for e, (i, j) in enumerate(basis)
                if (g[i], g[j]) != basis[p[e]])
        ps.append(p)
        ts.append(t)
        table.append([0]*(1 << k))
        tab = table[-1]
        for x in range(1, 1 << k):
            low = x & -x
            tab[x] = tab[x ^ low] | (1 << p[low.bit_length()-1])
        perm = tuple(owner[p[c[0]]] for c in lines)
        shift = tuple((t >> c[0]) & 1 for c in lines)
        induced.append((perm, shift))
    hs = [lookup[g] for g in h]

    def expand(bits):
        return sum(b*r for b, r in zip(bits, labels))

    @lru_cache(None)
    def local(b):
        stab = tuple(i for i, t in enumerate(table) if t[b] == b)
        actions = sorted({induced[i] for i in stab})
        size = len(actions)
        gen = max(stab, key=lambda i: perm_order(group[i]) & -perm_order(group[i]))
        if (perm_order(group[gen]) & -perm_order(group[gen])) == size:
            p, t = induced[gen]
            return {x: route(x, p, t, size) for x in product(range(2), repeat=ell)}
        # Noncyclic fallback. Source orbits are free, so extend from a transversal.
        src, tgt = [], []
        for x in product(range(2), repeat=ell):
            if min(signed(x, p, t) for p, t in actions) == x:
                src.append(x)
            if min(move(x, p) for p, t in actions) == x and all(
                    sum(a*d for a, d in zip(x, t)) % 2 == 0
                    for p, t in actions if move(x, p) == x):
                tgt.append(x)
        check(len(src) == len(tgt))
        return {signed(x, p, t): move(y, p) for x, y in zip(src, tgt)
                for p, t in actions}

    image, good, types, fibers = set(), set(), {}, Counter()
    for x in range(1 << k):
        means = tuple((x & l).bit_count() % 2 for l in labels)
        b = x ^ expand(means)
        b0, i = min((m[b], i) for i, m in enumerate(table))
        p, t = induced[i]
        y0 = local(b0)[signed(means, p, t)]
        y = b ^ expand(tuple(y0[j] for j in p))
        image.add(y)
        fibers[y] += 1
        if all((x & t).bit_count() % 2 == 0 for m, t in zip(table, ts) if m[x] == x):
            good.add(x)
        check(all((table[j][x] == x) == (table[j][y] == y) for j in hs))
        src = min(m[x] ^ t for m, t in zip(table, ts))
        tgt = min(m[y] for m in table)
        check(types.setdefault(src, tgt) == tgt)
        # Test all transporters independently, including the residual on actual labels.
        for d, m in enumerate(table):
            x1 = m[x] ^ ts[d]
            b1 = m[b]
            b2, j = min((q[b1], j) for j, q in enumerate(table))
            p1, t1 = induced[d]
            u = signed(means, p1, t1)
            p2, t2 = induced[j]
            w = local(b2)[signed(u, p2, t2)]
            check(x1 == b1 ^ expand(u))
            check(m[y] == (b1 ^ expand(tuple(w[a] for a in p2))))
    check(image == good and len(set(types.values())) == len(types))
    check(all(not (f & (f-1)) for f in fibers.values()))
    print("n, |G|, |H|, means, types, graphs, fiber histogram",
          n, len(group), len(h), ell, len(types), len(image), sorted(Counter(fibers.values()).items()))
    if n == 5:
        check(len(types) == 52 and len(image) == 856)
        # A single edge is odd under its endpoint interchange. Find another
        # relatively even graph admitting a full-group odd automorphism.
        def full_even(x):
            for g in permutations(v):
                target = [tuple((g[i], g[j])) for e, (i, j) in enumerate(edges) if x >> e & 1]
                if all(x >> idx[tuple(sorted(a))] & 1 for a in target):
                    if sum(i > j for i, j in target) % 2:
                        return False
            return True
        bad = next(x for x in sorted(image) if not full_even(x))
        print("relative-only witness", [e for i, e in enumerate(edges) if bad >> i & 1])


if __name__ == "__main__":
    for n in range(1, 7):
        board(n, False)
        if n in (4, 6):
            board(n, True)
    for shape, signs, order in [((1,), (1,), 2), ((2, 1, 4), (1, 1, 0), 4),
                                ((4, 2, 1, 1), (1, 1, 1, 0), 8),
                                ((4, 4), (1, 1), 8), ((8,), (1,), 16)]:
        print(shape, signs, order, cyclic_test(shape, signs, order))

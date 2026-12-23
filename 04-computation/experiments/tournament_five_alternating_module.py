"""Even-word module, 5-by-5 binary circulants, projective markings and triangle digits."""
from collections import Counter
from itertools import permutations, product

F = range(16)
INF = 16


def check(test, *where):
    if not test:
        raise ArithmeticError(where)


def mul(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 16:
            a ^= 31  # T^4 + T^3 + T^2 + T + 1
    return result


def power(a, n):
    b = 1
    for _ in range(n):
        b = mul(a, b)
    return b


def ratio(a, b):
    return mul(a, power(b, 14)) if b else INF


def conjugate(a):
    return power(a, 4) if a != INF else INF


def quarter(a):
    return 0 if a == INF else ratio(1, power(a, 8))


C5 = tuple(power(2, j) for j in range(5))
K = tuple(x for x in F if conjugate(x) == x)
KX = set(K) - {0}
NAMES = (*K, INF)
SLOPES = set(F) - set(K)
PAIRS = {frozenset((a, conjugate(a))) for a in SLOPES}


def normed(v):
    return min((mul(s, v[0]), mul(s, v[1])) for s in C5)


def area(v):
    x, y = v
    return mul(x, conjugate(y)) ^ mul(y, conjugate(x))


def S(v):
    x, y = v
    return normed((power(y, 8), power(x, 8)))


def binary_word(a):
    v = a ^ (31 if bin(a).count("1") % 2 else 0)
    return tuple((v >> j) & 1 for j in range(5))


def binary_rank(rows):
    span = {0}
    for row in rows:
        span |= {x ^ row for x in span}
    return len(span).bit_length() - 1


def circulant(a):
    c = binary_word(a)
    return tuple(tuple(c[(j-i) % 5] for j in range(5)) for i in range(5))


def binary_tests():
    check(len(K) == 4 and len(set(C5)) == 5)
    check({mul(c, k) for c in C5 for k in KX} == set(F)-{0})
    check(all(power(x, 15) == 1 for x in F if x))
    types = Counter()
    for a in F:
        b = binary_word(a)
        check(sum(b) % 2 == 0)
        check(binary_word(mul(2, a)) == b[-1:]+b[:-1])
        c = circulant(a)
        check(tuple(zip(*c)) == circulant(conjugate(a)))
        check(binary_rank([sum(e << j for j, e in enumerate(r)) for r in c])
              == (4 if a else 0))
        if a not in K:
            types[not b[0] and all(b[j]+b[-j] == 1 for j in range(1, 5))] += 1
    check(types == {True: 4, False: 8})
    print("nonsymmetric circulants, tournament and other", types[True], types[False])


def module_tests():
    # Linear maps are determined by images of the first four powers of omega.
    # For a site permutation pi, pi C pi^-1 = C^u iff pi(j+1)-pi(j) is constant.
    counts = Counter()
    for p in permutations(range(5)):
        delta = {(p[(j+1) % 5]-p[j]) % 5 for j in range(5)}
        parity = sum(p[i] > p[j] for i in range(5) for j in range(i+1, 5)) % 2
        if len(delta) == 1:
            counts[parity, next(iter(delta))] += 1
    check(counts == {(0, 1): 5, (0, 4): 5, (1, 2): 5, (1, 3): 5})
    check(all(mul(2, v) != v for v in F if v))
    check(sum(v*v for (e, _), v in counts.items() if not e) == 50)
    print("normalizer in two independent even affine actions", 50)


def projective(g, s):
    a, b, c, d = g
    x, y = (0, 1) if s == INF else (1, s)
    return ratio(mul(c, x)^mul(d, y), mul(a, x)^mul(b, y))


def orbit_tests():
    coords = {a ^ mul(2, b): (a, b) for a, b in product(K, repeat=2)}
    check(len(coords) == 16)
    vectors = {normed(v) for v in product(F, repeat=2)}
    rank_count, on_slope = Counter(), Counter()
    tau = 2 ^ conjugate(2)
    check(tau in KX-{1})
    for v in vectors:
        x, y = v
        a, b = coords[x]
        c, d = coords[y]
        det = mul(a, d) ^ mul(b, c)
        check(area(v) == mul(tau, det))
        # Expand the image of the four binary basis vectors of F4^2.
        rank = binary_rank([mul(f, u) ^ (mul(f, w) << 4)
                            for u, w in [(a, c), (b, d)] for f in [1, tau]])
        rank_count[rank] += 1
        check(S(S(v)) == normed((conjugate(x), conjugate(y))))
        check(area(S(v)) == power(area(v), 2))
        check((S(S(v)) == v) == (rank < 4))
        if x or y:
            s = ratio(y, x)
            on_slope[s] += 1
            check((rank == 4) == (s in SLOPES))
            check(quarter(s) == ratio(S(v)[1], S(v)[0]))
    check(rank_count == {0: 1, 2: 15, 4: 36})
    check(on_slope == {s: 3 for s in range(17)})
    moving = [v for v in vectors if area(v)]
    check({(ratio(y, x), area((x, y))) for x, y in moving} == set(product(SLOPES, KX)))
    check(sum(quarter(a) == a for a in NAMES) == 3)
    check(all(frozenset(map(quarter, pair)) in PAIRS-{pair} for pair in PAIRS))
    print("rank counts over binary 4 x 4 matrices", sorted(rank_count.items()))
    return moving


def markings(moving):
    group = [g for g in product(K, repeat=4)
             if mul(g[0], g[3]) ^ mul(g[1], g[2]) == 1]
    perms = {g: tuple(NAMES.index(projective(g, a)) for a in NAMES) for g in group}
    check(len(group) == len(set(perms.values())) == 60)
    check(all(sum(p[i] > p[j] for i in range(5) for j in range(i+1, 5)) % 2 == 0
              for p in perms.values()))
    for x, y in moving:
        images = {normed((mul(a, x)^mul(b, y), mul(c, x)^mul(d, y))) for a, b, c, d in group}
        check(images == {v for v in moving if area(v) == area((x, y))})
    subgroups = set()
    for a in SLOPES:
        b = conjugate(a)
        stabilizer = [g for g in group if projective(g, a) == a]
        normalizer = [g for g in group if projective(g, a) in (a, b)]
        check(len(stabilizer) == 5 and len(normalizer) == 10)
        subgroups.add(frozenset(perms[g] for g in stabilizer))
        color = {u: power(ratio(u ^ a, u ^ b), 5) for u in SLOPES-{a, b}}
        check(Counter(color.values()) == {x: 5 for x in KX-{1}})
        for u in color:
            check(color[conjugate(u)] != color[u])
            check({projective(g, u) for g in stabilizer} == {v for v in color if color[v] == color[u]})
            check({projective(g, u) for g in normalizer} == set(color))
    check(len(subgroups) == len(PAIRS) == 6)
    print("markings", len(subgroups), "orbits at every marked pair", [1, 1, 5, 5])


def arrows(x, y):
    """Decode a normalized phase pair to a representative tournament."""
    low, adjusted = binary_word(x), binary_word(y)
    flip = (sum(low)//2) % 2
    arcs = set()
    for i, (a, b) in enumerate(zip(low, adjusted)):
        phase = a + 2*(b ^ flip)
        for h, forward in ((3, phase in (0, 3)), (1, phase in (0, 1))):
            tail, head = (i-h) % 5, (i+h) % 5
            arcs.add((tail, head) if forward else (head, tail))
    check(len(arcs) == len({frozenset(e) for e in arcs}) == 10)
    return arcs


def quadratic_tests():
    tau = 2 ^ conjugate(2)
    table, classes, fibers = Counter(), {}, {}
    all_labels = tuple(permutations(range(5)))
    for x, y in sorted({normed(v) for v in product(F, repeat=2)}):
        n, m, d = power(x, 5), power(y, 5), area((x, y))
        key = n, m, d
        pair = frozenset(((x, y), normed((conjugate(x), conjugate(y)))))
        check(fibers.setdefault(key, pair) == pair)
        flag = (m == mul(tau, n) and d in [0, tau]) or (
            not mul(x, y) and power(x ^ y, 5) == tau)
        expected = 5 if (x, y) in [(0, 0), normed((tau, 1))] else 3 if flag else 1
        e = arrows(x, y)
        images = [frozenset((p[i], p[j]) for i, j in e) for p in all_labels]
        order = images.count(e)
        check(order == expected)
        board = min(tuple(sorted(s)) for s in images)
        check(classes.setdefault(board, order) == order)
        table[order, bool(d)] += 1
    check(Counter(classes.values()) == {1: 7, 3: 4, 5: 1})
    check(table == {(1, False): 10, (1, True): 32, (3, False): 4, (3, True): 4, (5, False): 2})
    check(Counter(map(len, fibers.values())) == {1: 16, 2: 18})
    # Separate count of ordinary unlabeled simple graphs by averaging fixed sets.
    graph_sum = 0
    for p in all_labels:
        pairs = {(i, j) for i in range(5) for j in range(i+1, 5)}
        orbits = 0
        while pairs:
            i, j = next(iter(pairs))
            while (i, j) in pairs:
                pairs.remove((i, j))
                i, j = sorted((p[i], p[j]))
            orbits += 1
        graph_sum += 2**orbits
    check(graph_sum == len(fibers)*120)
    print("quadratic fibers", len(fibers), "ordinary automorphism order and moving", sorted(table.items()))


if __name__ == "__main__":
    binary_tests()
    module_tests()
    markings(orbit_tests())
    quadratic_tests()

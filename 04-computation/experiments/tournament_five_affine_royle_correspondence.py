"""Affine Royle map and all subgroup/skeleton tests on five names."""
from collections import Counter
from itertools import combinations, permutations

V = tuple(range(5))
E = tuple(combinations(V, 2))
P = tuple(permutations(V))
A = {p: i for i, p in enumerate(P)}
I = range(len(P))
F = frozenset(A[tuple((u*j+b) % 5 for j in V)] for u in V[1:] for b in V)
M = [[A[tuple(p[i] for i in q)] for q in P] for p in P]
INV = [r.index(0) for r in M]
FULL = 1023


def check(x, *why):
    if not x:
        raise ArithmeticError(why)


def action(p):
    return [(E.index(tuple(sorted((p[i], p[j])))), int(p[i] > p[j])) for i, j in E]


def image(x, moves):
    return sum(((x >> i) & 1) << j for i, (j, _) in enumerate(moves))


MOVES = list(map(action, P))
GRAPH = [[image(x, moves) for x in range(1024)] for moves in MOVES]
FLIP = [sum(bit << j for j, bit in moves) for moves in MOVES]


def direct(t, g, d=FULL):
    return GRAPH[g][t] ^ (FLIP[g] & d)


def even(x, group):
    return all(x != GRAPH[g][x] or (FLIP[g] & x).bit_count() % 2 == 0 for g in group)


def edge(j, i):
    return (j-i) % 5, (j+i) % 5


def read(t, j, i):
    u, v = edge(j, i)
    return ((t >> E.index(tuple(sorted((u, v))))) & 1) ^ (u > v)


def encode(t):
    # For each midpoint, radii 3 and 1 read oriented steps one and two.
    phase = {(1, 1): 0, (0, 1): 1, (0, 0): 2, (1, 0): 3}
    w = [phase[read(t, j, 3), read(t, j, 1)] for j in V]
    r = -sum(w) % 4
    y = [0]*5
    for i in V:
        y[(2**r)*i % 5] = (w[i]+r) % 4
    a = [x % 2 for x in y]
    c = [(x >> 1) ^ ((sum(a)//2) % 2) for x in y]
    check(sum(a) % 2 == sum(c) % 2 == 0)
    return a, c, r


def center(word):
    if not any(word):
        return 0, None
    j, = (j for j in V if all(word[i] == word[(2*j-i) % 5] for i in V))
    return word[(j+1) % 5]+2*word[(j+2) % 5], j


def parity(a, c):
    h, x = center(a)
    s, y = center(c)
    k = (0, 2, 1, 3)[s]
    if not h or not k or x == y:
        return (int(h > k),)*2
    return {1: (0, 0), 2: (1, 0), 4: (1, 1), 3: (0, 1)}[(y-x) % 5]


def convert(t):
    a, c, r = encode(t)
    u, v = parity(a, c)
    x = 0
    for j in V:
        for radius, b in [(3, a[j] ^ u), (1, c[j] ^ v)]:
            x |= b << E.index(tuple(sorted(edge(j, radius))))
    return GRAPH[A[tuple(pow(2, -r, 5)*i % 5 for i in V)]][x]


def affine():
    phi = [convert(t) for t in range(1024)]
    check(set(phi) == {x for x in range(1024) if even(x, F)})
    data = {}
    for t, x in enumerate(phi):
        check(all(phi[direct(t, g)] == GRAPH[g][x] for g in F))
        k = min(direct(t, g) for g in F)
        target = min(GRAPH[g][x] for g in F)
        check(data.setdefault(k, target) == target)
        swap = min(direct(t ^ FULL, g) for g in F)
        comp = min(GRAPH[g][x ^ FULL] for g in F)
        check(min(GRAPH[g][phi[t ^ FULL]] for g in F) == (target if swap == k else comp))
        check((k == swap) == any(GRAPH[g][x] == x and M[g][g] == 0 and g for g in F))
    check(len(data) == len(set(data.values())) == 52)
    fibers = Counter(Counter(phi).values())
    check(fibers == {1: 720, 2: 120, 4: 16}, fibers)
    sizes = Counter((len({direct(t, g) for g in F}), len({GRAPH[g][x] for g in F}))
                    for t, x in data.items())
    check(sizes == {(20, 20): 36, (20, 10): 12, (20, 5): 3, (4, 1): 1}, sizes)
    print('affine source and target sizes', sorted(sizes.items()), 'labelled fibers', sorted(fibers.items()))


def enlarge(h, u):
    group = set(h)
    todo = [u]
    while todo:
        x = todo.pop()
        if x not in group:
            group.add(x)
            todo.extend(M[y][x] for y in group)
            todo.extend(M[x][y] for y in group)
    return frozenset(group)


def conjugate(h, s):
    return frozenset(M[M[s][g]][INV[s]] for g in h)


def subgroups():
    reps = [frozenset([0])]
    seen = set(reps)
    for h in reps:
        for g in I:
            if g in h:
                continue
            k = enlarge(h, g)
            if k not in seen:
                seen.update(conjugate(k, s) for s in I)
                reps.append(k)
    check(len(seen) == 156 and len(reps) == 19)
    return reps


def submasks(x):
    d = x
    while d:
        yield d
        d = (d-1) & x
    yield 0


def defect(h, d):
    # Left regular orbits can fill every unused right orbit at the end.
    src = []
    targets = []
    total = 0
    for x in submasks(d):
        if x == min(direct(x, g, d) for g in h):
            total += 1
            stab = frozenset(g for g in h if direct(x, g, d) == x)
            if len(stab) > 1:
                src.append(stab)
        if x == min(GRAPH[g][x] for g in h) and even(x, h):
            stab = frozenset(g for g in h if GRAPH[g][x] == x)
            targets.append({conjugate(stab, s) for s in h})
    check(total == len(targets))
    options = [[j for j, family in enumerate(targets) if any(q <= k for k in family)]
               for q in src]
    used = {}

    def augment(i, visited):
        for j in options[i]:
            if j in visited:
                continue
            visited.add(j)
            if j not in used or augment(used[j], visited):
                used[j] = i
                return True
        return False

    matching = sum(augment(i, set()) for i in range(len(src)))
    check(len(used) == matching == len(set(used.values())))
    check(all(j in options[i] for j, i in used.items()))
    return len(src)-matching


def square_count(group):
    s = 0
    for g in group:
        a = enlarge({0}, g)
        count = sum((i, j) == min((P[u][i], P[u][j]) for u in a) for i in V for j in V)
        s += 2**count
    check(s % len(group) == 0)
    return s//len(group)


def skeletons():
    trials = active = 0
    bad = []
    for h in subgroups():
        flipped = sum(1 << i for i in range(10) if any(MOVES[g][i] == (i, 1) for g in h))
        for d in range(1024):
            if any(GRAPH[g][d] != d for g in h):
                continue
            trials += 1
            if not d & flipped:
                # Transport one orientation per edge orbit and flip on an arbitrary subgraph.
                continue
            active += 1
            f = defect(h, d)
            if f:
                bad.append((len(h), d, f))
    check((trials, active) == (1358, 194))
    check(sorted(bad) == [(60, FULL, 2), (120, FULL, 1)])
    print('subgroup-mask tests, matching tests, obstructions', trials, active, sorted(bad))
    check((square_count(I), square_count(F)) == (291968, 1679840))
    print('square matrix orbits under S5 and F20', square_count(I), square_count(F))


def cycle_bits(t, jump):
    x = 0
    for i in V:
        j = (i+jump) % 5
        e = E.index(tuple(sorted((i, j))))
        x |= (((t >> e) & 1) ^ (i > j)) << i
    return x


def rotate(x, j):
    return ((x << j) | (x >> (5-j))) & 31


def expected(z):
    first = [1, 11, 60, 228, 666, 1600, 3291, 5928, 9533, 13732, 17862, 20877]
    r = 0
    for a in first + [22034] + first[::-1]:
        r = r*z+a
    return 50*z**102*(z-1)**204*(z+1)**112*(z*z+1)**6*(z*z+z+1)**6*r


def bareiss(a):
    # Pure Python fallback if python-flint is unavailable.
    a = [r.copy() for r in a]
    prev = sign = 1
    n = len(a)
    for j in range(n-1):
        k = next((k for k in range(j, n) if a[k][j]), None)
        if k is None:
            return 0
        if k != j:
            a[k], a[j] = a[j], a[k]
            sign = -sign
        v = a[j]
        for row in a[j+1:]:
            for i in range(j+1, n):
                row[i] = (v[j]*row[i]-row[j]*v[i])//prev
        prev = v[j]
    return sign*a[-1][-1]


def pointed():
    try:
        from flint import fmpz_mat
    except ImportError:
        fmpz_mat = None

    affine_reps = sorted({min(direct(t, g) for g in F) for t in range(1024)})
    groups = {}
    for t in affine_reps:
        groups.setdefault(min(direct(t, g) for g in I), []).append(t)
    check(len(affine_reps) == 52 and len(groups) == 12)
    sums = [sum(x.bit_count() for x in range(1024)
                if min(GRAPH[g][x] for g in group) == x and even(x, group))
            for group in [I, F]]
    check(sums == [52, 256])
    words = list(range(32))
    necklaces = [q for q in words if min(rotate(q, j) for j in V) == q]
    check(len(necklaces) == 8)
    hist = {}
    for t in affine_reps:
        readings = [(cycle_bits(direct(t, g), 1), cycle_bits(direct(t, g), 2)) for g in F]
        def entry(q, mask):
            return Counter((x & mask).bit_count()+10-(x ^ q).bit_count()-(y ^ q).bit_count()
                           for x, y in readings)
        hist[t] = [entry(q, 15) for q in words]+[entry(q, 31) for q in necklaces]
        check(all(entry(rotate(q, j), 31) == entry(q, 31) for q in necklaces for j in V))
    matrix = []
    for key in sorted(groups):
        group = groups[key]
        for t in group[1:]:
            row = []
            for a, b in zip(hist[t], hist[group[0]]):
                diff = Counter(a)
                diff.subtract(b)
                row.append([(i, n) for i, n in diff.items() if n])
            matrix.append(row)
    check(len(matrix) == 40 and all(len(r) == 40 for r in matrix))
    for z in range(-284, 285):
        powers = [z**i for i in range(16)]
        a = [[sum(n*powers[i] for i, n in item) for item in row] for row in matrix]
        d = int(fmpz_mat(a).det()) if fmpz_mat else bareiss(a)
        check(d == expected(z), z, d, expected(z))
        if z == 2:
            check(d == bareiss(a))
    print('pointed columns', len(words), len(necklaces), 'Walsh degree sums', sums,
          'difference', sums[1]-sums[0], 'exact determinant checks', 569)


if __name__ == "__main__":
    affine()
    skeletons()
    pointed()

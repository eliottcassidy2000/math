"""Check the finite statements in RULE30-NIM-QUERIES.md. Python 3.10+, no dependencies."""
from functools import lru_cache, reduce
from itertools import combinations, product
from operator import xor


def check(predicate, detail):
    if not predicate:
        raise ArithmeticError(detail)


def separated(n):
    return not (n & (n >> 1))


def vector(*indices):
    return reduce(xor, (1 << i for i in indices), 0)


def ordinary(*indices):
    check(len(indices) == 4 and not reduce(xor, indices), indices)
    value = vector(*indices)
    check(value.bit_count() in (0, 4), indices)
    return value


def AP(v):
    check(separated(v), v)
    return vector(v, 2*v, 3*v, 4*v)


def read_plan(n):
    a = sum(4**j for j in range(n.bit_length() // 2) if n & (4 << (2*j)))
    b = sum(4**j for j in range(n.bit_length() // 2) if n & (8 << (2*j)))
    s = n % 4
    reads = [ordinary(n, 4*a, 8*b, s)]
    for v in (a, 2*b):
        reads.extend([ordinary(0, v, 2*v, 3*v), AP(v)])
    return s, [r for r in reads if r]


def nim():
    for n in range(4096):
        s, reads = read_plan(n)
        check(len(reads) <= 5 and all(r.bit_length() <= n+1 for r in reads), n)
        check(reduce(xor, reads, 1 << s) == 1 << n, n)
    # Use the projected support bound at n = 113. Enumerate every ordinary plane
    # once in sorted order and every permitted translated progression.
    n = 113
    bank = set()
    for a, b, c in combinations(range(n+1), 3):
        d = a ^ b ^ c
        if c < d <= n:
            bank.add(ordinary(a, b, c, d) >> 4)
    bank.update(AP(q) >> 4 for q in range(1, n // 4 + 1) if separated(q))
    bank.discard(0)
    # Avoid quadratic storage. Project to indices i >> 2 to classify
    # the translated rows in every possibly successful <= 4-read list.
    translated = [q for q in range(1, n // 4 + 1) if separated(q)]
    def projection(v):
        return reduce(xor, (i >> 2 for i in range(4, n+1) if v >> (i-4) & 1), 0)
    check({projection(v) for v in bank} == {0, *translated}, 'projected bank')
    for k in range(5):
        for qs in combinations(translated, k):
            if reduce(xor, qs, 0) != n >> 2:
                continue
            residual = reduce(xor, (AP(q) >> 4 for q in qs), 1 << (n-4))
            check(residual.bit_count() > 4*(4-k), ('possible shortcut', qs))
    check(len(read_plan(n)[1]) == 5, 'sharpness')
    print('Nim identity n=0..4095; n=113 reduced bank', len(bank), 'minimum 5')


def rank2(rows):
    pivots = {}
    for row in rows:
        v = sum(x << i for i, x in enumerate(row))
        while v:
            k = v.bit_length()
            if k not in pivots:
                pivots[k] = v
                break
            v ^= pivots[k]
    return len(pivots)


def det(M):
    # Fraction-free Bareiss elimination.
    a = [r[:] for r in M]
    sign, previous = 1, 1
    for i in range(len(a)-1):
        if not a[i][i]:
            k = next((k for k in range(i+1, len(a)) if a[k][i]), None)
            if k is None:
                return 0
            a[i], a[k] = a[k], a[i]
            sign = -sign
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                a[j][k], rem = divmod(a[j][k]*a[i][i]-a[j][i]*a[i][k], previous)
                check(rem == 0, (i, j, k))
        previous = a[i][i]
    return sign*a[-1][-1]


def center(count):
    row = 1
    c = []
    for t in range(count):
        c.append((row >> t) & 1)
        row ^= (row << 1) | (row << 2)
    return c


def boards():
    c = center(256)
    values = sorted(sum(d * 4**j for j, d in enumerate(ds))
                    for ds in product((0, 1), repeat=3))
    results = []
    for s in range(4):
        C = [[c[4*(a+2*b)+s] for b in values] for a in values]
        M = [[c[4*(a+2*b)+s]^c[4*a]^c[8*b]^c[s] for b in values] for a in values]
        dC, dM = [det([[1-2*v for v in r] for r in table]) for table in [C, M]]
        check(abs(dC) == abs(dM), s)
        results.append((rank2(C), rank2(M), dC, sum(map(sum, M))))
        print('s', s, results[-1])
    check(results == [(8, 7, 128, 30), (7, 8, 0, 29), (7, 6, 0, 35),
                      (6, 6, -512, 27)], results)


@lru_cache(None)
def offsets(y):
    if not y:
        return (0,)
    t = y & -y
    return tuple(r + k*t for r in offsets(y-t) for k in (-1, 0, 1))


def split(n):
    # z starts one bit below the highest adjacent pair's upper bit.
    z = n % (1 << (n & (n >> 1)).bit_length())
    x = 0
    for i in reversed(range(z.bit_length())):
        if z >> i & 1 and not (x >> (i+1) & 1):
            x |= 1 << i
    return x, n-x


def pairs(n):
    total = 0
    while n:
        if n & 3 == 3:
            total += 1
            n >>= 2
        else:
            n >>= 1
    return total


def budget(n):
    z = n % (1 << (n & (n >> 1)).bit_length())
    return 3**pairs(z)


def count(x, y):
    return sum(abs(t) <= x for t in offsets(y))


def optimal():
    N = 4096
    options = [u for u in range(N) if separated(u)]
    best = [10**10]*N
    howmany = 0
    for x in options:
        for y in options:
            if x+y >= N:
                break
            howmany += 1
            best[x+y] = min(best[x+y], count(x, y))
    for n in range(N):
        x, y = split(n)
        check(separated(x) and separated(y) and x+y == n, (x, y))
        check(best[n] == count(x, y) == budget(n), (n, best[n], x, y))
    F = [sum(3**pairs(n) for n in range(1 << k)) for k in range(13)]
    check(all(F[k] == F[k-1] + 4*F[k-2] for k in range(2, len(F))), F)
    print('all', howmany, 'ordered separated splits n=0..4095; max', max(best),
          'sum', sum(best), 'n=43', split(43), 'cost', best[43])


def physical():
    # Independent set-of-coordinates simulation and direct collision convolution.
    N = 256
    rows, collisions = [{0}], []
    for t in range(N):
        a = rows[-1]
        collisions.append({i for i in a if i+1 in a})
        rows.append({i for i in range(-t-1, t+2)
                     if (i-1 in a) ^ (i in a or i+1 in a)})
    def Q(a):
        return a ^ {i-1 for i in a} ^ {i+1 for i in a}
    def current(t, h):
        v = set()
        for j in range(t, t+h):
            v = Q(v) ^ collisions[j]
        return v
    c = center(N)
    for n in range(N):
        check(c[n] == int(0 in rows[n]), n)
        x, y = split(n)
        q = {0}
        for _ in range(y):
            q = Q(q)
        check(set(offsets(y)) == q and len(q) == 3**y.bit_count(), y)
        U, V = current(0, x), current(x, y)
        out = 1 ^ (0 in V) ^ (sum(-r in U for r in q if abs(r) <= x) & 1)
        check(out == c[n], (n, out))
    print('physical collision-current reduction n=0..255')


if __name__ == '__main__':
    nim()
    boards()
    optimal()
    physical()

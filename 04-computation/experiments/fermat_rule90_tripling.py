"""Independent finite controls for the actual Fermat tripling and squaring clocks."""
from collections import Counter, deque
from functools import lru_cache
from math import isqrt


def check(value, label="finite control"):
    if not value:
        raise ArithmeticError(label)


def weight(r, p):
    r %= p
    if not r:
        return 0
    return ((r-1) ^ (3*r % p - 1)).bit_count()


def distances(k, p):
    # Shortest signed representations by breadth-first search over the whole group.
    moves = [pow(2, u, p) for u in range(2*k)]
    queue = deque([0])
    d = {0: 0}
    while queue:
        a = queue.popleft()
        for step in moves:
            b = (a + step) % p
            if b not in d:
                d[b] = d[a]+1
                queue.append(b)
    check(len(d) == p)
    return d


def advance(word, k, anti=False):
    return ((word << 1) & ((1 << k)-1)) | ((word >> (k-1)) ^ int(anti))


def dynamics(n):
    k = 1 << n
    p = (1 << k)+1
    d = distances(k, p)
    counts = Counter()
    perm = {}
    for r in range(1, p):
        b = r-1
        e = b ^ advance(b, k, True)
        check(e.bit_count() % 2 == 1)
        q = c = 0
        v = r
        for _ in range(k):
            v2 = 2*v % p
            q = 2*q + (p < 3*v < 2*p)
            c = 2*c + (v+v2 >= p)
            v = v2
        counts[q] += 1
        check(q == (e & ~advance(q, k)))
        check(q & advance(q, k) == 0)
        check(c == b ^ q)
        f = (3*r % p) - 1
        check(f == b ^ advance(q, k) == e ^ advance(c, k, True))
        z = f ^ advance(f, k, True)
        check(perm.setdefault(e, z) == z)
        check(z == e ^ advance(e, k) ^ advance(c ^ advance(c, k, True), k))
        check(weight(r, p) == d[r] == q.bit_count())
        check((d[r] == 2 and d[r*r % p] == 1) ==
              (q.bit_count() == 2 and q == advance_half(q, k)))
    check(len(perm) == len(set(perm.values())) == (p-1)//2)
    cycle, e = [], 1
    while not cycle or e != 1:
        cycle.append(e)
        e = perm[e]
    check(len(cycle) == len(perm))
    for q in range(1, 1 << k):
        if not q & advance(q, k):
            check(counts[q] == (1 << q.bit_count()))
    print("F", n, "BFS and spatial dynamics", p-1, "cycle length", len(cycle))


def advance_half(a, k):
    return (a >> (k//2)) | ((a & ((1 << (k//2))-1)) << (k//2))


def rank(rows):
    """Binary elimination, rows packed as integers."""
    basis = {}
    for x in rows:
        while x:
            j = x.bit_length()
            if j not in basis:
                basis[j] = x
                break
            x ^= basis[j]
    return len(basis)


def cyclic_rank(f):
    m = len(f)
    x = int("".join(map(str, f)), 2)
    return rank(((x | (x << m)) >> j) & ((1 << m)-1) for j in range(m))


def xor_lag(f, a):
    return [x ^ f[(j+a) % len(f)] for j, x in enumerate(f)]


def clocks(n):
    k = 1 << n
    p = (1 << k)+1
    K = (p-1)//2
    N = K//k
    f, g, qsum, r, z = [], [], 0, 1, 2
    half = None
    for j in range(K):
        w = weight(r, p)
        check(w == weight(z-1, p))
        f.append(w & 1)
        g.append((3*r//p) & 1)
        q = 0
        v = r
        for _ in range(k):
            q = 2*q + (p < 3*v < 2*p)
            v = 2*v % p
        qsum ^= q
        r = 3*r % p
        z = (3*z+1)*pow(4, -1, p) % p
        if j+1 == N//2:
            half = advance(qsum, k)+1
            check(r == half)
        if j+1 == N:
            check(r == advance(qsum, k)+1)
    check(r == p-1 and f == f[:N]*k)
    check(half == pow(3, N//2, p))
    check(all(sum(g[j::N]) % 2 == f[j] for j in range(N)))
    check(sum(g) % 2 == 1)
    # For K=32768 use the parity argument for g and direct elimination for p.
    if n == 3:
        check(cyclic_rank(g) == K)
    f = f[:N]
    check(cyclic_rank(f) == N)
    lag = 1 << (k//4-1)
    check(cyclic_rank(xor_lag(f, lag)) - cyclic_rank(xor_lag(f, 2*lag)) == lag)
    row = f
    for j in range(1, N//2+1):
        row = [row[i-1] ^ row[(i+1) % N] for i in range(N)]
        check(any(row) == (j != N//2))
    print("F", n, "weight parity rank", N, "Rule 90 lifetime", N//2)


@lru_cache(None)
def count_segment(length, mod, start):
    """Count middle thirds by the period of doubling a ternary fraction."""
    if start % 3 == 0:
        return count_segment(length, mod//3, start//3)
    cycles, rem = divmod(length, 2*(mod//3))
    ones = (mod//3*2)//3 if mod > 3 else 1
    total = cycles*ones
    v = start
    for _ in range(rem):
        total += mod <= 3*v < 2*mod
        v = (2*v) % mod
    return total


def backwards(n, s, pair):
    k = 1 << n
    m = k//2
    mod = 3**s
    i = pow(2, m, mod)
    c = -(1+i*pair) * pow(1+i*i, -1, mod) % mod
    if not pair:
        return count_segment(k, mod, c)
    # At s=1 the second numerator is zero, so its positive perturbation
    # is strictly below the lower endpoint.
    b = (i*c+1) % mod
    return count_segment(m, mod, c) + (count_segment(m, mod, b) if b else 0)


def tau(b):
    return (isqrt(8*b-7)+1)//2 if b else 0


def endpoint_checks():
    for n in range(3, 13):
        k = 1 << n
        p, i = (1 << k)+1, 1 << (k//2)
        N = 1 << (k-n-1)
        for s in range(1, 15):
            for pair in (0, 1):
                a = 1+i*pair
                check(weight(a*pow(3, -s, p), p) == backwards(n, s, pair))
        a = (1-pow(3, k//2, 8*k*k))//(2*k)
        shift = (3*k//4+(a-1)//2) % (2*k)
        pred = pow(2, shift, p)*(1+i) % p
        actual = pow(3, N//2, p)
        check((actual == pred) == (n <= 4))
        check((weight(actual, p) == 2 and weight(actual**2, p) == 1) == (n <= 4))
        r = 3
        for h in range(k-n-1, 0, -1):
            check((weight(r, p) == 2 and weight(r*r, p) == 1) ==
                  (h == 1 and n <= 4))
            if n <= 4:
                for s in range(1, 7):
                    goal = weight((1+i)*pow(3, -(s << (h-1)), p), p)
                    for _ in range(h-1):
                        goal = tau(goal)
                    check(weight(r*pow(3, -s, p), p) >= goal)
            r = r*r % p
    print("F3..F12 endpoint, dyadic sample and inverse digit checks passed")
    for n in range(3, 201):
        k = 1 << n
        check(backwards(n, 1, 0) == k//2 and backwards(n, 1, 1) == k//4)
        check(backwards(n, 2, 0) == (k-(-1)**n)//3)
        check(backwards(n, 2, 1) == (5*k+4*(-1)**n)//12)
    check(tau(backwards(33, 2, 1)) == 84607)
    for s in range(1, 13):
        w1, w2 = backwards(33, s, 0), backwards(33, s, 1)
        print("F33 target weights only", -s, w1, w2)
        if s >= 3:
            check(max(abs(3*w-(1 << 33)) for w in (w1, w2)) <= 6*3**s)


def composite():
    """Fold an actual composite period onto the X+1 primary component."""
    p = (1 << 32)+1
    R = 128 * 5 * 17449
    check(all(17449 % j != 0 for j in range(2, isqrt(17449)+1)))
    check(pow(3, R, p) == 1)
    check(all(pow(3, R//d, p) != 1 for d in (2, 5, 17449)))
    f, g, r = [0]*128, [0]*128, 1
    pairs = 0
    for j in range(R):
        new = 3*r % p
        w = ((new-1) ^ (r-1)).bit_count()
        if w == 2 and weight(r*r, p) == 1:
            pairs += 1
        check((w == 1) == (j == 0))
        f[j & 127] ^= w & 1
        g[j & 127] ^= (new ^ r) & 1
        r = new
    check(r == 1 and pairs == 0)
    a, b = cyclic_rank(f), cyclic_rank(g)
    check((a, b) == (124, 126))
    print("F5 full weight period", R, "primary ranks p,g", a, b)


if __name__ == "__main__":
    for index in (2, 3, 4):
        dynamics(index)
    for index in (3, 4):
        clocks(index)
    composite()
    endpoint_checks()
